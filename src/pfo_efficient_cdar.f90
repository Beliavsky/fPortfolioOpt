!> Mean-CDaR optimization: a translation of
!> pypfopt.efficient_frontier.EfficientCDaR.
!>
!> The conditional drawdown at risk at confidence level beta is the linear
!> program of Chekhlov, Uryasev and Zabarankin: min alpha + sum(z)/(T (1 - beta))
!> with z >= u - alpha, z >= 0, u >= 0, u(t) >= u(t-1) - r(t)'w, u(0) = 0, in the
!> variables x = [w, alpha, u(1:T), z(1:T)].
module pfo_efficient_cdar
use pfo_kinds, only: dp, fixed, is_nan, nan, pfo_warn, raise_error, pfo_value_error, &
   pfo_not_implemented, output_unit
use pfo_qp, only: qp_problem, qp_inf
use pfo_stats, only: drop_any_nan_rows, cvar_of_losses
use pfo_efficient_frontier, only: efficient_frontier
implicit none
private
public :: efficient_cdar, drawdowns

type, extends(efficient_frontier) :: efficient_cdar
   real(kind=dp), allocatable :: returns(:, :)  !< historic returns (T, n)
   real(kind=dp) :: beta = 0.95_dp
contains
   procedure :: min_cdar
   procedure :: min_volatility => ecdar_min_volatility
   procedure :: max_sharpe => ecdar_max_sharpe
   procedure :: max_quadratic_utility => ecdar_max_quadratic_utility
   procedure :: efficient_risk => ecdar_efficient_risk
   procedure :: efficient_return => ecdar_efficient_return
   procedure :: portfolio_performance => ecdar_portfolio_performance
   procedure :: set_weights => ecdar_set_weights
   procedure, private :: build_cdar
end type efficient_cdar

interface efficient_cdar
   module procedure new_efficient_cdar
end interface efficient_cdar

contains

!> create an optimizer from expected returns and historic returns (T, n), with
!> confidence level beta (default 0.95); rows of returns with NaN are removed
function new_efficient_cdar(expected_returns, returns, beta, tickers, lower, upper, &
   lower_bounds, upper_bounds, verbose) result(ed)
real(kind=dp), intent(in) :: expected_returns(:), returns(:, :)
real(kind=dp), intent(in), optional :: beta
character(len=*), intent(in), optional :: tickers(:)
real(kind=dp), intent(in), optional :: lower, upper, lower_bounds(:), upper_bounds(:)
logical, intent(in), optional :: verbose
type(efficient_cdar) :: ed
real(kind=dp), allocatable :: zero(:, :)
integer :: n
n = size(expected_returns)
allocate (zero(n, n))
zero = 0.0_dp
call ed%init_frontier(expected_returns, zero, tickers, lower, upper, lower_bounds, upper_bounds, &
   verbose)
if (any(is_nan(returns))) then
   call pfo_warn('Removing NaNs from returns')
   call drop_any_nan_rows(returns, ed%returns)
else
   ed%returns = returns
end if
if (size(returns, 2) /= size(expected_returns)) call raise_error(pfo_value_error, &
   'returns columns do not match expected_returns. Please check your tickers.')
ed%beta = 0.95_dp
if (present(beta)) ed%beta = beta
if (.not. (ed%beta >= 0.0_dp .and. ed%beta < 1.0_dp)) &
   call raise_error(pfo_value_error, 'beta must be between 0 and 1')
if (ed%beta <= 0.2_dp) call pfo_warn('Warning: beta is the confidence-level, not the '// &
   'quantile. Typical values are 80%, 90%, 95%.')
end function new_efficient_cdar

!> drawdowns of the cumulative (uncompounded) returns: u(t) = max(0, u(t-1) - r(t))
pure function drawdowns(r) result(u)
real(kind=dp), intent(in) :: r(:)
real(kind=dp) :: u(size(r))
real(kind=dp) :: prev
integer :: t
prev = 0.0_dp
do t = 1, size(r)
   u(t) = max(0.0_dp, prev - r(t))
   prev = u(t)
end do
end function drawdowns

!> x = [w(n), alpha, u(T), z(T)]; returns the row of the CDaR expression
subroutine build_cdar(self, prob, cdar_row)
class(efficient_cdar), intent(in) :: self
type(qp_problem), intent(inout) :: prob
real(kind=dp), allocatable, intent(out) :: cdar_row(:)
real(kind=dp), allocatable :: rows(:, :)
integer :: t, n, i, ia, iu, iz
t = size(self%returns, 1)
n = self%n_assets
ia = n + 1      ! alpha
iu = n + 1      ! u(i) is x(iu + i)
iz = n + 1 + t  ! z(i) is x(iz + i)
call self%build_problem(prob, 1 + 2*t)
prob%lb(iu + 1:iu + t) = 0.0_dp
prob%lb(iz + 1:iz + t) = 0.0_dp
allocate (rows(2*t, prob%nx))
rows = 0.0_dp
do i = 1, t
   ! z(i) - u(i) + alpha >= 0
   rows(i, iz + i) = 1.0_dp
   rows(i, iu + i) = -1.0_dp
   rows(i, ia) = 1.0_dp
   ! u(i) - u(i-1) + r(i)'w >= 0
   rows(t + i, iu + i) = 1.0_dp
   if (i > 1) rows(t + i, iu + i - 1) = -1.0_dp
   rows(t + i, 1:n) = self%returns(i, :)
end do
call prob%add_rows(rows, [(0.0_dp, i=1, 2*t)], [(qp_inf, i=1, 2*t)])
allocate (cdar_row(prob%nx))
cdar_row = 0.0_dp
cdar_row(ia) = 1.0_dp
cdar_row(iz + 1:iz + t) = 1.0_dp/(t*(1.0_dp - self%beta))
end subroutine build_cdar

!> the minimum CDaR portfolio
subroutine min_cdar(self, market_neutral, stat, errmsg)
class(efficient_cdar), intent(inout) :: self
logical, intent(in), optional :: market_neutral
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(qp_problem) :: prob
real(kind=dp), allocatable :: cdar_row(:)
logical :: mn
mn = .false.
if (present(market_neutral)) mn = market_neutral
call self%check_market_neutral_bounds(mn)
call self%build_cdar(prob, cdar_row)
prob%f = prob%f + cdar_row
call self%make_weight_sum_row(prob, mn)
call self%solve_problem(prob, stat, errmsg)
end subroutine min_cdar

!> minimise CDaR for a target return
subroutine ecdar_efficient_return(self, target_return, market_neutral, stat, errmsg)
class(efficient_cdar), intent(inout) :: self
real(kind=dp), intent(in) :: target_return
logical, intent(in), optional :: market_neutral
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(qp_problem) :: prob
real(kind=dp), allocatable :: cdar_row(:), row(:)
logical :: mn
mn = .false.
if (present(market_neutral)) mn = market_neutral
call self%check_market_neutral_bounds(mn)
call self%build_cdar(prob, cdar_row)
prob%f = prob%f + cdar_row
allocate (row(prob%nx))
row = 0.0_dp
row(1:self%n_assets) = self%expected_returns
call prob%add_row(row, target_return, qp_inf)
call self%make_weight_sum_row(prob, mn)
call self%solve_problem(prob, stat, errmsg)
end subroutine ecdar_efficient_return

!> maximise return for a target CDaR
subroutine ecdar_efficient_risk(self, target_volatility, market_neutral, stat, errmsg)
class(efficient_cdar), intent(inout) :: self
real(kind=dp), intent(in) :: target_volatility !< the target CDaR
logical, intent(in), optional :: market_neutral
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(qp_problem) :: prob
real(kind=dp), allocatable :: cdar_row(:)
logical :: mn
mn = .false.
if (present(market_neutral)) mn = market_neutral
call self%check_market_neutral_bounds(mn)
call self%build_cdar(prob, cdar_row)
prob%f(1:self%n_assets) = prob%f(1:self%n_assets) - self%expected_returns
call prob%add_row(cdar_row, -qp_inf, target_volatility)
call self%make_weight_sum_row(prob, mn)
call self%solve_problem(prob, stat, errmsg)
end subroutine ecdar_efficient_risk

subroutine ecdar_min_volatility(self, stat, errmsg)
class(efficient_cdar), intent(inout) :: self
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
call raise_error(pfo_not_implemented, 'Please use min_cdar instead.', stat, errmsg)
end subroutine ecdar_min_volatility

subroutine ecdar_max_sharpe(self, risk_free_rate, stat, errmsg)
class(efficient_cdar), intent(inout) :: self
real(kind=dp), intent(in), optional :: risk_free_rate
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
call raise_error(pfo_not_implemented, 'Method not available in EfficientCDaR.', stat, errmsg)
end subroutine ecdar_max_sharpe

subroutine ecdar_max_quadratic_utility(self, risk_aversion, market_neutral, stat, errmsg)
class(efficient_cdar), intent(inout) :: self
real(kind=dp), intent(in), optional :: risk_aversion
logical, intent(in), optional :: market_neutral
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
call raise_error(pfo_not_implemented, 'Method not available in EfficientCDaR.', stat, errmsg)
end subroutine ecdar_max_quadratic_utility

subroutine ecdar_set_weights(self, weights)
class(efficient_cdar), intent(inout) :: self
real(kind=dp), intent(in) :: weights(:)
call raise_error(pfo_not_implemented, 'Method not available in EfficientCDaR.')
end subroutine ecdar_set_weights

!> expected return and CDaR of the portfolio (third element NaN)
function ecdar_portfolio_performance(self, verbose, risk_free_rate) result(perf)
class(efficient_cdar), intent(in) :: self
logical, intent(in), optional :: verbose
real(kind=dp), intent(in), optional :: risk_free_rate
real(kind=dp) :: perf(3)
perf(1) = dot_product(self%weights, self%expected_returns)
perf(2) = cvar_of_losses(drawdowns(matmul(self%returns, self%weights)), self%beta)
perf(3) = nan()
if (present(verbose)) then
   if (verbose) then
      write (output_unit, '(a)') 'Expected annual return: '//fixed(100*perf(1), 1)//'%'
      write (output_unit, '(a)') 'Conditional Drawdown at Risk: '//fixed(100*perf(2), 2)//'%'
   end if
end if
end function ecdar_portfolio_performance

end module pfo_efficient_cdar
