!> Mean-CVaR optimization: a translation of
!> pypfopt.efficient_frontier.EfficientCVaR.
!>
!> The conditional value at risk at confidence level beta is the linear program
!> of Rockafellar and Uryasev: min alpha + sum(u)/(T (1 - beta)) with
!> u >= 0 and R w + alpha + u >= 0, in the variables x = [w, alpha, u].
module pfo_efficient_cvar
use pfo_kinds, only: dp, fixed, is_nan, nan, pfo_warn, raise_error, pfo_value_error, &
   pfo_not_implemented, output_unit
use pfo_qp, only: qp_problem, qp_inf
use pfo_stats, only: drop_any_nan_rows, cvar_of_losses
use pfo_efficient_frontier, only: efficient_frontier
implicit none
private
public :: efficient_cvar

type, extends(efficient_frontier) :: efficient_cvar
   real(kind=dp), allocatable :: returns(:, :)  !< historic returns (T, n)
   real(kind=dp) :: beta = 0.95_dp
contains
   procedure :: min_cvar
   procedure :: min_volatility => ecvar_min_volatility
   procedure :: max_sharpe => ecvar_max_sharpe
   procedure :: max_quadratic_utility => ecvar_max_quadratic_utility
   procedure :: efficient_risk => ecvar_efficient_risk
   procedure :: efficient_return => ecvar_efficient_return
   procedure :: portfolio_performance => ecvar_portfolio_performance
   procedure :: set_weights => ecvar_set_weights
   procedure, private :: build_cvar
end type efficient_cvar

interface efficient_cvar
   module procedure new_efficient_cvar
end interface efficient_cvar

contains

!> create an optimizer from expected returns and historic returns (T, n), with
!> confidence level beta (default 0.95); rows of returns with NaN are removed
function new_efficient_cvar(expected_returns, returns, beta, tickers, lower, upper, &
   lower_bounds, upper_bounds, verbose) result(ec)
real(kind=dp), intent(in) :: expected_returns(:), returns(:, :)
real(kind=dp), intent(in), optional :: beta
character(len=*), intent(in), optional :: tickers(:)
real(kind=dp), intent(in), optional :: lower, upper, lower_bounds(:), upper_bounds(:)
logical, intent(in), optional :: verbose
type(efficient_cvar) :: ec
real(kind=dp), allocatable :: zero(:, :)
integer :: n
n = size(returns, 2)
allocate (zero(n, n))
zero = 0.0_dp
call ec%init_frontier(expected_returns, zero, tickers, lower, upper, lower_bounds, upper_bounds, &
   verbose)
if (any(is_nan(returns))) then
   call pfo_warn('Removing NaNs from returns')
   call drop_any_nan_rows(returns, ec%returns)
else
   ec%returns = returns
end if
if (size(returns, 2) /= size(expected_returns)) call raise_error(pfo_value_error, &
   'returns columns do not match expected_returns. Please check your tickers.')
ec%beta = 0.95_dp
if (present(beta)) ec%beta = beta
if (.not. (ec%beta >= 0.0_dp .and. ec%beta < 1.0_dp)) &
   call raise_error(pfo_value_error, 'beta must be between 0 and 1')
if (ec%beta <= 0.2_dp) call pfo_warn('Warning: beta is the confidence-level, not the '// &
   'quantile. Typical values are 80%, 90%, 95%.')
end function new_efficient_cvar

!> x = [w(n), alpha, u(T)]; returns the row of the CVaR expression
subroutine build_cvar(self, prob, cvar_row)
class(efficient_cvar), intent(in) :: self
type(qp_problem), intent(inout) :: prob
real(kind=dp), allocatable, intent(out) :: cvar_row(:)
real(kind=dp), allocatable :: rows(:, :)
integer :: t, n, i
t = size(self%returns, 1)
n = self%n_assets
call self%build_problem(prob, 1 + t)
prob%lb(n + 2:n + 1 + t) = 0.0_dp
allocate (rows(t, prob%nx))
rows = 0.0_dp
rows(:, 1:n) = self%returns
rows(:, n + 1) = 1.0_dp
do i = 1, t
   rows(i, n + 1 + i) = 1.0_dp
end do
call prob%add_rows(rows, [(0.0_dp, i=1, t)], [(qp_inf, i=1, t)])
allocate (cvar_row(prob%nx))
cvar_row = 0.0_dp
cvar_row(n + 1) = 1.0_dp
cvar_row(n + 2:n + 1 + t) = 1.0_dp/(t*(1.0_dp - self%beta))
end subroutine build_cvar

!> the minimum CVaR portfolio
subroutine min_cvar(self, market_neutral, stat, errmsg)
class(efficient_cvar), intent(inout) :: self
logical, intent(in), optional :: market_neutral
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(qp_problem) :: prob
real(kind=dp), allocatable :: cvar_row(:)
logical :: mn
mn = .false.
if (present(market_neutral)) mn = market_neutral
call self%check_market_neutral_bounds(mn)
call self%build_cvar(prob, cvar_row)
prob%f = prob%f + cvar_row
call self%make_weight_sum_row(prob, mn)
call self%solve_problem(prob, stat, errmsg)
end subroutine min_cvar

!> minimise CVaR for a target return
subroutine ecvar_efficient_return(self, target_return, market_neutral, stat, errmsg)
class(efficient_cvar), intent(inout) :: self
real(kind=dp), intent(in) :: target_return
logical, intent(in), optional :: market_neutral
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(qp_problem) :: prob
real(kind=dp), allocatable :: cvar_row(:), row(:)
logical :: mn
mn = .false.
if (present(market_neutral)) mn = market_neutral
call self%check_market_neutral_bounds(mn)
call self%build_cvar(prob, cvar_row)
prob%f = prob%f + cvar_row
allocate (row(prob%nx))
row = 0.0_dp
row(1:self%n_assets) = self%expected_returns
call prob%add_row(row, target_return, qp_inf)
call self%make_weight_sum_row(prob, mn)
call self%solve_problem(prob, stat, errmsg)
end subroutine ecvar_efficient_return

!> maximise return for a target CVaR
subroutine ecvar_efficient_risk(self, target_volatility, market_neutral, stat, errmsg)
class(efficient_cvar), intent(inout) :: self
real(kind=dp), intent(in) :: target_volatility !< the target CVaR
logical, intent(in), optional :: market_neutral
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(qp_problem) :: prob
real(kind=dp), allocatable :: cvar_row(:)
logical :: mn
mn = .false.
if (present(market_neutral)) mn = market_neutral
call self%check_market_neutral_bounds(mn)
call self%build_cvar(prob, cvar_row)
prob%f(1:self%n_assets) = prob%f(1:self%n_assets) - self%expected_returns
call prob%add_row(cvar_row, -qp_inf, target_volatility)
call self%make_weight_sum_row(prob, mn)
call self%solve_problem(prob, stat, errmsg)
end subroutine ecvar_efficient_risk

subroutine ecvar_min_volatility(self, stat, errmsg)
class(efficient_cvar), intent(inout) :: self
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
call raise_error(pfo_not_implemented, 'Please use min_cvar instead.', stat, errmsg)
end subroutine ecvar_min_volatility

subroutine ecvar_max_sharpe(self, risk_free_rate, stat, errmsg)
class(efficient_cvar), intent(inout) :: self
real(kind=dp), intent(in), optional :: risk_free_rate
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
call raise_error(pfo_not_implemented, 'Method not available in EfficientCVaR.', stat, errmsg)
end subroutine ecvar_max_sharpe

subroutine ecvar_max_quadratic_utility(self, risk_aversion, market_neutral, stat, errmsg)
class(efficient_cvar), intent(inout) :: self
real(kind=dp), intent(in), optional :: risk_aversion
logical, intent(in), optional :: market_neutral
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
call raise_error(pfo_not_implemented, 'Method not available in EfficientCVaR.', stat, errmsg)
end subroutine ecvar_max_quadratic_utility

subroutine ecvar_set_weights(self, weights)
class(efficient_cvar), intent(inout) :: self
real(kind=dp), intent(in) :: weights(:)
call raise_error(pfo_not_implemented, 'Method not available in EfficientCVaR.')
end subroutine ecvar_set_weights

!> expected return and CVaR of the portfolio (third element NaN)
function ecvar_portfolio_performance(self, verbose, risk_free_rate) result(perf)
class(efficient_cvar), intent(in) :: self
logical, intent(in), optional :: verbose
real(kind=dp), intent(in), optional :: risk_free_rate
real(kind=dp) :: perf(3)
perf(1) = dot_product(self%weights, self%expected_returns)
perf(2) = cvar_of_losses(-matmul(self%returns, self%weights), self%beta)
perf(3) = nan()
if (present(verbose)) then
   if (verbose) then
      write (output_unit, '(a)') 'Expected annual return: '//fixed(100*perf(1), 1)//'%'
      write (output_unit, '(a)') 'Conditional Value at Risk: '//fixed(100*perf(2), 2)//'%'
   end if
end if
end function ecvar_portfolio_performance

end module pfo_efficient_cvar
