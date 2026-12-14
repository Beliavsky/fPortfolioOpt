!> Mean-semivariance optimization: a translation of
!> pypfopt.efficient_frontier.EfficientSemivariance.
!>
!> With B = (returns - benchmark)/sqrt(T), the semivariance of w is sum(n**2)
!> where n = max(0, -B w). The programs use the variables x = [w, n] with
!> n >= 0 and B w + n >= 0, which is equivalent to PyPortfolioOpt's
!> B w - p + n = 0, p, n >= 0. efficient_risk is solved through its Lagrangian,
!> as in EfficientFrontier.
module pfo_efficient_semivariance
use pfo_kinds, only: dp, fixed, is_nan, pfo_warn, raise_error, pfo_value_error, pfo_optimization_error, &
   pfo_not_implemented, output_unit
use pfo_qp, only: qp_problem, qp_inf
use pfo_stats, only: drop_any_nan_rows
use pfo_efficient_frontier, only: efficient_frontier
implicit none
private
public :: efficient_semivariance

type, extends(efficient_frontier) :: efficient_semivariance
   real(kind=dp), allocatable :: returns(:, :)  !< historic returns (T, n)
   real(kind=dp) :: benchmark = 0.0_dp
   integer :: frequency = 252
contains
   procedure :: min_semivariance
   procedure :: min_volatility => es_min_volatility
   procedure :: max_sharpe => es_max_sharpe
   procedure :: max_quadratic_utility => es_max_quadratic_utility
   procedure :: efficient_risk => es_efficient_risk
   procedure :: efficient_return => es_efficient_return
   procedure :: portfolio_performance => es_portfolio_performance
   procedure, private :: build_semivariance
end type efficient_semivariance

interface efficient_semivariance
   module procedure new_efficient_semivariance
end interface efficient_semivariance

contains

!> create an optimizer from expected returns and historic returns (T, n);
!> rows of returns with NaN are removed. benchmark is the return below which
!> returns count as downside (default 0), frequency annualises (default 252).
function new_efficient_semivariance(expected_returns, returns, frequency, benchmark, tickers, &
   lower, upper, lower_bounds, upper_bounds, verbose) result(es)
real(kind=dp), intent(in) :: expected_returns(:), returns(:, :)
integer, intent(in), optional :: frequency
real(kind=dp), intent(in), optional :: benchmark
character(len=*), intent(in), optional :: tickers(:)
real(kind=dp), intent(in), optional :: lower, upper, lower_bounds(:), upper_bounds(:)
logical, intent(in), optional :: verbose
type(efficient_semivariance) :: es
real(kind=dp), allocatable :: zero(:, :)
integer :: n
n = size(returns, 2)
allocate (zero(n, n))
zero = 0.0_dp
call es%init_frontier(expected_returns, zero, tickers, lower, upper, lower_bounds, upper_bounds, &
   verbose)
if (any(is_nan(returns))) then
   call pfo_warn('Removing NaNs from returns')
   call drop_any_nan_rows(returns, es%returns)
else
   es%returns = returns
end if
if (size(returns, 2) /= size(expected_returns)) call raise_error(pfo_value_error, &
   'returns columns do not match expected_returns. Please check your tickers.')
es%frequency = 252
if (present(frequency)) es%frequency = frequency
es%benchmark = 0.0_dp
if (present(benchmark)) es%benchmark = benchmark
end function new_efficient_semivariance

!> problem in x = [w(n), n(T)] with B w + n >= 0, n >= 0, and the objective
!> weight_n * sum(n**2) (in the 0.5 x'Hx convention H = 2 weight_n I)
subroutine build_semivariance(self, prob, weight_n)
class(efficient_semivariance), intent(in) :: self
type(qp_problem), intent(inout) :: prob
real(kind=dp), intent(in) :: weight_n
real(kind=dp), allocatable :: rows(:, :)
integer :: t, n, i
t = size(self%returns, 1)
n = self%n_assets
call self%build_problem(prob, t)
prob%lb(n + 1:n + t) = 0.0_dp
allocate (rows(t, prob%nx))
rows = 0.0_dp
rows(:, 1:n) = (self%returns - self%benchmark)/sqrt(real(t, dp))
do i = 1, t
   rows(i, n + i) = 1.0_dp
   prob%h(n + i, n + i) = prob%h(n + i, n + i) + 2.0_dp*weight_n
end do
if (weight_n /= 0.0_dp) prob%quadratic = .true.
call prob%add_rows(rows, [(0.0_dp, i=1, t)], [(qp_inf, i=1, t)])
end subroutine build_semivariance

!> the minimum semivariance portfolio
subroutine min_semivariance(self, market_neutral, stat, errmsg)
class(efficient_semivariance), intent(inout) :: self
logical, intent(in), optional :: market_neutral
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(qp_problem) :: prob
logical :: mn
mn = .false.
if (present(market_neutral)) mn = market_neutral
call self%check_market_neutral_bounds(mn)
call self%build_semivariance(prob, 1.0_dp)
call self%make_weight_sum_row(prob, mn)
call self%solve_problem(prob, stat, errmsg)
end subroutine min_semivariance

subroutine es_min_volatility(self, stat, errmsg)
class(efficient_semivariance), intent(inout) :: self
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
call raise_error(pfo_not_implemented, 'Please use min_semivariance instead.', stat, errmsg)
end subroutine es_min_volatility

subroutine es_max_sharpe(self, risk_free_rate, stat, errmsg)
class(efficient_semivariance), intent(inout) :: self
real(kind=dp), intent(in), optional :: risk_free_rate
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
call raise_error(pfo_not_implemented, 'Method not available in EfficientSemivariance', stat, &
   errmsg)
end subroutine es_max_sharpe

!> maximise w'mu/frequency - 0.5 * risk_aversion * semivariance (not annualised)
subroutine es_max_quadratic_utility(self, risk_aversion, market_neutral, stat, errmsg)
class(efficient_semivariance), intent(inout) :: self
real(kind=dp), intent(in), optional :: risk_aversion
logical, intent(in), optional :: market_neutral
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(qp_problem) :: prob
real(kind=dp) :: delta
logical :: mn
delta = 1.0_dp
if (present(risk_aversion)) delta = risk_aversion
mn = .false.
if (present(market_neutral)) mn = market_neutral
if (delta <= 0.0_dp) then
   call raise_error(pfo_value_error, 'risk aversion coefficient must be greater than zero', &
      stat, errmsg)
   return
end if
call self%check_market_neutral_bounds(mn)
call self%build_semivariance(prob, 0.5_dp*delta)
prob%f(1:self%n_assets) = prob%f(1:self%n_assets) - self%expected_returns/self%frequency
call self%make_weight_sum_row(prob, mn)
call self%solve_problem(prob, stat, errmsg)
end subroutine es_max_quadratic_utility

!> maximise return for a target (annualised) semideviation
subroutine es_efficient_risk(self, target_volatility, market_neutral, stat, errmsg)
class(efficient_semivariance), intent(inout) :: self
real(kind=dp), intent(in) :: target_volatility !< the target semideviation
logical, intent(in), optional :: market_neutral
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
real(kind=dp), allocatable :: w(:), w_hi(:)
real(kind=dp) :: target, v, lo, hi, mid
integer :: it
logical :: mn, ok
mn = .false.
if (present(market_neutral)) mn = market_neutral
call self%check_market_neutral_bounds(mn)
target = target_volatility**2
call solve_at(0.0_dp, w, v, ok)
if (ok .and. v <= target*(1.0_dp + 1.0e-10_dp)) then
   call self%set_solution(w)
   if (present(stat)) stat = 0
   return
end if
lo = 0.0_dp
hi = 1.0_dp
do it = 1, 60
   call solve_at(hi, w, v, ok)
   if (ok .and. v <= target) exit
   lo = hi
   hi = hi*10.0_dp
end do
if (.not. (ok .and. v <= target)) then
   call raise_error(pfo_optimization_error, 'target semideviation could not be reached', stat, &
      errmsg)
   return
end if
w_hi = w
do it = 1, 300
   if (lo > 0.0_dp) then
      mid = sqrt(lo*hi)
   else
      mid = 0.25_dp*hi
   end if
   call solve_at(mid, w, v, ok)
   if (.not. ok) exit
   if (v > target) then
      lo = mid
   else
      hi = mid
      w_hi = w
      if (target - v <= 1.0e-12_dp*target) exit
   end if
   if (lo > 0.0_dp .and. hi/lo - 1.0_dp < 1.0e-13_dp) exit
end do
call self%set_solution(w_hi)
self%lagrange_multiplier = hi
if (present(stat)) stat = 0
contains
subroutine solve_at(lambda, w, v, ok)
real(kind=dp), intent(in) :: lambda
real(kind=dp), allocatable, intent(out) :: w(:)
real(kind=dp), intent(out) :: v
logical, intent(out) :: ok
type(qp_problem) :: prob
call self%build_semivariance(prob, lambda*self%frequency)
prob%f(1:self%n_assets) = prob%f(1:self%n_assets) - self%expected_returns
call self%make_weight_sum_row(prob, mn)
call prob%solve(ok)
if (ok) then
   w = prob%x(1:self%n_assets)
   v = annual_semivariance(self, w)
else
   v = huge(1.0_dp)
end if
end subroutine solve_at
end subroutine es_efficient_risk

!> minimise semivariance for a target return
subroutine es_efficient_return(self, target_return, market_neutral, stat, errmsg)
class(efficient_semivariance), intent(inout) :: self
real(kind=dp), intent(in) :: target_return
logical, intent(in), optional :: market_neutral
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(qp_problem) :: prob
real(kind=dp), allocatable :: row(:)
logical :: mn
mn = .false.
if (present(market_neutral)) mn = market_neutral
if (target_return < 0.0_dp) then
   call raise_error(pfo_value_error, 'target_return should be a positive float', stat, errmsg)
   return
end if
if (target_return > maxval(abs(self%expected_returns))) then
   call raise_error(pfo_value_error, 'target_return must be lower than the largest expected '// &
      'return', stat, errmsg)
   return
end if
call self%check_market_neutral_bounds(mn)
call self%build_semivariance(prob, 1.0_dp)
allocate (row(prob%nx))
row = 0.0_dp
row(1:self%n_assets) = self%expected_returns
call prob%add_row(row, target_return, qp_inf)
call self%make_weight_sum_row(prob, mn)
call self%solve_problem(prob, stat, errmsg)
end subroutine es_efficient_return

!> annualised semivariance of the portfolio returns
real(kind=dp) function annual_semivariance(self, w)
class(efficient_semivariance), intent(in) :: self
real(kind=dp), intent(in) :: w(:)
real(kind=dp), allocatable :: drops(:)
drops = min(matmul(self%returns, w) - self%benchmark, 0.0_dp)
annual_semivariance = sum(drops**2)/size(drops)*self%frequency
end function annual_semivariance

!> expected return, semideviation and Sortino ratio
function es_portfolio_performance(self, verbose, risk_free_rate) result(perf)
class(efficient_semivariance), intent(in) :: self
logical, intent(in), optional :: verbose
real(kind=dp), intent(in), optional :: risk_free_rate
real(kind=dp) :: perf(3)
real(kind=dp) :: rf
rf = 0.0_dp
if (present(risk_free_rate)) rf = risk_free_rate
perf(1) = dot_product(self%weights, self%expected_returns)
perf(2) = sqrt(annual_semivariance(self, self%weights))
perf(3) = (perf(1) - rf)/perf(2)
if (present(verbose)) then
   if (verbose) then
      write (output_unit, '(a)') 'Expected annual return: '//fixed(100*perf(1), 1)//'%'
      write (output_unit, '(a)') 'Annual semi-deviation: '//fixed(100*perf(2), 1)//'%'
      write (output_unit, '(a)') 'Sortino Ratio: '//fixed(perf(3), 2)
   end if
end if
end function es_portfolio_performance

end module pfo_efficient_semivariance
