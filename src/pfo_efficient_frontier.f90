!> Mean-variance optimization: a translation of
!> pypfopt.efficient_frontier.EfficientFrontier.
!>
!> Each method builds a quadratic (or linear) program from the weight bounds,
!> linear constraints and additional objectives of the optimizer and solves it with
!> daqp. max_sharpe uses the variable transformation of Cornuejols and Tutuncu
!> (as PyPortfolioOpt does). efficient_risk, which in PyPortfolioOpt has the
!> quadratic constraint w'Sw <= target**2, is solved through its Lagrangian:
!> max mu'w - lambda w'Sw, with lambda found by bisection so that the volatility
!> equals the target.
module pfo_efficient_frontier
use pfo_kinds, only: dp, ticker_len, nan, is_nan, pfo_warn, raise_error, pfo_value_error, &
   pfo_optimization_error, pfo_not_implemented, pfo_instantiation_error
use pfo_linalg, only: pinv
use pfo_qp, only: qp_problem, qp_inf, qp_status_message
use pfo_base, only: base_convex_optimizer, portfolio_performance
use pfo_objective_functions, only: portfolio_variance
implicit none
private
public :: efficient_frontier, new_efficient_frontier

type, extends(base_convex_optimizer) :: efficient_frontier
   real(kind=dp), allocatable :: expected_returns(:)
   real(kind=dp), allocatable :: cov_matrix(:, :)
   logical :: has_expected_returns = .false.
   real(kind=dp) :: max_return_value = 0.0_dp
   logical :: max_return_known = .false.
   real(kind=dp) :: lagrange_multiplier = 0.0_dp !< lambda of the last efficient_risk
contains
   procedure :: min_volatility => ef_min_volatility
   procedure :: max_return => ef_max_return
   procedure :: max_sharpe => ef_max_sharpe
   procedure :: max_quadratic_utility => ef_max_quadratic_utility
   procedure :: efficient_risk => ef_efficient_risk
   procedure :: efficient_return => ef_efficient_return
   procedure :: portfolio_performance => ef_portfolio_performance
   procedure :: init_frontier
end type efficient_frontier

interface efficient_frontier
   module procedure new_efficient_frontier
end interface efficient_frontier

contains

!> create an optimizer from expected returns (optional, may be absent for
!> min_volatility) and a covariance matrix. Weight bounds are (lower, upper),
!> default (0, 1), or per asset (lower_bounds, upper_bounds).
function new_efficient_frontier(expected_returns, cov_matrix, tickers, lower, upper, &
   lower_bounds, upper_bounds, verbose) result(ef)
real(kind=dp), intent(in), optional :: expected_returns(:)
real(kind=dp), intent(in) :: cov_matrix(:, :)
character(len=*), intent(in), optional :: tickers(:)
real(kind=dp), intent(in), optional :: lower, upper, lower_bounds(:), upper_bounds(:)
logical, intent(in), optional :: verbose
type(efficient_frontier) :: ef
call ef%init_frontier(expected_returns, cov_matrix, tickers, lower, upper, lower_bounds, &
   upper_bounds, verbose)
end function new_efficient_frontier

subroutine init_frontier(self, expected_returns, cov_matrix, tickers, lower, upper, &
   lower_bounds, upper_bounds, verbose)
class(efficient_frontier), intent(inout) :: self
real(kind=dp), intent(in), optional :: expected_returns(:)
real(kind=dp), intent(in) :: cov_matrix(:, :)
character(len=*), intent(in), optional :: tickers(:)
real(kind=dp), intent(in), optional :: lower, upper, lower_bounds(:), upper_bounds(:)
logical, intent(in), optional :: verbose
integer :: n
n = size(cov_matrix, 1)
if (present(expected_returns)) then
   if (size(expected_returns) /= n .or. size(cov_matrix, 2) /= n) &
      call raise_error(pfo_value_error, 'Covariance matrix does not match expected returns')
   self%expected_returns = expected_returns
   self%has_expected_returns = .true.
else
   self%has_expected_returns = .false.
end if
self%cov_matrix = cov_matrix
self%max_return_known = .false.
call self%init_convex(n, tickers, lower, upper, lower_bounds, upper_bounds, verbose)
end subroutine init_frontier

!> the minimum volatility portfolio
subroutine ef_min_volatility(self, stat, errmsg)
class(efficient_frontier), intent(inout) :: self
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(qp_problem) :: prob
integer :: i
call self%build_problem(prob, 0)
call prob%add_hessian(2.0_dp*self%cov_matrix, [(i, i=1, self%n_assets)])
call self%make_weight_sum_row(prob, .false.)
call self%solve_problem(prob, stat, errmsg)
end subroutine ef_min_volatility

!> the maximum return portfolio (sum of weights 1, no additional objectives);
!> returns the maximum return
function ef_max_return(self, stat, errmsg) result(max_ret)
class(efficient_frontier), intent(inout) :: self
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
real(kind=dp) :: max_ret
type(qp_problem) :: prob
max_ret = nan()
if (.not. self%has_expected_returns) then
   call raise_error(pfo_value_error, 'no expected returns provided', stat, errmsg)
   return
end if
call self%build_problem(prob, 0, no_objectives=.true.)
prob%f(1:self%n_assets) = -self%expected_returns
call self%make_weight_sum_row(prob, .false.)
call self%solve_problem(prob, stat, errmsg)
if (allocated(self%weights)) max_ret = dot_product(self%weights, self%expected_returns)
end function ef_max_return

!> the tangency (maximum Sharpe ratio) portfolio
subroutine ef_max_sharpe(self, risk_free_rate, stat, errmsg)
class(efficient_frontier), intent(inout) :: self
real(kind=dp), intent(in), optional :: risk_free_rate
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(qp_problem) :: prob
real(kind=dp), allocatable :: row(:)
real(kind=dp) :: rf
integer :: n, k, i
logical :: ok
rf = 0.0_dp
if (present(risk_free_rate)) rf = risk_free_rate
if (.not. self%has_expected_returns) then
   call raise_error(pfo_value_error, 'no expected returns provided', stat, errmsg)
   return
end if
if (maxval(self%expected_returns) <= rf) then
   call raise_error(pfo_value_error, 'at least one of the assets must have an expected '// &
      'return exceeding the risk-free rate', stat, errmsg)
   return
end if
self%risk_free_rate = rf
self%risk_free_rate_set = .true.
n = self%n_assets
if (self%n_additional_objectives > 0) call pfo_warn('max_sharpe transforms the optimization '// &
   'problem so additional objectives may not work as expected.')
! variables: y(n), k
k = n + 1
call self%build_problem(prob, 1, k_index=k)
prob%lb(1:n) = -qp_inf
prob%ub(1:n) = qp_inf
prob%lb(k) = 0.0_dp
call prob%add_hessian(2.0_dp*self%cov_matrix, [(i, i=1, n)])
allocate (row(prob%nx))
row = 0.0_dp
row(1:n) = self%expected_returns - rf
call prob%add_row(row, 1.0_dp, 1.0_dp)
row = 0.0_dp
row(1:n) = 1.0_dp
row(k) = -1.0_dp
call prob%add_row(row, 0.0_dp, 0.0_dp)
call prob%solve(ok)
if (.not. ok) then
   call raise_error(pfo_optimization_error, 'Solver status: '//qp_status_message(prob%status), &
      stat, errmsg)
   return
end if
if (present(stat)) stat = 0
call self%set_solution(prob%x(1:n)/prob%x(k))
end subroutine ef_max_sharpe

!> maximise w'mu - 0.5 * risk_aversion * w'Sw
subroutine ef_max_quadratic_utility(self, risk_aversion, market_neutral, stat, errmsg)
class(efficient_frontier), intent(inout) :: self
real(kind=dp), intent(in), optional :: risk_aversion
logical, intent(in), optional :: market_neutral
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(qp_problem) :: prob
real(kind=dp) :: delta
logical :: mn
integer :: i
delta = 1.0_dp
if (present(risk_aversion)) delta = risk_aversion
mn = .false.
if (present(market_neutral)) mn = market_neutral
if (delta <= 0.0_dp) then
   call raise_error(pfo_value_error, 'risk aversion coefficient must be greater than zero', &
      stat, errmsg)
   return
end if
if (.not. self%has_expected_returns) then
   call raise_error(pfo_value_error, 'no expected returns provided', stat, errmsg)
   return
end if
call self%check_market_neutral_bounds(mn)
call self%build_problem(prob, 0)
prob%f(1:self%n_assets) = prob%f(1:self%n_assets) - self%expected_returns
call prob%add_hessian(delta*self%cov_matrix, [(i, i=1, self%n_assets)])
call self%make_weight_sum_row(prob, mn)
call self%solve_problem(prob, stat, errmsg)
end subroutine ef_max_quadratic_utility

!> maximise return for a target volatility (annualised standard deviation)
subroutine ef_efficient_risk(self, target_volatility, market_neutral, stat, errmsg)
class(efficient_frontier), intent(inout) :: self
real(kind=dp), intent(in) :: target_volatility
logical, intent(in), optional :: market_neutral
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
real(kind=dp) :: global_min_volatility, target_var
logical :: mn
character(len=40) :: buf
mn = .false.
if (present(market_neutral)) mn = market_neutral
if (target_volatility < 0.0_dp) then
   call raise_error(pfo_value_error, 'target_volatility should be a positive float', stat, errmsg)
   return
end if
if (.not. self%has_expected_returns) then
   call raise_error(pfo_value_error, 'no expected returns provided', stat, errmsg)
   return
end if
global_min_volatility = sqrt(1.0_dp/sum(pinv(self%cov_matrix)))
if (target_volatility < global_min_volatility) then
   write (buf, '(f0.3)') global_min_volatility
   call raise_error(pfo_value_error, 'The minimum volatility is '//trim(buf)// &
      '. Please use a higher target_volatility', stat, errmsg)
   return
end if
call self%check_market_neutral_bounds(mn)
target_var = target_volatility**2
call lagrangian_bisection(self, target_var, mn, stat, errmsg)
end subroutine ef_efficient_risk

!> solve max mu'w - extras - lambda w'Sw for the lambda giving variance target_var
subroutine lagrangian_bisection(self, target_var, mn, stat, errmsg)
class(efficient_frontier), intent(inout) :: self
real(kind=dp), intent(in) :: target_var
logical, intent(in) :: mn
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
real(kind=dp), allocatable :: w_hi(:), w(:)
real(kind=dp) :: lo, hi, mid, v
integer :: it
logical :: ok
call solve_at(0.0_dp, w, v, ok)
if (ok .and. v <= target_var*(1.0_dp + 1.0e-10_dp)) then
   call self%set_solution(w)
   self%lagrange_multiplier = 0.0_dp
   if (present(stat)) stat = 0
   return
end if
lo = 0.0_dp
hi = 1.0_dp
do it = 1, 60
   call solve_at(hi, w, v, ok)
   if (ok .and. v <= target_var) exit
   lo = hi
   hi = hi*10.0_dp
end do
if (.not. (ok .and. v <= target_var)) then
   call raise_error(pfo_optimization_error, 'target volatility could not be reached. '// &
      'Please check your objectives/constraints.', stat, errmsg)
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
   if (v > target_var) then
      lo = mid
   else
      hi = mid
      w_hi = w
      if (target_var - v <= 1.0e-13_dp*target_var) exit
   end if
   if (lo > 0.0_dp .and. hi/lo - 1.0_dp < 1.0e-14_dp) exit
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
integer :: i
call self%build_problem(prob, 0)
prob%f(1:self%n_assets) = prob%f(1:self%n_assets) - self%expected_returns
if (lambda > 0.0_dp) call prob%add_hessian(2.0_dp*lambda*self%cov_matrix, &
   [(i, i=1, self%n_assets)])
call self%make_weight_sum_row(prob, mn)
call prob%solve(ok)
if (ok) then
   w = prob%x(1:self%n_assets)
   v = portfolio_variance(w, self%cov_matrix)
else
   v = huge(1.0_dp)
end if
end subroutine solve_at
end subroutine lagrangian_bisection

!> minimise volatility for a target return
subroutine ef_efficient_return(self, target_return, market_neutral, stat, errmsg)
class(efficient_frontier), intent(inout) :: self
real(kind=dp), intent(in) :: target_return
logical, intent(in), optional :: market_neutral
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(qp_problem) :: prob
type(efficient_frontier) :: copy
real(kind=dp), allocatable :: row(:)
logical :: mn
integer :: i, st
mn = .false.
if (present(market_neutral)) mn = market_neutral
if (.not. self%has_expected_returns) then
   call raise_error(pfo_value_error, 'no expected returns provided', stat, errmsg)
   return
end if
if (.not. self%max_return_known) then
   copy = self
   self%max_return_value = copy%max_return(stat=st)
   if (st /= 0) then
      call raise_error(st, 'could not compute the maximum return', stat, errmsg)
      return
   end if
   self%max_return_known = .true.
end if
if (target_return > self%max_return_value) then
   call raise_error(pfo_value_error, 'target_return must be lower than the maximum possible '// &
      'return', stat, errmsg)
   return
end if
call self%check_market_neutral_bounds(mn)
call self%build_problem(prob, 0)
call prob%add_hessian(2.0_dp*self%cov_matrix, [(i, i=1, self%n_assets)])
allocate (row(prob%nx))
row = 0.0_dp
row(1:self%n_assets) = self%expected_returns
call prob%add_row(row, target_return, qp_inf)
call self%make_weight_sum_row(prob, mn)
call self%solve_problem(prob, stat, errmsg)
end subroutine ef_efficient_return

!> expected return, volatility and Sharpe ratio of the optimised portfolio
function ef_portfolio_performance(self, verbose, risk_free_rate) result(perf)
class(efficient_frontier), intent(in) :: self
logical, intent(in), optional :: verbose
real(kind=dp), intent(in), optional :: risk_free_rate
real(kind=dp) :: perf(3)
real(kind=dp) :: rf
rf = 0.0_dp
if (present(risk_free_rate)) rf = risk_free_rate
if (self%risk_free_rate_set) then
   if (present(risk_free_rate)) then
      if (risk_free_rate /= self%risk_free_rate) call pfo_warn('The risk_free_rate provided to '// &
         'portfolio_performance is different to the one used by max_sharpe. Using the previous value.')
   end if
   rf = self%risk_free_rate
end if
if (self%has_expected_returns) then
   perf = portfolio_performance(self%weights, self%expected_returns, self%cov_matrix, verbose, rf)
else
   perf = portfolio_performance(self%weights, cov_matrix=self%cov_matrix, verbose=verbose, &
      risk_free_rate=rf)
end if
end function ef_portfolio_performance

end module pfo_efficient_frontier
