!> Base classes of the optimizers: a translation of pypfopt.base_optimizer.
!>
!> base_optimizer holds the tickers and weights. base_convex_optimizer adds weight
!> bounds, linear constraints and additional objective terms, which the
!> optimizers turn into a quadratic or linear program (module pfo_qp) instead of a
!> cvxpy problem. Objectives that are not quadratic are given as objects extending
!> custom_objective and minimised with SLSQP (https://github.com/jacobwilliams/slsqp,
!> BSD-3-Clause license, Copyright (c) 2016-2025 Jacob Williams).
module pfo_base
use pfo_kinds, only: dp, fixed, ticker_len, nan, is_nan, is_finite, pos_inf, neg_inf, pfo_warn, &
   raise_error, round_half_even, pfo_value_error, pfo_type_error, pfo_optimization_error, &
   pfo_not_implemented, pfo_io_error, output_unit
use pfo_qp, only: qp_problem, qp_inf, qp_status_message
use pfo_objective_functions, only: portfolio_variance, portfolio_return, sharpe_ratio
use slsqp_module, only: slsqp_solver
implicit none
private
public :: base_optimizer, base_convex_optimizer, portfolio_performance, custom_objective, &
   custom_constraints, default_tickers, format_real, ticker_index

!> holds the tickers and the weights of a portfolio
type :: base_optimizer
   integer :: n_assets = 0
   character(len=ticker_len), allocatable :: tickers(:)
   real(kind=dp), allocatable :: weights(:)     !< the weights, in the order of tickers
   real(kind=dp) :: risk_free_rate = 0.0_dp     !< risk-free rate used by max_sharpe
   logical :: risk_free_rate_set = .false.
contains
   procedure :: init_base
   procedure :: set_weights
   procedure :: clean_weights
   procedure :: save_weights_to_file
   procedure :: weight => weight_of_ticker
   procedure :: print_weights
end type base_optimizer

!> an objective that is not a quadratic function of the weights, minimised by SLSQP
type, abstract :: custom_objective
contains
   procedure(objective_value), deferred :: value
   procedure :: gradient => objective_fd_gradient !< override for an analytic gradient
end type custom_objective

!> nonlinear constraints c(w) of nonconvex_objective: the first meq must be = 0,
!> the others >= 0
type, abstract :: custom_constraints
   integer :: m = 0    !< number of constraints
   integer :: meq = 0  !< number of equality constraints (the first meq)
contains
   procedure(constraints_value), deferred :: value
   procedure :: jacobian => constraints_fd_jacobian
end type custom_constraints

abstract interface
   function objective_value(self, w) result(f)
      import :: custom_objective, dp
      class(custom_objective), intent(inout) :: self
      real(kind=dp), intent(in) :: w(:)
      real(kind=dp) :: f
   end function objective_value
   function constraints_value(self, w) result(c)
      import :: custom_constraints, dp
      class(custom_constraints), intent(inout) :: self
      real(kind=dp), intent(in) :: w(:)
      real(kind=dp) :: c(self%m)
   end function constraints_value
end interface

!> an optimizer with bounds, linear constraints and additional objectives
type, extends(base_optimizer) :: base_convex_optimizer
   real(kind=dp), allocatable :: lower_bounds(:), upper_bounds(:)
   ! linear constraints con_lo <= con_a w <= con_hi
   integer :: n_constraints = 0
   real(kind=dp), allocatable :: con_a(:, :), con_lo(:), con_hi(:)
   ! additional objectives: w' obj_p w + obj_q' w + obj_c, plus transaction costs
   real(kind=dp), allocatable :: obj_p(:, :), obj_q(:)
   real(kind=dp) :: obj_c = 0.0_dp
   integer :: n_tc = 0
   real(kind=dp), allocatable :: tc_prev(:, :), tc_k(:)
   integer :: n_additional_objectives = 0
   logical :: market_neutral = .false.
   logical :: verbose = .false.
contains
   procedure :: init_convex
   procedure :: map_bounds
   procedure :: add_constraint
   procedure :: add_sector_constraints
   procedure :: add_l2_reg
   procedure :: add_transaction_cost
   procedure :: add_ex_ante_tracking_error
   procedure :: add_ex_post_tracking_error
   procedure :: add_quadratic_objective
   procedure :: additional_objective_value
   procedure :: build_problem
   procedure :: make_weight_sum_row
   procedure :: check_market_neutral_bounds
   procedure :: solve_problem
   procedure :: set_solution
   procedure :: convex_objective
   procedure :: nonconvex_objective
end type base_convex_optimizer

!> SLSQP solver carrying the problem data for the callbacks
type, extends(slsqp_solver) :: pfo_slsqp
   class(base_convex_optimizer), pointer :: opt => null()
   class(custom_objective), pointer :: obj => null()
   class(custom_constraints), pointer :: cons => null()
   logical :: with_linear = .true.   !< include the linear constraints of opt
   logical :: sum_to_one = .true.
   integer :: n_eq_lin = 0, n_ineq_lin = 0
   real(kind=dp), allocatable :: eq_a(:, :), eq_b(:), in_a(:, :), in_b(:)
end type pfo_slsqp

contains

!> labels "0", "1", ... used when no tickers are given
function default_tickers(n) result(t)
integer, intent(in) :: n
character(len=ticker_len) :: t(n)
integer :: i
do i = 1, n
   write (t(i), '(i0)') i - 1
end do
end function default_tickers

!> position of a ticker in a list (0 if absent)
integer function ticker_index(tickers, ticker)
character(len=*), intent(in) :: tickers(:), ticker
integer :: i
ticker_index = 0
do i = 1, size(tickers)
   if (trim(tickers(i)) == trim(ticker)) then
      ticker_index = i
      return
   end if
end do
end function ticker_index

subroutine init_base(self, n_assets, tickers)
class(base_optimizer), intent(inout) :: self
integer, intent(in) :: n_assets
character(len=*), intent(in), optional :: tickers(:)
self%n_assets = n_assets
if (allocated(self%tickers)) deallocate (self%tickers)
allocate (self%tickers(n_assets))
if (present(tickers)) then
   self%tickers = tickers
else
   self%tickers = default_tickers(n_assets)
end if
if (allocated(self%weights)) deallocate (self%weights)
self%risk_free_rate_set = .false.
end subroutine init_base

!> set the weights (in the order of the tickers)
subroutine set_weights(self, weights)
class(base_optimizer), intent(inout) :: self
real(kind=dp), intent(in) :: weights(:)
self%weights = weights
end subroutine set_weights

!> weights with values below cutoff (default 1e-4) in absolute value set to zero,
!> then rounded to rounding decimals (default 5; 0 for no rounding)
function clean_weights(self, cutoff, rounding, stat) result(w)
class(base_optimizer), intent(in) :: self
real(kind=dp), intent(in), optional :: cutoff
integer, intent(in), optional :: rounding
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: w(:)
real(kind=dp) :: c
integer :: r
if (present(stat)) stat = 0
if (.not. allocated(self%weights)) then
   call raise_error(pfo_value_error, 'Weights not yet computed', stat)
   return
end if
c = 1.0e-4_dp
if (present(cutoff)) c = cutoff
r = 5
if (present(rounding)) r = rounding
if (r < 0) then
   call raise_error(pfo_value_error, 'rounding must be a positive integer', stat)
   return
end if
w = self%weights
where (abs(w) < c) w = 0.0_dp
if (r > 0) w = round_half_even(w, r)
w = w + 0.0_dp
where (w == 0.0_dp) w = 0.0_dp ! no signed zeros
end function clean_weights

!> weight of the asset with the given ticker
real(kind=dp) function weight_of_ticker(self, ticker)
class(base_optimizer), intent(in) :: self
character(len=*), intent(in) :: ticker
integer :: i
i = ticker_index(self%tickers, ticker)
if (i == 0 .or. .not. allocated(self%weights)) then
   weight_of_ticker = nan()
else
   weight_of_ticker = self%weights(i)
end if
end function weight_of_ticker

!> print "ticker weight" lines (of the cleaned weights by default)
subroutine print_weights(self, unit, raw)
class(base_optimizer), intent(in) :: self
integer, intent(in), optional :: unit
logical, intent(in), optional :: raw
real(kind=dp), allocatable :: w(:)
integer :: u, i
logical :: raw_
u = output_unit
if (present(unit)) u = unit
raw_ = .false.
if (present(raw)) raw_ = raw
if (raw_) then
   w = self%weights
else
   w = self%clean_weights()
end if
do i = 1, self%n_assets
   write (u, '(a10,1x,f10.5)') self%tickers(i), w(i)
end do
end subroutine print_weights

!> a real number written like Python's repr of a rounded float (e.g. 0.1234, -1.0)
function format_real(x) result(s)
real(kind=dp), intent(in) :: x
character(len=:), allocatable :: s
character(len=40) :: buf
integer :: k
write (buf, '(f0.12)') x
s = trim(adjustl(buf))
k = len(s)
do while (k > 1)
   if (s(k:k) /= '0') exit
   k = k - 1
end do
s = s(1:k)
if (s(len(s):len(s)) == '.') s = s//'0'
if (s(1:1) == '.') s = '0'//s
if (len(s) >= 2) then
   if (s(1:2) == '-.') s = '-0'//s(2:)
end if
if (s == '-0.0') s = '0.0'
end function format_real

!> save the cleaned weights to a .csv, .json or .txt file
subroutine save_weights_to_file(self, filename, stat)
class(base_optimizer), intent(in) :: self
character(len=*), intent(in), optional :: filename
integer, intent(out), optional :: stat
character(len=:), allocatable :: fname, ext
real(kind=dp), allocatable :: w(:)
integer :: unit, i, k
fname = 'weights.csv'
if (present(filename)) fname = filename
if (present(stat)) stat = 0
k = index(fname, '.', back=.true.)
ext = to_lower(fname(k + 1:))
w = self%clean_weights()
select case (ext)
case ('csv')
   open (newunit=unit, file=fname, status='replace', action='write')
   do i = 1, self%n_assets
      write (unit, '(a)') trim(self%tickers(i))//','//format_real(w(i))
   end do
   close (unit)
case ('json')
   open (newunit=unit, file=fname, status='replace', action='write')
   write (unit, '(a)', advance='no') '{'
   do i = 1, self%n_assets
      if (i > 1) write (unit, '(a)', advance='no') ', '
      write (unit, '(a)', advance='no') '"'//trim(self%tickers(i))//'": '//format_real(w(i))
   end do
   write (unit, '(a)') '}'
   close (unit)
case ('txt')
   open (newunit=unit, file=fname, status='replace', action='write')
   write (unit, '(a)', advance='no') '{'
   do i = 1, self%n_assets
      if (i > 1) write (unit, '(a)', advance='no') ', '
      write (unit, '(a)', advance='no') "'"//trim(self%tickers(i))//"': "//format_real(w(i))
   end do
   write (unit, '(a)') '}'
   close (unit)
case default
   call raise_error(pfo_not_implemented, 'Only supports .txt .json .csv', stat)
end select
end subroutine save_weights_to_file

pure function to_lower(s) result(t)
character(len=*), intent(in) :: s
character(len=len(s)) :: t
integer :: i
t = s
do i = 1, len(s)
   if (s(i:i) >= 'A' .and. s(i:i) <= 'Z') t(i:i) = achar(iachar(s(i:i)) + 32)
end do
end function to_lower

!> expected return, volatility and Sharpe ratio of a portfolio. If expected_returns
!> is absent, only the volatility is computed (the others are NaN).
function portfolio_performance(weights, expected_returns, cov_matrix, verbose, risk_free_rate, &
   unit) result(perf)
real(kind=dp), intent(in) :: weights(:)
real(kind=dp), intent(in), optional :: expected_returns(:)
real(kind=dp), intent(in) :: cov_matrix(:, :)
logical, intent(in), optional :: verbose
real(kind=dp), intent(in), optional :: risk_free_rate
integer, intent(in), optional :: unit
real(kind=dp) :: perf(3)
real(kind=dp) :: rf
logical :: verb
integer :: u
rf = 0.0_dp
if (present(risk_free_rate)) rf = risk_free_rate
verb = .false.
if (present(verbose)) verb = verbose
u = output_unit
if (present(unit)) u = unit
perf(2) = sqrt(portfolio_variance(weights, cov_matrix))
if (present(expected_returns)) then
   perf(1) = portfolio_return(weights, expected_returns, negative=.false.)
   perf(3) = sharpe_ratio(weights, expected_returns, cov_matrix, risk_free_rate=rf, &
      negative=.false.)
   if (verb) then
      write (u, '(a)') 'Expected annual return: '//fixed(100*perf(1), 1)//'%'
      write (u, '(a)') 'Annual volatility: '//fixed(100*perf(2), 1)//'%'
      write (u, '(a)') 'Sharpe Ratio: '//fixed(perf(3), 2)
   end if
else
   perf(1) = nan()
   perf(3) = nan()
   if (verb) write (u, '(a)') 'Annual volatility: '//fixed(100*perf(2), 1)//'%'
end if
end function portfolio_performance

!-----------------------------------------------------------------------------
! base_convex_optimizer
!-----------------------------------------------------------------------------

!> initialise with n assets and weight bounds: either the scalar pair
!> (lower, upper), default (0, 1), or per-asset arrays lower_bounds and upper_bounds
!> (NaN or infinite entries mean no bound)
subroutine init_convex(self, n_assets, tickers, lower, upper, lower_bounds, upper_bounds, &
   verbose)
class(base_convex_optimizer), intent(inout) :: self
integer, intent(in) :: n_assets
character(len=*), intent(in), optional :: tickers(:)
real(kind=dp), intent(in), optional :: lower, upper
real(kind=dp), intent(in), optional :: lower_bounds(:), upper_bounds(:)
logical, intent(in), optional :: verbose
call self%init_base(n_assets, tickers)
self%n_constraints = 0
if (allocated(self%con_a)) deallocate (self%con_a, self%con_lo, self%con_hi)
allocate (self%con_a(0, n_assets), self%con_lo(0), self%con_hi(0))
if (allocated(self%obj_p)) deallocate (self%obj_p, self%obj_q)
allocate (self%obj_p(n_assets, n_assets), self%obj_q(n_assets))
self%obj_p = 0.0_dp
self%obj_q = 0.0_dp
self%obj_c = 0.0_dp
self%n_tc = 0
if (allocated(self%tc_prev)) deallocate (self%tc_prev, self%tc_k)
allocate (self%tc_prev(n_assets, 0), self%tc_k(0))
self%n_additional_objectives = 0
self%market_neutral = .false.
self%verbose = .false.
if (present(verbose)) self%verbose = verbose
call self%map_bounds(lower, upper, lower_bounds, upper_bounds)
end subroutine init_convex

!> set the weight bounds (see init_convex)
subroutine map_bounds(self, lower, upper, lower_bounds, upper_bounds)
class(base_convex_optimizer), intent(inout) :: self
real(kind=dp), intent(in), optional :: lower, upper
real(kind=dp), intent(in), optional :: lower_bounds(:), upper_bounds(:)
integer :: n
n = self%n_assets
if (allocated(self%lower_bounds)) deallocate (self%lower_bounds, self%upper_bounds)
allocate (self%lower_bounds(n), self%upper_bounds(n))
self%lower_bounds = 0.0_dp
self%upper_bounds = 1.0_dp
if (present(lower)) self%lower_bounds = lower
if (present(upper)) self%upper_bounds = upper
if (present(lower_bounds)) then
   self%lower_bounds = lower_bounds
   where (is_nan(self%lower_bounds)) self%lower_bounds = neg_inf()
end if
if (present(upper_bounds)) then
   self%upper_bounds = upper_bounds
   where (is_nan(self%upper_bounds)) self%upper_bounds = pos_inf()
end if
end subroutine map_bounds

!> add the linear constraint lo <= a'w <= hi (omit lo or hi for a one-sided
!> constraint, give lo = hi for an equality)
subroutine add_constraint(self, a, lo, hi)
class(base_convex_optimizer), intent(inout) :: self
real(kind=dp), intent(in) :: a(:)
real(kind=dp), intent(in), optional :: lo, hi
real(kind=dp), allocatable :: tmp(:, :)
integer :: m
m = self%n_constraints
allocate (tmp(m + 1, self%n_assets))
tmp(1:m, :) = self%con_a
tmp(m + 1, :) = a
call move_alloc(tmp, self%con_a)
self%con_lo = [self%con_lo, neg_inf()]
self%con_hi = [self%con_hi, pos_inf()]
if (present(lo)) self%con_lo(m + 1) = lo
if (present(hi)) self%con_hi(m + 1) = hi
self%n_constraints = m + 1
end subroutine add_constraint

!> sector constraints: sector_mapper(i) is the sector of asset i;
!> sum of weights in sector lower_sectors(k) >= lower_values(k), and in
!> upper_sectors(k) <= upper_values(k)
subroutine add_sector_constraints(self, sector_mapper, lower_sectors, lower_values, &
   upper_sectors, upper_values)
class(base_convex_optimizer), intent(inout) :: self
character(len=*), intent(in) :: sector_mapper(:)
character(len=*), intent(in) :: lower_sectors(:), upper_sectors(:)
real(kind=dp), intent(in) :: lower_values(:), upper_values(:)
real(kind=dp) :: a(self%n_assets)
integer :: k
if (any(self%lower_bounds < 0.0_dp)) &
   call pfo_warn('Sector constraints may not produce reasonable results if shorts are allowed.')
do k = 1, size(upper_sectors)
   a = merge(1.0_dp, 0.0_dp, sector_mapper == upper_sectors(k))
   call self%add_constraint(a, hi=upper_values(k))
end do
do k = 1, size(lower_sectors)
   a = merge(1.0_dp, 0.0_dp, sector_mapper == lower_sectors(k))
   call self%add_constraint(a, lo=lower_values(k))
end do
end subroutine add_sector_constraints

!> add the objective w' p w + q' w + c
subroutine add_quadratic_objective(self, p, q, c)
class(base_convex_optimizer), intent(inout) :: self
real(kind=dp), intent(in), optional :: p(:, :), q(:)
real(kind=dp), intent(in), optional :: c
if (present(p)) self%obj_p = self%obj_p + 0.5_dp*(p + transpose(p))
if (present(q)) self%obj_q = self%obj_q + q
if (present(c)) self%obj_c = self%obj_c + c
self%n_additional_objectives = self%n_additional_objectives + 1
end subroutine add_quadratic_objective

!> L2 regularisation gamma * sum(w**2) (gamma = 1 by default)
subroutine add_l2_reg(self, gamma)
class(base_convex_optimizer), intent(inout) :: self
real(kind=dp), intent(in), optional :: gamma
real(kind=dp) :: g
integer :: i
g = 1.0_dp
if (present(gamma)) g = gamma
do i = 1, self%n_assets
   self%obj_p(i, i) = self%obj_p(i, i) + g
end do
self%n_additional_objectives = self%n_additional_objectives + 1
end subroutine add_l2_reg

!> transaction cost k * sum(|w - w_prev|) (k = 0.001 by default)
subroutine add_transaction_cost(self, w_prev, k)
class(base_convex_optimizer), intent(inout) :: self
real(kind=dp), intent(in) :: w_prev(:)
real(kind=dp), intent(in), optional :: k
real(kind=dp), allocatable :: tmp(:, :)
real(kind=dp) :: kk
kk = 0.001_dp
if (present(k)) kk = k
allocate (tmp(self%n_assets, self%n_tc + 1))
tmp(:, 1:self%n_tc) = self%tc_prev
tmp(:, self%n_tc + 1) = w_prev
call move_alloc(tmp, self%tc_prev)
self%tc_k = [self%tc_k, kk]
self%n_tc = self%n_tc + 1
self%n_additional_objectives = self%n_additional_objectives + 1
end subroutine add_transaction_cost

!> ex-ante tracking error (w - b)' cov (w - b)
subroutine add_ex_ante_tracking_error(self, cov_matrix, benchmark_weights)
class(base_convex_optimizer), intent(inout) :: self
real(kind=dp), intent(in) :: cov_matrix(:, :), benchmark_weights(:)
call self%add_quadratic_objective(cov_matrix, -2.0_dp*matmul(cov_matrix, benchmark_weights), &
   dot_product(benchmark_weights, matmul(cov_matrix, benchmark_weights)))
end subroutine add_ex_ante_tracking_error

!> ex-post tracking error: sum of squared deviations from their mean of R w - r_b
subroutine add_ex_post_tracking_error(self, historic_returns, benchmark_returns)
class(base_convex_optimizer), intent(inout) :: self
real(kind=dp), intent(in) :: historic_returns(:, :), benchmark_returns(:)
real(kind=dp), allocatable :: rc(:, :), bc(:)
integer :: j, t
t = size(benchmark_returns)
rc = historic_returns
do j = 1, size(rc, 2)
   rc(:, j) = rc(:, j) - sum(rc(:, j))/t
end do
bc = benchmark_returns - sum(benchmark_returns)/t
call self%add_quadratic_objective(matmul(transpose(rc), rc), -2.0_dp*matmul(bc, rc), sum(bc**2))
end subroutine add_ex_post_tracking_error

!> value of the additional objectives at w
real(kind=dp) function additional_objective_value(self, w)
class(base_convex_optimizer), intent(in) :: self
real(kind=dp), intent(in) :: w(:)
integer :: k
additional_objective_value = dot_product(w, matmul(self%obj_p, w)) + dot_product(self%obj_q, w) &
   + self%obj_c
do k = 1, self%n_tc
   additional_objective_value = additional_objective_value + self%tc_k(k)*sum(abs(w - self%tc_prev(:, k)))
end do
end function additional_objective_value

!> start a problem in the variables x = [w(n), extra(nextra), transaction cost
!> variables], with the bounds, linear constraints and additional objectives of
!> the optimizer. If k_index is given (max_sharpe), the bounds and constraints are
!> homogenised with the variable x(k_index): lo*k <= a'w <= hi*k.
subroutine build_problem(self, prob, nextra, k_index, no_objectives)
class(base_convex_optimizer), intent(in) :: self
type(qp_problem), intent(inout) :: prob
integer, intent(in) :: nextra
integer, intent(in), optional :: k_index
logical, intent(in), optional :: no_objectives
real(kind=dp), allocatable :: row(:)
integer :: n, nx, i, k, off, j
logical :: homog, objs
n = self%n_assets
nx = n + nextra + 2*n*self%n_tc
homog = present(k_index)
objs = .true.
if (present(no_objectives)) objs = .not. no_objectives
call prob%init(nx)
allocate (row(nx))
! bounds
if (homog) then
   do i = 1, n
      if (is_finite(self%lower_bounds(i))) then
         row = 0.0_dp; row(i) = 1.0_dp; row(k_index) = -self%lower_bounds(i)
         call prob%add_row(row, 0.0_dp, qp_inf)
      end if
      if (is_finite(self%upper_bounds(i))) then
         row = 0.0_dp; row(i) = 1.0_dp; row(k_index) = -self%upper_bounds(i)
         call prob%add_row(row, -qp_inf, 0.0_dp)
      end if
   end do
else
   prob%lb(1:n) = self%lower_bounds
   prob%ub(1:n) = self%upper_bounds
end if
! linear constraints
do j = 1, self%n_constraints
   row = 0.0_dp
   row(1:n) = self%con_a(j, :)
   if (homog) then
      if (self%con_lo(j) == self%con_hi(j)) then
         row(k_index) = -self%con_lo(j)
         call prob%add_row(row, 0.0_dp, 0.0_dp)
      else
         if (is_finite(self%con_lo(j))) then
            row(k_index) = -self%con_lo(j)
            call prob%add_row(row, 0.0_dp, qp_inf)
         end if
         if (is_finite(self%con_hi(j))) then
            row(k_index) = -self%con_hi(j)
            call prob%add_row(row, -qp_inf, 0.0_dp)
         end if
      end if
   else
      call prob%add_row(row, self%con_lo(j), self%con_hi(j))
   end if
end do
if (.not. objs) return
! additional objectives (0.5 x'Hx convention: H = 2P)
if (any(self%obj_p /= 0.0_dp)) call prob%add_hessian(2.0_dp*self%obj_p, [(i, i=1, n)])
prob%f(1:n) = prob%f(1:n) + self%obj_q
prob%const = prob%const + self%obj_c
! transaction costs: w - u + v = w_prev, u, v >= 0, cost k*sum(u + v)
do k = 1, self%n_tc
   off = n + nextra + 2*n*(k - 1)
   prob%lb(off + 1:off + 2*n) = 0.0_dp
   prob%f(off + 1:off + 2*n) = self%tc_k(k)
   do i = 1, n
      row = 0.0_dp
      row(i) = 1.0_dp
      row(off + i) = -1.0_dp
      row(off + n + i) = 1.0_dp
      call prob%add_row(row, self%tc_prev(i, k), self%tc_prev(i, k))
   end do
end do
end subroutine build_problem

!> if market neutral, make sure that shorting is allowed (else bounds become (-1, 1))
subroutine check_market_neutral_bounds(self, market_neutral)
class(base_convex_optimizer), intent(inout) :: self
logical, intent(in) :: market_neutral
if (market_neutral) then
   if (.not. any(self%lower_bounds < 0.0_dp)) then
      call pfo_warn('Market neutrality requires shorting - bounds have been amended')
      call self%map_bounds(-1.0_dp, 1.0_dp)
   end if
end if
self%market_neutral = market_neutral
end subroutine check_market_neutral_bounds

!> add sum(w) = 1, or sum(w) = 0 if market neutral
subroutine make_weight_sum_row(self, prob, market_neutral)
class(base_convex_optimizer), intent(in) :: self
type(qp_problem), intent(inout) :: prob
logical, intent(in) :: market_neutral
real(kind=dp) :: row(prob%nx)
row = 0.0_dp
row(1:self%n_assets) = 1.0_dp
if (market_neutral) then
   call prob%add_row(row, 0.0_dp, 0.0_dp)
else
   call prob%add_row(row, 1.0_dp, 1.0_dp)
end if
end subroutine make_weight_sum_row

!> solve a problem built by build_problem and store the weights x(1:n)
subroutine solve_problem(self, prob, stat, errmsg)
class(base_convex_optimizer), intent(inout) :: self
type(qp_problem), intent(inout) :: prob
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
logical :: ok
call prob%solve(ok)
if (.not. ok) then
   call raise_error(pfo_optimization_error, 'Solver status: '//qp_status_message(prob%status)// &
      '. Please check your objectives/constraints or use a different solver.', stat, errmsg)
   return
end if
if (present(stat)) stat = 0
call self%set_solution(prob%x(1:self%n_assets))
end subroutine solve_problem

!> store solver output as the weights, clipped to the bounds (which they satisfy
!> up to the solver tolerance), without signed zeros
subroutine set_solution(self, w)
class(base_convex_optimizer), intent(inout) :: self
real(kind=dp), intent(in) :: w(:)
self%weights = min(max(w, self%lower_bounds), self%upper_bounds) + 0.0_dp
end subroutine set_solution

!-----------------------------------------------------------------------------
! custom objectives, solved with SLSQP
!-----------------------------------------------------------------------------

!> central-difference gradient
function objective_fd_gradient(self, w) result(g)
class(custom_objective), intent(inout) :: self
real(kind=dp), intent(in) :: w(:)
real(kind=dp) :: g(size(w))
real(kind=dp) :: x(size(w)), h, fp, fm
integer :: i
x = w
do i = 1, size(w)
   h = 1.0e-6_dp*max(1.0_dp, abs(w(i)))
   x(i) = w(i) + h
   fp = self%value(x)
   x(i) = w(i) - h
   fm = self%value(x)
   x(i) = w(i)
   g(i) = (fp - fm)/(2.0_dp*h)
end do
end function objective_fd_gradient

!> central-difference Jacobian a(m, n)
function constraints_fd_jacobian(self, w) result(a)
class(custom_constraints), intent(inout) :: self
real(kind=dp), intent(in) :: w(:)
real(kind=dp) :: a(self%m, size(w))
real(kind=dp) :: x(size(w)), h
integer :: i
x = w
do i = 1, size(w)
   h = 1.0e-6_dp*max(1.0_dp, abs(w(i)))
   x(i) = w(i) + h
   a(:, i) = self%value(x)
   x(i) = w(i) - h
   a(:, i) = (a(:, i) - self%value(x))/(2.0_dp*h)
   x(i) = w(i)
end do
end function constraints_fd_jacobian

!> minimise a custom convex objective plus the additional objectives, subject to
!> the bounds, the linear constraints and sum(w) = 1 (if weights_sum_to_one,
!> the default)
subroutine convex_objective(self, objective, weights_sum_to_one, initial_guess, stat, errmsg)
class(base_convex_optimizer), intent(inout), target :: self
class(custom_objective), intent(inout), target :: objective
logical, intent(in), optional :: weights_sum_to_one
real(kind=dp), intent(in), optional :: initial_guess(:)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
call run_slsqp(self, objective, .true., weights_sum_to_one, initial_guess, stat=stat, &
   errmsg=errmsg)
end subroutine convex_objective

!> minimise a custom (possibly nonconvex) objective with SLSQP, subject only to
!> the bounds, sum(w) = 1 (if weights_sum_to_one, the default) and optional
!> nonlinear constraints, as with scipy.optimize.minimize in PyPortfolioOpt.
!> The additional objectives and linear constraints are not used.
subroutine nonconvex_objective(self, objective, constraints, weights_sum_to_one, &
   initial_guess, stat, errmsg)
class(base_convex_optimizer), intent(inout), target :: self
class(custom_objective), intent(inout), target :: objective
class(custom_constraints), intent(inout), target, optional :: constraints
logical, intent(in), optional :: weights_sum_to_one
real(kind=dp), intent(in), optional :: initial_guess(:)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
call run_slsqp(self, objective, .false., weights_sum_to_one, initial_guess, constraints, &
   stat, errmsg)
end subroutine nonconvex_objective

subroutine run_slsqp(self, objective, with_linear, weights_sum_to_one, initial_guess, &
   constraints, stat, errmsg)
class(base_convex_optimizer), intent(inout), target :: self
class(custom_objective), intent(inout), target :: objective
logical, intent(in) :: with_linear
logical, intent(in), optional :: weights_sum_to_one
real(kind=dp), intent(in), optional :: initial_guess(:)
class(custom_constraints), intent(inout), target, optional :: constraints
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(pfo_slsqp) :: solver, setup
real(kind=dp), allocatable :: x(:), xl(:), xu(:)
integer :: n, m, meq, j, istat, ne, ni
logical :: ok
character(len=:), allocatable :: msg
n = self%n_assets
setup%opt => self
setup%obj => objective
if (present(constraints)) setup%cons => constraints
setup%with_linear = with_linear
setup%sum_to_one = .true.
if (present(weights_sum_to_one)) setup%sum_to_one = weights_sum_to_one
! linear constraints, split into equalities and one-sided inequalities
allocate (setup%eq_a(0, n), setup%eq_b(0), setup%in_a(0, n), setup%in_b(0))
if (with_linear) then
   do j = 1, self%n_constraints
      if (self%con_lo(j) == self%con_hi(j)) then
         call append_row(setup%eq_a, self%con_a(j, :))
         setup%eq_b = [setup%eq_b, self%con_lo(j)]
      else
         if (is_finite(self%con_lo(j))) then ! a'w - lo >= 0
            call append_row(setup%in_a, self%con_a(j, :))
            setup%in_b = [setup%in_b, self%con_lo(j)]
         end if
         if (is_finite(self%con_hi(j))) then ! hi - a'w >= 0, i.e. (-a)'w - (-hi) >= 0
            call append_row(setup%in_a, -self%con_a(j, :))
            setup%in_b = [setup%in_b, -self%con_hi(j)]
         end if
      end if
   end do
end if
ne = size(setup%eq_b)
ni = size(setup%in_b)
setup%n_eq_lin = ne
setup%n_ineq_lin = ni
meq = ne + merge(1, 0, setup%sum_to_one)
m = meq + ni
if (associated(setup%cons)) then
   meq = meq + setup%cons%meq
   m = m + setup%cons%m
end if
allocate (x(n), xl(n), xu(n))
if (present(initial_guess)) then
   x = initial_guess
else
   x = 1.0_dp/n
end if
xl = self%lower_bounds
xu = self%upper_bounds
where (.not. is_finite(xl)) xl = -huge(1.0_dp)
where (.not. is_finite(xu)) xu = huge(1.0_dp)
call solver%initialize(n=n, m=m, meq=meq, max_iter=1000, acc=1.0e-12_dp, f=slsqp_func, &
   g=slsqp_grad, xl=xl, xu=xu, status_ok=ok, iprint=0, toldf=1.0e-14_dp)
if (.not. ok) then
   call raise_error(pfo_optimization_error, 'SLSQP initialisation failed', stat, errmsg)
   return
end if
! initialize resets the components of the extended type, so set them now
solver%opt => setup%opt
solver%obj => setup%obj
solver%cons => setup%cons
solver%with_linear = setup%with_linear
solver%sum_to_one = setup%sum_to_one
solver%n_eq_lin = ne
solver%n_ineq_lin = ni
call move_alloc(setup%eq_a, solver%eq_a)
call move_alloc(setup%eq_b, solver%eq_b)
call move_alloc(setup%in_a, solver%in_a)
call move_alloc(setup%in_b, solver%in_b)
call solver%optimize(x, istat, status_message=msg)
if (istat /= 0) then
   if (self%verbose .or. .not. present(stat)) call pfo_warn('SLSQP: '//msg)
   if (istat /= 9) then ! 9: iteration limit; the result is still returned, as with scipy
      call raise_error(pfo_optimization_error, 'SLSQP: '//msg, stat, errmsg)
      self%weights = x
      return
   end if
end if
if (present(stat)) stat = 0
self%weights = x
end subroutine run_slsqp

subroutine append_row(mat, row)
real(kind=dp), allocatable, intent(inout) :: mat(:, :)
real(kind=dp), intent(in) :: row(:)
real(kind=dp), allocatable :: tmp(:, :)
integer :: m
m = size(mat, 1)
allocate (tmp(m + 1, size(row)))
tmp(1:m, :) = mat
tmp(m + 1, :) = row
call move_alloc(tmp, mat)
end subroutine append_row

subroutine slsqp_func(me, x, f, c)
use slsqp_module, only: slsqp_solver
class(slsqp_solver), intent(inout) :: me
real(kind=dp), dimension(:), intent(in) :: x
real(kind=dp), intent(out) :: f
real(kind=dp), dimension(:), intent(out) :: c
real(kind=dp), allocatable :: cc(:)
integer :: k, ne, ni, nce
select type (me)
class is (pfo_slsqp)
   f = me%obj%value(x)
   if (me%with_linear) f = f + me%opt%additional_objective_value(x)
   k = 0
   if (me%sum_to_one) then
      k = 1
      c(1) = sum(x) - 1.0_dp
   end if
   ne = me%n_eq_lin
   ni = me%n_ineq_lin
   if (ne > 0) c(k + 1:k + ne) = matmul(me%eq_a, x) - me%eq_b
   k = k + ne
   nce = 0
   if (associated(me%cons)) then
      cc = me%cons%value(x)
      nce = me%cons%meq
      c(k + 1:k + nce) = cc(1:nce)
      k = k + nce
   end if
   if (ni > 0) c(k + 1:k + ni) = matmul(me%in_a, x) - me%in_b
   k = k + ni
   if (associated(me%cons)) c(k + 1:k + me%cons%m - nce) = cc(nce + 1:)
end select
end subroutine slsqp_func

subroutine slsqp_grad(me, x, g, a)
use slsqp_module, only: slsqp_solver
class(slsqp_solver), intent(inout) :: me
real(kind=dp), dimension(:), intent(in) :: x
real(kind=dp), dimension(:), intent(out) :: g
real(kind=dp), dimension(:, :), intent(out) :: a
real(kind=dp), allocatable :: ja(:, :)
integer :: k, ne, ni, nce, j
select type (me)
class is (pfo_slsqp)
   g = me%obj%gradient(x)
   if (me%with_linear) then
      g = g + 2.0_dp*matmul(me%opt%obj_p, x) + me%opt%obj_q
      do j = 1, me%opt%n_tc
         g = g + me%opt%tc_k(j)*sign(1.0_dp, x - me%opt%tc_prev(:, j))
      end do
   end if
   a = 0.0_dp
   k = 0
   if (me%sum_to_one) then
      k = 1
      a(1, :) = 1.0_dp
   end if
   ne = me%n_eq_lin
   ni = me%n_ineq_lin
   if (ne > 0) a(k + 1:k + ne, :) = me%eq_a
   k = k + ne
   nce = 0
   if (associated(me%cons)) then
      ja = me%cons%jacobian(x)
      nce = me%cons%meq
      a(k + 1:k + nce, :) = ja(1:nce, :)
      k = k + nce
   end if
   if (ni > 0) a(k + 1:k + ni, :) = me%in_a
   k = k + ni
   if (associated(me%cons)) a(k + 1:k + me%cons%m - nce, :) = ja(nce + 1:, :)
end select
end subroutine slsqp_grad

end module pfo_base
