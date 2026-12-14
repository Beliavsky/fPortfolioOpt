!> The Critical Line Algorithm of Markowitz, as implemented by Bailey and Lopez de
!> Prado (2013): a translation of pypfopt.cla.CLA. It computes the turning points
!> of the efficient frontier for long-only (bounded) portfolios whose weights sum
!> to one, without a QP solver.
!>
!> One correction: when a free weight reaches its bound, the bounded weights used
!> for the next turning point include it at its bound (the Python code takes them
!> from the previous turning point, which gives a turning point whose weights do
!> not sum to one; it is purged, and the algorithm may then repeat a turning point).
module pfo_cla
use pfo_kinds, only: dp, nan, is_nan, raise_error, pfo_value_error, pfo_not_implemented
use pfo_linalg, only: inverse
use pfo_base, only: base_optimizer, portfolio_performance
implicit none
private
public :: cla, turning_point

!> a turning point: weights, lambda, gamma and free assets
type :: turning_point
   real(kind=dp), allocatable :: w(:)
   real(kind=dp) :: l = 0.0_dp
   logical :: l_none = .true.  !< lambda is None (the first turning point)
   real(kind=dp) :: g = 0.0_dp
   integer, allocatable :: f(:)
end type turning_point

type, extends(base_optimizer) :: cla
   real(kind=dp), allocatable :: mean(:), cov_matrix(:, :), lb(:), ub(:)
   type(turning_point), allocatable :: tp(:)   !< turning points
   integer :: ntp = 0
   ! efficient frontier from efficient_frontier()
   real(kind=dp), allocatable :: frontier_mu(:), frontier_sigma(:), frontier_weights(:, :)
contains
   procedure :: max_sharpe => cla_max_sharpe
   procedure :: min_volatility => cla_min_volatility
   procedure :: efficient_frontier => cla_efficient_frontier
   procedure :: portfolio_performance => cla_portfolio_performance
   procedure :: set_weights => cla_set_weights
   procedure :: solve => cla_solve
end type cla

interface cla
   module procedure new_cla
end interface cla

contains

!> create a CLA optimizer; bounds (lower, upper), default (0, 1), or per asset
function new_cla(expected_returns, cov_matrix, tickers, lower, upper, lower_bounds, &
   upper_bounds) result(c)
real(kind=dp), intent(in) :: expected_returns(:), cov_matrix(:, :)
character(len=*), intent(in), optional :: tickers(:)
real(kind=dp), intent(in), optional :: lower, upper, lower_bounds(:), upper_bounds(:)
type(cla) :: c
integer :: n
n = size(expected_returns)
c%mean = expected_returns
c%cov_matrix = cov_matrix
allocate (c%lb(n), c%ub(n))
c%lb = 0.0_dp
c%ub = 1.0_dp
if (present(lower)) c%lb = lower
if (present(upper)) c%ub = upper
if (present(lower_bounds)) c%lb = lower_bounds
if (present(upper_bounds)) c%ub = upper_bounds
c%ntp = 0
allocate (c%tp(0))
call c%init_base(n, tickers)
end function new_cla

subroutine cla_set_weights(self, weights)
class(cla), intent(inout) :: self
real(kind=dp), intent(in) :: weights(:)
call raise_error(pfo_not_implemented, 'set_weights does nothing for CLA')
end subroutine cla_set_weights

subroutine push(self, w, l, l_none, g, f)
class(cla), intent(inout) :: self
real(kind=dp), intent(in) :: w(:), l, g
logical, intent(in) :: l_none
integer, intent(in) :: f(:)
type(turning_point) :: t
t%w = w
t%l = l
t%l_none = l_none
t%g = g
t%f = f
self%tp = [self%tp, t]
self%ntp = size(self%tp)
end subroutine push

subroutine remove_tp(self, i)
class(cla), intent(inout) :: self
integer, intent(in) :: i
self%tp = [self%tp(1:i - 1), self%tp(i + 1:)]
self%ntp = size(self%tp)
end subroutine remove_tp

!> the first free weight: assets sorted by expected return (ties by index),
!> raised to their upper bounds from the highest until the weights sum to one
subroutine init_algo(self, f, w)
class(cla), intent(in) :: self
integer, allocatable, intent(out) :: f(:)
real(kind=dp), allocatable, intent(out) :: w(:)
integer, allocatable :: idx(:)
integer :: n, i, j, k
n = size(self%mean)
idx = [(i, i=1, n)]
do i = 2, n ! stable insertion sort by mean
   k = idx(i)
   j = i - 1
   do while (j >= 1)
      if (self%mean(idx(j)) <= self%mean(k)) exit
      idx(j + 1) = idx(j)
      j = j - 1
   end do
   idx(j + 1) = k
end do
w = self%lb
i = n + 1
do while (sum(w) < 1.0_dp)
   i = i - 1
   w(idx(i)) = self%ub(idx(i))
end do
w(idx(i)) = w(idx(i)) + 1.0_dp - sum(w)
f = [idx(i)]
end subroutine init_algo

!> bounded assets: the complement of f, in increasing order
function get_b(n, f) result(b)
integer, intent(in) :: n, f(:)
integer, allocatable :: b(:)
integer :: i
allocate (b(0))
do i = 1, n
   if (.not. any(f == i)) b = [b, i]
end do
end function get_b

subroutine get_matrices(self, f, w, covar_f, covar_fb, mean_f, w_b)
class(cla), intent(in) :: self
integer, intent(in) :: f(:)
real(kind=dp), intent(in) :: w(:)
real(kind=dp), allocatable, intent(out) :: covar_f(:, :), covar_fb(:, :), mean_f(:), w_b(:)
integer, allocatable :: b(:)
b = get_b(size(self%mean), f)
covar_f = self%cov_matrix(f, f)
mean_f = self%mean(f)
covar_fb = self%cov_matrix(f, b)
w_b = w(b)
end subroutine get_matrices

!> lambda at which free asset i (position in f) hits bound bi. With bi_choice,
!> the bound is the upper one if c > 0, the lower one if c < 0.
subroutine compute_lambda(covar_f_inv, covar_fb, mean_f, w_b, i, bi, bi_lo, bi_hi, &
   bi_choice, lam, lam_none, bi_out)
real(kind=dp), intent(in) :: covar_f_inv(:, :), covar_fb(:, :), mean_f(:), w_b(:)
integer, intent(in) :: i
real(kind=dp), intent(in) :: bi, bi_lo, bi_hi
logical, intent(in) :: bi_choice
real(kind=dp), intent(out) :: lam, bi_out
logical, intent(out) :: lam_none
real(kind=dp) :: c1, c3, c, l1, l2
real(kind=dp), allocatable :: c2(:), c4(:), l3(:)
c1 = sum(covar_f_inv)
c2 = matmul(covar_f_inv, mean_f)
c3 = sum(matmul(covar_f_inv, mean_f))
c4 = sum(covar_f_inv, dim=2)
c = -c1*c2(i) + c3*c4(i)
lam = 0.0_dp
bi_out = bi
if (c == 0.0_dp) then
   lam_none = .true.
   return
end if
lam_none = .false.
if (bi_choice) then
   if (c > 0.0_dp) bi_out = bi_hi
   if (c < 0.0_dp) bi_out = bi_lo
end if
if (size(w_b) == 0) then
   lam = (c4(i) - c1*bi_out)/c
else
   l1 = sum(w_b)
   l3 = matmul(matmul(covar_f_inv, covar_fb), w_b)
   l2 = sum(l3)
   lam = ((1.0_dp - l1 + l2)*c4(i) - c1*(bi_out + l3(i)))/c
end if
end subroutine compute_lambda

!> free weights and gamma for the current lambda
subroutine compute_w(covar_f_inv, covar_fb, mean_f, w_b, lam, wf, g)
real(kind=dp), intent(in) :: covar_f_inv(:, :), covar_fb(:, :), mean_f(:), w_b(:), lam
real(kind=dp), allocatable, intent(out) :: wf(:)
real(kind=dp), intent(out) :: g
real(kind=dp) :: g1, g2, g3, g4
real(kind=dp), allocatable :: w1(:), w2(:), w3(:)
g1 = sum(matmul(covar_f_inv, mean_f))
g2 = sum(covar_f_inv)
allocate (w1(size(mean_f)))
if (size(w_b) == 0) then
   g = -lam*g1/g2 + 1.0_dp/g2
   w1 = 0.0_dp
else
   g3 = sum(w_b)
   w1 = matmul(matmul(covar_f_inv, covar_fb), w_b)
   g4 = sum(w1)
   g = -lam*g1/g2 + (1.0_dp - g3 + g4)/g2
end if
w2 = sum(covar_f_inv, dim=2)
w3 = matmul(covar_f_inv, mean_f)
wf = -w1 + g*w2 + lam*w3
end subroutine compute_w

!> compute the turning points
subroutine cla_solve(self)
class(cla), intent(inout) :: self
integer, allocatable :: f(:), b(:), fi(:)
real(kind=dp), allocatable :: w(:), covar_f(:, :), covar_fb(:, :), mean_f(:), w_b(:), &
   covar_f_inv(:, :), wf(:)
real(kind=dp) :: l_in, l_out, lam, bi, bi_in, g, cur_l
logical :: l_in_none, l_out_none, lam_none
integer :: n, j, i, i_in, i_out, k
n = size(self%mean)
if (allocated(self%tp)) deallocate (self%tp)
allocate (self%tp(0))
self%ntp = 0
call init_algo(self, f, w)
call push(self, w, 0.0_dp, .true., 0.0_dp, f)
do
   ! 1) case a): bound one free weight
   l_in_none = .true.
   l_in = 0.0_dp
   i_in = 0
   bi_in = 0.0_dp
   if (size(f) > 1) then
      call get_matrices(self, f, w, covar_f, covar_fb, mean_f, w_b)
      covar_f_inv = inverse(covar_f)
      do j = 1, size(f)
         i = f(j)
         call compute_lambda(covar_f_inv, covar_fb, mean_f, w_b, j, 0.0_dp, self%lb(i), &
            self%ub(i), .true., lam, lam_none, bi)
         if (.not. lam_none) then
            if (l_in_none .or. lam > l_in) then
               l_in = lam
               l_in_none = .false.
               i_in = i
               bi_in = bi
            end if
         end if
      end do
   end if
   ! 2) case b): free one bounded weight
   l_out_none = .true.
   l_out = 0.0_dp
   i_out = 0
   if (size(f) < n) then
      b = get_b(n, f)
      do k = 1, size(b)
         i = b(k)
         fi = [f, i]
         call get_matrices(self, fi, w, covar_f, covar_fb, mean_f, w_b)
         covar_f_inv = inverse(covar_f)
         call compute_lambda(covar_f_inv, covar_fb, mean_f, w_b, size(mean_f), &
            self%tp(self%ntp)%w(i), 0.0_dp, 0.0_dp, .false., lam, lam_none, bi)
         if (lam_none) cycle
         if (self%tp(self%ntp)%l_none .or. lam < self%tp(self%ntp)%l) then
            if (l_out_none .or. lam > l_out) then
               l_out = lam
               l_out_none = .false.
               i_out = i
            end if
         end if
      end do
   end if
   if ((l_in_none .or. l_in < 0.0_dp) .and. (l_out_none .or. l_out < 0.0_dp)) then
      ! 3) minimum variance solution
      cur_l = 0.0_dp
      call get_matrices(self, f, w, covar_f, covar_fb, mean_f, w_b)
      covar_f_inv = inverse(covar_f)
      mean_f = 0.0_dp
   else
      ! 4) decide lambda
      if (.not. l_in_none .and. (l_out_none .or. l_in > l_out)) then
         cur_l = l_in
         f = pack(f, f /= i_in)
         w(i_in) = bi_in
      else
         cur_l = l_out
         f = [f, i_out]
      end if
      call get_matrices(self, f, w, covar_f, covar_fb, mean_f, w_b)
      covar_f_inv = inverse(covar_f)
   end if
   ! 5) solution vector
   call compute_w(covar_f_inv, covar_fb, mean_f, w_b, cur_l, wf, g)
   w(f) = wf
   call push(self, w, cur_l, .false., g, f)
   if (cur_l == 0.0_dp) exit
end do
call purge_num_err(self, 10.0e-10_dp)
call purge_excess(self)
end subroutine cla_solve

!> remove turning points that violate the constraints
subroutine purge_num_err(self, tol)
class(cla), intent(inout) :: self
real(kind=dp), intent(in) :: tol
integer :: i
logical :: flag
i = 1
do
   if (i > self%ntp) exit
   flag = abs(sum(self%tp(i)%w) - 1.0_dp) > tol
   if (.not. flag) flag = any(self%tp(i)%w - self%lb < -tol .or. self%tp(i)%w - self%ub > tol)
   if (flag) then
      call remove_tp(self, i)
   else
      i = i + 1
   end if
end do
end subroutine purge_num_err

!> remove turning points that violate the convex hull
subroutine purge_excess(self)
class(cla), intent(inout) :: self
integer :: i, j
logical :: repeat
real(kind=dp) :: mu, mu_
i = 0 ! 0-based as in the Python code
repeat = .false.
do
   if (.not. repeat) i = i + 1
   if (i == self%ntp - 1) exit
   mu = dot_product(self%tp(i + 1)%w, self%mean)
   j = i + 1
   repeat = .false.
   do
      if (j == self%ntp) exit
      mu_ = dot_product(self%tp(j + 1)%w, self%mean)
      if (mu < mu_) then
         call remove_tp(self, i + 1)
         repeat = .true.
         exit
      else
         j = j + 1
      end if
   end do
end do
end subroutine purge_excess

real(kind=dp) function eval_sr(self, a, w0, w1)
class(cla), intent(in) :: self
real(kind=dp), intent(in) :: a, w0(:), w1(:)
real(kind=dp) :: w(size(w0))
w = a*w0 + (1.0_dp - a)*w1
eval_sr = dot_product(w, self%mean)/sqrt(dot_product(w, matmul(self%cov_matrix, w)))
end function eval_sr

!> golden section search for the maximum of the Sharpe ratio on [a, b]
subroutine golden_section(self, a0, b0, w0, w1, x, fx)
class(cla), intent(in) :: self
real(kind=dp), intent(in) :: a0, b0, w0(:), w1(:)
real(kind=dp), intent(out) :: x, fx
real(kind=dp), parameter :: tol = 1.0e-9_dp, r = 0.618033989_dp, c = 1.0_dp - r
real(kind=dp) :: a, b, x1, x2, f1, f2
integer :: num_iter, it
a = a0
b = b0
num_iter = ceiling(-2.078087_dp*log(tol/abs(b - a)))
x1 = r*a + c*b
x2 = c*a + r*b
f1 = -eval_sr(self, x1, w0, w1)
f2 = -eval_sr(self, x2, w0, w1)
do it = 1, num_iter
   if (f1 > f2) then
      a = x1
      x1 = x2
      f1 = f2
      x2 = c*a + r*b
      f2 = -eval_sr(self, x2, w0, w1)
   else
      b = x2
      x2 = x1
      f2 = f1
      x1 = r*a + c*b
      f1 = -eval_sr(self, x1, w0, w1)
   end if
end do
if (f1 < f2) then
   x = x1
   fx = -f1
else
   x = x2
   fx = -f2
end if
end subroutine golden_section

!> the maximum Sharpe ratio portfolio (risk-free rate 0), searched between
!> neighbouring turning points
subroutine cla_max_sharpe(self)
class(cla), intent(inout) :: self
real(kind=dp) :: a, sr, best
integer :: i
if (self%ntp == 0) call self%solve()
best = -huge(1.0_dp)
do i = 1, self%ntp - 1
   call golden_section(self, 0.0_dp, 1.0_dp, self%tp(i)%w, self%tp(i + 1)%w, a, sr)
   if (sr > best) then
      best = sr
      self%weights = a*self%tp(i)%w + (1.0_dp - a)*self%tp(i + 1)%w
   end if
end do
end subroutine cla_max_sharpe

!> the minimum variance turning point
subroutine cla_min_volatility(self)
class(cla), intent(inout) :: self
real(kind=dp) :: v, best
integer :: i
if (self%ntp == 0) call self%solve()
best = huge(1.0_dp)
do i = 1, self%ntp
   v = dot_product(self%tp(i)%w, matmul(self%cov_matrix, self%tp(i)%w))
   if (v < best) then
      best = v
      self%weights = self%tp(i)%w
   end if
end do
end subroutine cla_min_volatility

!> points on the efficient frontier, interpolated between turning points:
!> returns, volatilities and weights(n, npoints) are stored in frontier_mu,
!> frontier_sigma and frontier_weights
subroutine cla_efficient_frontier(self, points)
class(cla), intent(inout) :: self
integer, intent(in), optional :: points
real(kind=dp), allocatable :: a(:), w(:), mu(:), sigma(:), wts(:, :)
integer :: npts, k, i, j, cnt
npts = 100
if (present(points)) npts = points
if (self%ntp == 0) call self%solve()
k = npts/self%ntp
allocate (mu(0), sigma(0), wts(self%n_assets, 0))
do i = 1, self%ntp - 1
   if (i == self%ntp - 1) then
      a = linspace(k, .true.)
   else
      a = linspace(k, .false.)
   end if
   do j = 1, size(a)
      w = self%tp(i + 1)%w*a(j) + (1.0_dp - a(j))*self%tp(i)%w
      mu = [mu, dot_product(w, self%mean)]
      sigma = [sigma, sqrt(dot_product(w, matmul(self%cov_matrix, w)))]
      cnt = size(wts, 2)
      wts = reshape([reshape(wts, [size(wts)]), w], [self%n_assets, cnt + 1])
   end do
end do
self%frontier_mu = mu
self%frontier_sigma = sigma
self%frontier_weights = wts
contains
function linspace(k, endpoint) result(x)
integer, intent(in) :: k
logical, intent(in) :: endpoint
real(kind=dp), allocatable :: x(:)
integer :: m
if (k <= 0) then
   allocate (x(0))
   return
end if
if (k == 1) then
   x = [0.0_dp]
else
   x = [(real(m, dp)/(k - 1), m=0, k - 1)]
end if
if (.not. endpoint) x = x(1:k - 1)
end function linspace
end subroutine cla_efficient_frontier

function cla_portfolio_performance(self, verbose, risk_free_rate) result(perf)
class(cla), intent(in) :: self
logical, intent(in), optional :: verbose
real(kind=dp), intent(in), optional :: risk_free_rate
real(kind=dp) :: perf(3)
perf = portfolio_performance(self%weights, self%mean, self%cov_matrix, verbose, risk_free_rate)
end function cla_portfolio_performance

end module pfo_cla
