!> Estimates of the covariance matrix of returns: a translation of
!> pypfopt.risk_models (sample covariance, semicovariance, exponentially weighted
!> covariance, minimum covariance determinant, and the shrinkage estimators of
!> CovarianceShrinkage, including the Ledoit-Wolf and OAS formulas of scikit-learn).
module pfo_risk_models
use pfo_kinds, only: dp, nan, is_nan, pfo_warn, raise_error, pfo_not_implemented, &
   pfo_value_error
use pfo_linalg, only: is_positive_semidefinite, eigh, eye, outer, diag_matrix, trace, cholesky, &
   inverse
use pfo_stats, only: pairwise_cov, ewm_mean_last, nanmean, drop_all_nan_rows, nan_to_num, &
   drop_any_nan_rows, argsort
use pfo_expected_returns, only: returns_from_prices
implicit none
private
public :: fix_nonpositive_semidefinite, risk_matrix, sample_cov, semicovariance, exp_cov, &
   min_cov_determinant, cov_to_corr, corr_to_cov, covariance_shrinkage

!> shrinkage estimators of the covariance matrix (CovarianceShrinkage)
type :: covariance_shrinkage
   real(kind=dp), allocatable :: x(:, :)  !< returns (rows that are all NaN removed)
   real(kind=dp), allocatable :: s(:, :)  !< sample covariance matrix (not annualised)
   real(kind=dp) :: delta = -1.0_dp       !< shrinkage constant of the last estimate
   integer :: frequency = 252
contains
   procedure :: init => shrinkage_init
   procedure :: shrunk_covariance
   procedure :: ledoit_wolf
   procedure :: oracle_approximating
   procedure, private :: format_and_annualize
end type covariance_shrinkage

contains

!> make a covariance matrix positive semidefinite if it is not: "spectral" (default)
!> zeroes negative eigenvalues, "diag" adds a multiple of the identity
function fix_nonpositive_semidefinite(matrix, fix_method, stat) result(fixed)
real(kind=dp), intent(in) :: matrix(:, :)
character(len=*), intent(in), optional :: fix_method
integer, intent(out), optional :: stat
real(kind=dp) :: fixed(size(matrix, 1), size(matrix, 2))
real(kind=dp), allocatable :: q(:), v(:, :)
character(len=:), allocatable :: method
integer :: n
if (present(stat)) stat = 0
fixed = matrix
if (is_positive_semidefinite(matrix)) return
call pfo_warn('The covariance matrix is non positive semidefinite. Amending eigenvalues.')
method = 'spectral'
if (present(fix_method)) method = fix_method
n = size(matrix, 1)
allocate (q(n), v(n, n))
call eigh(matrix, q, v)
select case (method)
case ('spectral')
   q = max(q, 0.0_dp)
   fixed = matmul(v, matmul(diag_matrix(q), transpose(v)))
case ('diag')
   fixed = matrix - 1.1_dp*minval(q)*eye(n)
case default
   call raise_error(pfo_not_implemented, 'Method '//method//' not implemented', stat)
   return
end select
if (.not. is_positive_semidefinite(fixed)) &
   call pfo_warn('Could not fix matrix. Please try a different risk model.')
end function fix_nonpositive_semidefinite

subroutine get_returns(prices, returns_data, log_returns, returns)
real(kind=dp), intent(in) :: prices(:, :)
logical, intent(in), optional :: returns_data, log_returns
real(kind=dp), allocatable, intent(out) :: returns(:, :)
logical :: rd
rd = .false.
if (present(returns_data)) rd = returns_data
if (rd) then
   returns = prices
else
   returns = returns_from_prices(prices, log_returns)
end if
end subroutine get_returns

!> annualised sample covariance of returns (pairwise-complete observations)
function sample_cov(prices, returns_data, frequency, log_returns, fix_method) result(cov)
real(kind=dp), intent(in) :: prices(:, :)
logical, intent(in), optional :: returns_data, log_returns
integer, intent(in), optional :: frequency
character(len=*), intent(in), optional :: fix_method
real(kind=dp) :: cov(size(prices, 2), size(prices, 2))
real(kind=dp), allocatable :: returns(:, :)
integer :: freq
freq = 252
if (present(frequency)) freq = frequency
call get_returns(prices, returns_data, log_returns, returns)
cov = fix_nonpositive_semidefinite(pairwise_cov(returns)*freq, fix_method)
end function sample_cov

!> annualised semicovariance: E[min(r_i - B, 0) min(r_j - B, 0)]; NaN returns count
!> as no drop (numpy.fmin), as in PyPortfolioOpt
function semicovariance(prices, returns_data, benchmark, frequency, log_returns, fix_method) &
   result(cov)
real(kind=dp), intent(in) :: prices(:, :)
logical, intent(in), optional :: returns_data, log_returns
real(kind=dp), intent(in), optional :: benchmark
integer, intent(in), optional :: frequency
character(len=*), intent(in), optional :: fix_method
real(kind=dp) :: cov(size(prices, 2), size(prices, 2))
real(kind=dp), allocatable :: returns(:, :), drops(:, :)
real(kind=dp) :: b
integer :: freq
freq = 252
if (present(frequency)) freq = frequency
b = 0.000079_dp
if (present(benchmark)) b = benchmark
call get_returns(prices, returns_data, log_returns, returns)
drops = nan_to_num(min(returns - b, 0.0_dp))
where (is_nan(returns)) drops = 0.0_dp
cov = fix_nonpositive_semidefinite(matmul(transpose(drops), drops)/size(drops, 1)*freq, &
   fix_method)
end function semicovariance

!> annualised exponentially weighted covariance (more weight on recent data)
function exp_cov(prices, returns_data, span, frequency, log_returns, fix_method) result(cov)
real(kind=dp), intent(in) :: prices(:, :)
logical, intent(in), optional :: returns_data, log_returns
integer, intent(in), optional :: span, frequency
character(len=*), intent(in), optional :: fix_method
real(kind=dp) :: cov(size(prices, 2), size(prices, 2))
real(kind=dp), allocatable :: returns(:, :), m(:)
integer :: freq, span_, i, j
freq = 252
if (present(frequency)) freq = frequency
span_ = 180
if (present(span)) span_ = span
if (span_ < 10) call pfo_warn('it is recommended to use a higher span, e.g 30 days')
call get_returns(prices, returns_data, log_returns, returns)
m = nanmean(returns)
do i = 1, size(cov, 1)
   do j = i, size(cov, 1)
      cov(i, j) = ewm_mean_last((returns(:, i) - m(i))*(returns(:, j) - m(j)), real(span_, dp))
      cov(j, i) = cov(i, j)
   end do
end do
cov = fix_nonpositive_semidefinite(cov*freq, fix_method)
end function exp_cov

!> convert a covariance matrix to a correlation matrix
pure function cov_to_corr(cov) result(corr)
real(kind=dp), intent(in) :: cov(:, :)
real(kind=dp) :: corr(size(cov, 1), size(cov, 2))
real(kind=dp) :: dinv(size(cov, 1))
integer :: i
do i = 1, size(cov, 1)
   dinv(i) = 1.0_dp/sqrt(cov(i, i))
end do
corr = cov*outer(dinv, dinv)
end function cov_to_corr

!> convert a correlation matrix and standard deviations to a covariance matrix
pure function corr_to_cov(corr, stdevs) result(cov)
real(kind=dp), intent(in) :: corr(:, :), stdevs(:)
real(kind=dp) :: cov(size(corr, 1), size(corr, 2))
cov = corr*outer(stdevs, stdevs)
end function corr_to_cov

!> compute a covariance matrix with the risk model named by method: "sample_cov"
!> (default), "semicovariance", "exp_cov", "ledoit_wolf",
!> "ledoit_wolf_constant_variance", "ledoit_wolf_single_factor",
!> "ledoit_wolf_constant_correlation" or "oracle_approximating"
function risk_matrix(prices, method, returns_data, frequency, log_returns, stat) result(cov)
real(kind=dp), intent(in) :: prices(:, :)
character(len=*), intent(in), optional :: method
logical, intent(in), optional :: returns_data, log_returns
integer, intent(in), optional :: frequency
integer, intent(out), optional :: stat
real(kind=dp) :: cov(size(prices, 2), size(prices, 2))
type(covariance_shrinkage) :: cs
character(len=:), allocatable :: m
m = 'sample_cov'
if (present(method)) m = method
if (present(stat)) stat = 0
select case (m)
case ('sample_cov')
   cov = sample_cov(prices, returns_data, frequency, log_returns)
case ('semicovariance', 'semivariance')
   cov = semicovariance(prices, returns_data, frequency=frequency, log_returns=log_returns)
case ('exp_cov')
   cov = exp_cov(prices, returns_data, frequency=frequency, log_returns=log_returns)
case ('ledoit_wolf', 'ledoit_wolf_constant_variance')
   call cs%init(prices, returns_data, frequency, log_returns)
   cov = cs%ledoit_wolf()
case ('ledoit_wolf_single_factor')
   call cs%init(prices, returns_data, frequency, log_returns)
   cov = cs%ledoit_wolf('single_factor')
case ('ledoit_wolf_constant_correlation')
   call cs%init(prices, returns_data, frequency, log_returns)
   cov = cs%ledoit_wolf('constant_correlation')
case ('oracle_approximating')
   call cs%init(prices, returns_data, frequency, log_returns)
   cov = cs%oracle_approximating()
case default
   cov = nan()
   call raise_error(pfo_not_implemented, 'Risk model '//m//' not implemented', stat)
end select
end function risk_matrix

!-----------------------------------------------------------------------------
! CovarianceShrinkage
!-----------------------------------------------------------------------------

subroutine shrinkage_init(self, prices, returns_data, frequency, log_returns)
class(covariance_shrinkage), intent(inout) :: self
real(kind=dp), intent(in) :: prices(:, :)
logical, intent(in), optional :: returns_data, log_returns
integer, intent(in), optional :: frequency
real(kind=dp), allocatable :: returns(:, :)
self%frequency = 252
if (present(frequency)) self%frequency = frequency
call get_returns(prices, returns_data, log_returns, returns)
call drop_all_nan_rows(returns, self%x)
self%s = pairwise_cov(self%x)
self%delta = -1.0_dp
end subroutine shrinkage_init

function format_and_annualize(self, raw) result(cov)
class(covariance_shrinkage), intent(in) :: self
real(kind=dp), intent(in) :: raw(:, :)
real(kind=dp) :: cov(size(raw, 1), size(raw, 2))
cov = fix_nonpositive_semidefinite(raw*self%frequency, 'spectral')
end function format_and_annualize

!> shrink the sample covariance towards the identity scaled by the average variance,
!> with a given shrinkage constant (default 0.2)
function shrunk_covariance(self, delta) result(cov)
class(covariance_shrinkage), intent(inout) :: self
real(kind=dp), intent(in), optional :: delta
real(kind=dp) :: cov(size(self%s, 1), size(self%s, 2))
real(kind=dp) :: mu
integer :: n
self%delta = 0.2_dp
if (present(delta)) self%delta = delta
n = size(self%s, 1)
mu = trace(self%s)/n
cov = self%format_and_annualize(self%delta*mu*eye(n) + (1.0_dp - self%delta)*self%s)
end function shrunk_covariance

!> Ledoit-Wolf shrinkage estimate with target "constant_variance" (default),
!> "single_factor" or "constant_correlation"
function ledoit_wolf(self, shrinkage_target, stat) result(cov)
class(covariance_shrinkage), intent(inout) :: self
character(len=*), intent(in), optional :: shrinkage_target
integer, intent(out), optional :: stat
real(kind=dp) :: cov(size(self%s, 1), size(self%s, 2))
character(len=:), allocatable :: target
real(kind=dp), allocatable :: x(:, :), raw(:, :)
target = 'constant_variance'
if (present(shrinkage_target)) target = shrinkage_target
if (present(stat)) stat = 0
x = nan_to_num(self%x)
select case (target)
case ('constant_variance')
   call lw_constant_variance(x, raw, self%delta)
case ('single_factor')
   call lw_single_factor(x, raw, self%delta)
case ('constant_correlation')
   call lw_constant_correlation(x, self%s, raw, self%delta)
case default
   cov = nan()
   call raise_error(pfo_not_implemented, 'Shrinkage target '//target//' not recognised', stat)
   return
end select
cov = self%format_and_annualize(raw)
end function ledoit_wolf

!> Oracle Approximating Shrinkage estimate (scikit-learn's oas)
function oracle_approximating(self) result(cov)
class(covariance_shrinkage), intent(inout) :: self
real(kind=dp) :: cov(size(self%s, 1), size(self%s, 2))
real(kind=dp), allocatable :: x(:, :), emp(:, :)
real(kind=dp) :: alpha, mu, num, den
integer :: t, n
x = nan_to_num(self%x)
t = size(x, 1)
n = size(x, 2)
emp = empirical_covariance(x)
alpha = sum(emp**2)/real(n, dp)**2
mu = trace(emp)/n
num = alpha + mu**2
den = (t + 1)*(alpha - mu**2/n)
if (den == 0.0_dp) then
   self%delta = 1.0_dp
else
   self%delta = min(num/den, 1.0_dp)
end if
cov = self%format_and_annualize((1.0_dp - self%delta)*emp + self%delta*mu*eye(n))
end function oracle_approximating

!> biased (divide by T) covariance of centred data, sklearn.covariance.empirical_covariance
pure function empirical_covariance(x) result(c)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: c(size(x, 2), size(x, 2))
real(kind=dp) :: xm(size(x, 1), size(x, 2))
integer :: j
do j = 1, size(x, 2)
   xm(:, j) = x(:, j) - sum(x(:, j))/size(x, 1)
end do
c = matmul(transpose(xm), xm)/size(x, 1)
end function empirical_covariance

!> sklearn.covariance.ledoit_wolf: shrinkage towards mu*I
subroutine lw_constant_variance(x_in, shrunk, delta)
real(kind=dp), intent(in) :: x_in(:, :)
real(kind=dp), allocatable, intent(out) :: shrunk(:, :)
real(kind=dp), intent(out) :: delta
real(kind=dp), allocatable :: x(:, :), x2(:, :), emp_cov_trace(:), emp(:, :)
real(kind=dp) :: mu, beta_, delta_, beta, d
integer :: t, n, j
t = size(x_in, 1)
n = size(x_in, 2)
x = x_in
do j = 1, n
   x(:, j) = x(:, j) - sum(x(:, j))/t
end do
x2 = x**2
emp_cov_trace = sum(x2, dim=1)/t
mu = sum(emp_cov_trace)/n
beta_ = sum(matmul(transpose(x2), x2))
delta_ = sum(matmul(transpose(x), x)**2)/real(t, dp)**2
beta = 1.0_dp/(real(n, dp)*t)*(beta_/t - delta_)
d = delta_ - 2.0_dp*mu*sum(emp_cov_trace) + n*mu**2
d = d/n
beta = min(beta, d)
if (beta == 0.0_dp) then
   delta = 0.0_dp
else
   delta = beta/d
end if
emp = matmul(transpose(x), x)/t
mu = trace(emp)/n
shrunk = (1.0_dp - delta)*emp + delta*mu*eye(n)
end subroutine lw_constant_variance

!> Ledoit and Wolf (2001): shrinkage towards the single-factor (market) model
subroutine lw_single_factor(x, shrunk, delta)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable, intent(out) :: shrunk(:, :)
real(kind=dp), intent(out) :: delta
real(kind=dp), allocatable :: xm(:, :), xmkt(:), sample(:, :), betas(:), f(:, :), y(:, :), &
   z(:, :), v1(:, :), v3(:, :), big(:, :)
real(kind=dp) :: varmkt, c, p, rdiag, roff1, roff3, roff, r, k
integer :: t, n, j, i
t = size(x, 1)
n = size(x, 2)
xm = x
do j = 1, n
   xm(:, j) = x(:, j) - sum(x(:, j))/t
end do
xmkt = sum(xm, dim=2)/n
allocate (big(t, n + 1))
big(:, 1:n) = xm
big(:, n + 1) = xmkt
! np.cov(..., rowvar=False)*(t-1)/t: biased covariance of the (already centred) data
do j = 1, n + 1
   big(:, j) = big(:, j) - sum(big(:, j))/t
end do
sample = matmul(transpose(big), big)/t
betas = sample(1:n, n + 1)
varmkt = sample(n + 1, n + 1)
sample = sample(1:n, 1:n)
f = outer(betas, betas)/varmkt
do i = 1, n
   f(i, i) = sample(i, i)
end do
c = sum((sample - f)**2)
y = xm**2
p = sum(matmul(transpose(y), y))/t - sum(sample**2)
rdiag = sum(y**2)/t - sum([(sample(i, i)**2, i=1, n)])
allocate (z(t, n))
do j = 1, n
   z(:, j) = xm(:, j)*xmkt
end do
! v1(i,j) = (y'z)(i,j)/t - betas(i)*sample(i,j)
v1 = matmul(transpose(y), z)/t
do j = 1, n
   v1(:, j) = v1(:, j) - betas*sample(:, j)
end do
! sum(v1 * tile(betas).T) : element (i,j) multiplied by betas(j)
roff1 = 0.0_dp
do j = 1, n
   roff1 = roff1 + sum(v1(:, j))*betas(j)
end do
roff1 = roff1/varmkt - sum([(v1(i, i)*betas(i), i=1, n)])/varmkt
v3 = matmul(transpose(z), z)/t - varmkt*sample
roff3 = sum(v3*outer(betas, betas))/varmkt**2 - sum([(v3(i, i)*betas(i)**2, i=1, n)])/varmkt**2
roff = 2.0_dp*roff1 - roff3
r = rdiag + roff
k = (p - r)/c
delta = max(0.0_dp, min(1.0_dp, k/t))
shrunk = delta*f + (1.0_dp - delta)*sample
end subroutine lw_single_factor

!> Ledoit and Wolf (2003): shrinkage towards the constant-correlation matrix
subroutine lw_constant_correlation(x, s, shrunk, delta)
real(kind=dp), intent(in) :: x(:, :), s(:, :)
real(kind=dp), allocatable, intent(out) :: shrunk(:, :)
real(kind=dp), intent(out) :: delta
real(kind=dp), allocatable :: var(:), std(:), f(:, :), xm(:, :), y(:, :), pi_mat(:, :), &
   term1(:, :), help_(:, :), theta(:, :), stdstd(:, :)
real(kind=dp) :: r_bar, pi_hat, rho_hat, gamma_hat, kappa_hat
integer :: t, n, i, j
t = size(x, 1)
n = size(x, 2)
var = [(s(i, i), i=1, n)]
std = sqrt(var)
stdstd = outer(std, std)
r_bar = (sum(s/stdstd) - n)/(real(n, dp)*(n - 1))
f = r_bar*stdstd
do i = 1, n
   f(i, i) = var(i)
end do
xm = x
do j = 1, n
   xm(:, j) = x(:, j) - sum(x(:, j))/t
end do
y = xm**2
pi_mat = matmul(transpose(y), y)/t - 2.0_dp*matmul(transpose(xm), xm)*s/t + s**2
pi_hat = sum(pi_mat)
term1 = matmul(transpose(xm**3), xm)/t
help_ = matmul(transpose(xm), xm)/t
allocate (theta(n, n))
do j = 1, n
   do i = 1, n
      ! term2 = help_diag(i)*S(i,j); term3 = help_(i,j)*var(i); term4 = var(i)*S(i,j)
      theta(i, j) = term1(i, j) - help_(i, i)*s(i, j) - help_(i, j)*var(i) + var(i)*s(i, j)
   end do
   theta(j, j) = 0.0_dp
end do
rho_hat = sum([(pi_mat(i, i), i=1, n)]) + r_bar*sum(outer(1.0_dp/std, std)*theta)
gamma_hat = sum((s - f)**2)
kappa_hat = (pi_hat - rho_hat)/gamma_hat
delta = max(0.0_dp, min(1.0_dp, kappa_hat/t))
shrunk = delta*f + (1.0_dp - delta)*s
end subroutine lw_constant_correlation

!-----------------------------------------------------------------------------
! minimum covariance determinant
!-----------------------------------------------------------------------------

!> annualised robust covariance by the minimum covariance determinant (FastMCD of
!> Rousseeuw and Van Driessen, as in sklearn.covariance.fast_mcd: the raw estimate,
!> the biased covariance of the best support of h = (T + n + 1)/2 observations).
!> Rows with any NaN are dropped. The random starts use the Fortran generator,
!> seeded by random_state (default 0), so results differ from scikit-learn's.
function min_cov_determinant(prices, returns_data, frequency, random_state, log_returns, &
   fix_method) result(cov)
real(kind=dp), intent(in) :: prices(:, :)
logical, intent(in), optional :: returns_data, log_returns
integer, intent(in), optional :: frequency, random_state
character(len=*), intent(in), optional :: fix_method
real(kind=dp) :: cov(size(prices, 2), size(prices, 2))
real(kind=dp), allocatable :: returns(:, :), x(:, :), best_cov(:, :), c(:, :), &
   cand_cov(:, :, :), cand_det(:)
logical, allocatable :: support(:), cand_support(:, :)
real(kind=dp) :: det, best_det
integer :: freq, seed, t, n, h, trial, ntrials, nbest, i, k
integer, allocatable :: order(:)
freq = 252
if (present(frequency)) freq = frequency
seed = 0
if (present(random_state)) seed = random_state
call pfo_warn('min_cov_determinant is deprecated and will be removed in v1.5')
call get_returns(prices, returns_data, log_returns, returns)
call drop_any_nan_rows(returns, x)
t = size(x, 1)
n = size(x, 2)
h = (t + n + 1)/2
call seed_rng(seed)
ntrials = 30
nbest = 10
allocate (cand_cov(n, n, ntrials), cand_det(ntrials), cand_support(t, ntrials))
! random starts of n+1 observations, two C-steps each
do trial = 1, ntrials
   call random_subset(t, n + 1, support)
   call c_steps(x, h, support, 2, c, det)
   cand_cov(:, :, trial) = c
   cand_det(trial) = det
   cand_support(:, trial) = support
end do
order = argsort(cand_det)
best_det = huge(1.0_dp)
do k = 1, min(nbest, ntrials)
   i = order(k)
   support = cand_support(:, i)
   call c_steps(x, h, support, 100, c, det)
   if (det < best_det) then
      best_det = det
      best_cov = c
   end if
end do
cov = fix_nonpositive_semidefinite(best_cov*freq, fix_method)
end function min_cov_determinant

!> concentration steps: from a support, compute location and covariance, then
!> keep the h observations with the smallest Mahalanobis distances
subroutine c_steps(x, h, support, max_iter, cov, det)
real(kind=dp), intent(in) :: x(:, :)
integer, intent(in) :: h, max_iter
logical, intent(inout) :: support(:)
real(kind=dp), allocatable, intent(out) :: cov(:, :)
real(kind=dp), intent(out) :: det
real(kind=dp), allocatable :: loc(:), xc(:, :), prec(:, :), dist(:), l(:, :), xs(:, :)
real(kind=dp) :: det_old
integer, allocatable :: order(:)
integer :: it, t, n, i, m
logical :: ok
t = size(x, 1)
n = size(x, 2)
det_old = huge(1.0_dp)
allocate (l(n, n))
do it = 1, max_iter
   m = count(support)
   xs = reshape([(pack(x(:, i), support), i=1, n)], [m, n])
   loc = sum(xs, dim=1)/m
   do i = 1, n
      xs(:, i) = xs(:, i) - loc(i)
   end do
   cov = matmul(transpose(xs), xs)/m
   call cholesky(cov, l, ok)
   if (.not. ok) then
      det = 0.0_dp
      return
   end if
   det = 2.0_dp*sum(log([(l(i, i), i=1, n)]))
   if (det >= det_old .and. it > 1) exit
   det_old = det
   prec = inverse(cov)
   xc = x
   do i = 1, n
      xc(:, i) = x(:, i) - loc(i)
   end do
   dist = sum(matmul(xc, prec)*xc, dim=2)
   order = argsort(dist)
   support = .false.
   support(order(1:h)) = .true.
end do
end subroutine c_steps

subroutine seed_rng(seed)
integer, intent(in) :: seed
integer :: nseed, i
integer, allocatable :: s(:)
call random_seed(size=nseed)
allocate (s(nseed))
s = [(1234567 + 7919*i + 104729*seed, i=1, nseed)]
call random_seed(put=s)
end subroutine seed_rng

subroutine random_subset(t, k, support)
integer, intent(in) :: t, k
logical, allocatable, intent(out) :: support(:)
real(kind=dp) :: u
integer :: chosen, i
allocate (support(t))
support = .false.
chosen = 0
do while (chosen < k)
   call random_number(u)
   i = 1 + min(t - 1, int(u*t))
   if (.not. support(i)) then
      support(i) = .true.
      chosen = chosen + 1
   end if
end do
end subroutine random_subset

end module pfo_risk_models
