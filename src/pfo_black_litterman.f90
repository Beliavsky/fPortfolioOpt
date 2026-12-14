!> The Black-Litterman model: a translation of pypfopt.black_litterman.
!>
!> Views are given either as absolute views (tickers and expected returns) or as
!> a picking matrix P (K, n) and view returns Q (K). The prior pi is given, or
!> "market" (implied by market capitalisations) or "equal". The uncertainty matrix
!> omega is given, or "default" (proportional to the variance of the views) or
!> "idzorek" (from percentage confidences).
module pfo_black_litterman
use pfo_kinds, only: dp, ticker_len, nan, is_nan, pfo_warn, raise_error, pfo_value_error, &
   pfo_type_error
use pfo_linalg, only: solve, diag_matrix
use pfo_stats, only: sample_var
use pfo_base, only: base_optimizer, portfolio_performance, ticker_index
implicit none
private
public :: black_litterman_model, market_implied_prior_returns, market_implied_risk_aversion, &
   default_omega, idzorek_method

type, extends(base_optimizer) :: black_litterman_model
   real(kind=dp), allocatable :: cov_matrix(:, :)
   real(kind=dp), allocatable :: pi(:)       !< prior expected returns (n)
   real(kind=dp), allocatable :: q(:)        !< view returns (K)
   real(kind=dp), allocatable :: p(:, :)     !< picking matrix (K, n)
   real(kind=dp), allocatable :: omega(:, :) !< uncertainty of the views (K, K)
   real(kind=dp) :: tau = 0.05_dp
   real(kind=dp) :: risk_aversion = 1.0_dp
   real(kind=dp), allocatable :: posterior_rets(:), posterior_cov(:, :)
contains
   procedure :: bl_returns
   procedure :: bl_cov
   procedure :: bl_weights
   procedure :: optimize => bl_weights
   procedure :: portfolio_performance => bl_portfolio_performance
end type black_litterman_model

interface black_litterman_model
   module procedure new_black_litterman_model
end interface black_litterman_model

contains

!> prior returns implied by market capitalisations:
!> pi = delta * S w_mkt + rf, with w_mkt = market_caps/sum(market_caps)
function market_implied_prior_returns(market_caps, risk_aversion, cov_matrix, risk_free_rate) &
   result(pi)
real(kind=dp), intent(in) :: market_caps(:), risk_aversion, cov_matrix(:, :)
real(kind=dp), intent(in), optional :: risk_free_rate
real(kind=dp) :: pi(size(market_caps))
real(kind=dp) :: rf
rf = 0.0_dp
if (present(risk_free_rate)) rf = risk_free_rate
pi = risk_aversion*matmul(cov_matrix, market_caps/sum(market_caps)) + rf
end function market_implied_prior_returns

!> market-implied risk aversion (r - rf)/var from market prices (NaN rows of the
!> returns are dropped)
function market_implied_risk_aversion(market_prices, frequency, risk_free_rate) result(delta)
real(kind=dp), intent(in) :: market_prices(:)
integer, intent(in), optional :: frequency
real(kind=dp), intent(in), optional :: risk_free_rate
real(kind=dp) :: delta
real(kind=dp), allocatable :: rets(:)
real(kind=dp) :: rf, r, v
integer :: freq, t
freq = 252
if (present(frequency)) freq = frequency
rf = 0.0_dp
if (present(risk_free_rate)) rf = risk_free_rate
t = size(market_prices)
rets = market_prices(2:t)/market_prices(1:t - 1) - 1.0_dp
rets = pack(rets, .not. is_nan(rets))
r = sum(rets)/size(rets)*freq
v = sample_var(rets)*freq
delta = (r - rf)/v
end function market_implied_risk_aversion

!> omega = diag(tau P S P')
function default_omega(cov_matrix, p, tau) result(omega)
real(kind=dp), intent(in) :: cov_matrix(:, :), p(:, :), tau
real(kind=dp) :: omega(size(p, 1), size(p, 1))
real(kind=dp) :: m(size(p, 1), size(p, 1))
integer :: i
m = tau*matmul(matmul(p, cov_matrix), transpose(p))
omega = 0.0_dp
do i = 1, size(p, 1)
   omega(i, i) = m(i, i)
end do
end function default_omega

!> Idzorek's method: omega from percentage confidences (0 to 1) in the views
function idzorek_method(view_confidences, cov_matrix, pi, q, p, tau, risk_aversion, stat) &
   result(omega)
real(kind=dp), intent(in) :: view_confidences(:), cov_matrix(:, :), pi(:), q(:), p(:, :), tau
real(kind=dp), intent(in), optional :: risk_aversion
integer, intent(out), optional :: stat
real(kind=dp) :: omega(size(q), size(q))
real(kind=dp) :: conf, alpha
integer :: k
if (present(stat)) stat = 0
omega = 0.0_dp
do k = 1, size(q)
   conf = view_confidences(k)
   if (conf < 0.0_dp .or. conf > 1.0_dp) then
      call raise_error(pfo_value_error, 'View confidences must be between 0 and 1', stat)
      return
   end if
   if (conf == 0.0_dp) then
      omega(k, k) = 1.0e6_dp
      cycle
   end if
   alpha = (1.0_dp - conf)/conf
   omega(k, k) = tau*alpha*dot_product(p(k, :), matmul(cov_matrix, p(k, :)))
end do
end function idzorek_method

!> create the model.
!>  - views: absolute_views (with view_tickers), or q with p; if p is absent and
!>    q has n elements, p is the identity
!>  - prior: pi, or pi_method = "market" (with market_caps and risk_free_rate) or
!>    "equal"; with none, a zero prior
!>  - omega: omega, or omega_method = "default" or "idzorek" (with view_confidences)
function new_black_litterman_model(cov_matrix, tickers, pi, pi_method, market_caps, &
   risk_free_rate, absolute_views, view_tickers, q, p, omega, omega_method, view_confidences, &
   tau, risk_aversion, stat) result(bl)
real(kind=dp), intent(in) :: cov_matrix(:, :)
character(len=*), intent(in), optional :: tickers(:)
real(kind=dp), intent(in), optional :: pi(:)
character(len=*), intent(in), optional :: pi_method
real(kind=dp), intent(in), optional :: market_caps(:), risk_free_rate
real(kind=dp), intent(in), optional :: absolute_views(:)
character(len=*), intent(in), optional :: view_tickers(:)
real(kind=dp), intent(in), optional :: q(:), p(:, :), omega(:, :)
character(len=*), intent(in), optional :: omega_method
real(kind=dp), intent(in), optional :: view_confidences(:), tau, risk_aversion
integer, intent(out), optional :: stat
type(black_litterman_model) :: bl
integer :: n, k, i, j
character(len=:), allocatable :: om
if (present(stat)) stat = 0
n = size(cov_matrix, 1)
call bl%init_base(n, tickers)
bl%cov_matrix = cov_matrix
! views
if (present(absolute_views)) then
   if (.not. present(view_tickers)) then
      call raise_error(pfo_type_error, 'view_tickers must be given with absolute_views', stat)
      return
   end if
   k = size(absolute_views)
   bl%q = absolute_views
   allocate (bl%p(k, n))
   bl%p = 0.0_dp
   do i = 1, k
      j = ticker_index(bl%tickers, view_tickers(i))
      if (j == 0) then
         call raise_error(pfo_value_error, 'Providing a view on an asset not in the universe', &
            stat)
         return
      end if
      bl%p(i, j) = 1.0_dp
   end do
else if (present(q)) then
   bl%q = q
   if (present(p)) then
      bl%p = p
   else if (size(q) == n) then
      allocate (bl%p(n, n))
      bl%p = diag_matrix([(1.0_dp, i=1, n)])
   else
      call raise_error(pfo_type_error, 'P must be an array or dataframe', stat)
      return
   end if
else
   call raise_error(pfo_type_error, 'Q must be an array or dataframe', stat)
   return
end if
k = size(bl%q)
! risk aversion
bl%risk_aversion = 1.0_dp
if (present(risk_aversion)) bl%risk_aversion = risk_aversion
if (bl%risk_aversion <= 0.0_dp) then
   call raise_error(pfo_value_error, 'risk_aversion should be a positive float', stat)
   return
end if
! prior
allocate (bl%pi(n))
if (present(pi)) then
   bl%pi = pi
else if (present(pi_method)) then
   select case (pi_method)
   case ('market')
      if (.not. present(market_caps)) then
         call raise_error(pfo_value_error, 'Please pass a series/array of market caps via '// &
            'the market_caps keyword argument', stat)
         return
      end if
      bl%pi = market_implied_prior_returns(market_caps, bl%risk_aversion, cov_matrix, &
         risk_free_rate)
   case ('equal')
      bl%pi = 1.0_dp/n
   case default
      call raise_error(pfo_type_error, 'pi must be an array or series', stat)
      return
   end select
else
   call pfo_warn('Running Black-Litterman with no prior.')
   bl%pi = 0.0_dp
end if
! tau
bl%tau = 0.05_dp
if (present(tau)) bl%tau = tau
if (bl%tau <= 0.0_dp .or. bl%tau > 1.0_dp) then
   call raise_error(pfo_value_error, 'tau should be between 0 and 1', stat)
   return
end if
if (size(bl%p, 1) /= k .or. size(bl%p, 2) /= n) then
   call raise_error(pfo_value_error, 'P must have dimensions KxN', stat)
   return
end if
! omega
if (present(omega)) then
   bl%omega = omega
else
   om = 'default'
   if (present(omega_method)) om = omega_method
   select case (om)
   case ('idzorek')
      if (.not. present(view_confidences)) then
         call raise_error(pfo_value_error, 'To use Idzorek''s method, please supply a vector '// &
            'of percentage confidence levels for each view.', stat)
         return
      end if
      if (size(view_confidences) /= k) then
         call raise_error(pfo_value_error, 'view_confidences should be a numpy 1D array or '// &
            'vector with the same length as the number of views.', stat)
         return
      end if
      bl%omega = idzorek_method(view_confidences, cov_matrix, bl%pi, bl%q, bl%p, bl%tau, &
         bl%risk_aversion, stat)
   case ('default')
      bl%omega = default_omega(cov_matrix, bl%p, bl%tau)
   case default
      call raise_error(pfo_type_error, 'self.omega must be a square array, dataframe, or string', &
         stat)
      return
   end select
end if
if (size(bl%omega, 1) /= k .or. size(bl%omega, 2) /= k) then
   call raise_error(pfo_value_error, 'omega must have dimensions KxK', stat)
   return
end if
end function new_black_litterman_model

!> posterior expected returns: pi + tau S P' (P tau S P' + omega)^-1 (Q - P pi)
function bl_returns(self) result(rets)
class(black_litterman_model), intent(inout) :: self
real(kind=dp) :: rets(self%n_assets)
real(kind=dp), allocatable :: tsp(:, :), a(:, :)
tsp = self%tau*matmul(self%cov_matrix, transpose(self%p))
a = matmul(self%p, tsp) + self%omega
rets = self%pi + matmul(tsp, solve(a, self%q - matmul(self%p, self%pi)))
self%posterior_rets = rets
end function bl_returns

!> posterior covariance: S + tau S - tau S P' (P tau S P' + omega)^-1 P tau S
function bl_cov(self) result(cov)
class(black_litterman_model), intent(inout) :: self
real(kind=dp) :: cov(self%n_assets, self%n_assets)
real(kind=dp), allocatable :: tsp(:, :), a(:, :), m(:, :)
tsp = self%tau*matmul(self%cov_matrix, transpose(self%p))
a = matmul(self%p, tsp) + self%omega
m = self%tau*self%cov_matrix - matmul(tsp, solve(a, transpose(tsp)))
cov = self%cov_matrix + m
self%posterior_cov = cov
end function bl_cov

!> implied weights from the posterior returns: (delta S)^-1 mu, normalised to sum
!> to one (risk_aversion defaults to the model's)
subroutine bl_weights(self, risk_aversion)
class(black_litterman_model), intent(inout) :: self
real(kind=dp), intent(in), optional :: risk_aversion
real(kind=dp) :: delta
real(kind=dp), allocatable :: rets(:), raw(:)
delta = self%risk_aversion
if (present(risk_aversion)) delta = risk_aversion
rets = self%bl_returns()
raw = solve(delta*self%cov_matrix, rets)
self%weights = raw/sum(raw)
end subroutine bl_weights

!> return, volatility and Sharpe ratio with the posterior returns and covariance
function bl_portfolio_performance(self, verbose, risk_free_rate) result(perf)
class(black_litterman_model), intent(inout) :: self
logical, intent(in), optional :: verbose
real(kind=dp), intent(in), optional :: risk_free_rate
real(kind=dp) :: perf(3)
real(kind=dp), allocatable :: c(:, :)
if (.not. allocated(self%posterior_cov)) c = self%bl_cov()
if (.not. allocated(self%posterior_rets)) c = reshape(self%bl_returns(), [self%n_assets, 1])
perf = portfolio_performance(self%weights, self%posterior_rets, self%posterior_cov, verbose, &
   risk_free_rate)
end function bl_portfolio_performance

end module pfo_black_litterman
