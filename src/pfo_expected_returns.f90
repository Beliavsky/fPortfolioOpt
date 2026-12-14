!> Estimates of expected (annualised) returns: a translation of
!> pypfopt.expected_returns.
!>
!> Prices are given as an array prices(T, n): each row a date, each column an
!> asset, with NaN for missing values. All estimators convert prices to returns
!> first, unless returns_data is .true.
module pfo_expected_returns
use pfo_kinds, only: dp, nan, is_nan, is_finite, pfo_warn, raise_error, pfo_not_implemented
use pfo_stats, only: pct_change, drop_all_nan_rows, nanprod, nancount, nanmean, &
   ewm_mean_last, pairwise_cov, row_nanmean
implicit none
private
public :: returns_from_prices, prices_from_returns, return_model, mean_historical_return, &
   ema_historical_return, capm_return, check_returns

contains

!> daily returns from prices (rows that are entirely NaN are dropped)
function returns_from_prices(prices, log_returns) result(returns)
real(kind=dp), intent(in) :: prices(:, :)
logical, intent(in), optional :: log_returns
real(kind=dp), allocatable :: returns(:, :)
real(kind=dp), allocatable :: r(:, :)
logical :: log_
log_ = .false.
if (present(log_returns)) log_ = log_returns
r = pct_change(prices)
if (log_) r = log(1.0_dp + r)
call drop_all_nan_rows(r, returns)
end function returns_from_prices

!> pseudo-prices from returns, starting at 1 (the first row of returns is ignored,
!> as in PyPortfolioOpt)
function prices_from_returns(returns, log_returns) result(prices)
real(kind=dp), intent(in) :: returns(:, :)
logical, intent(in), optional :: log_returns
real(kind=dp) :: prices(size(returns, 1), size(returns, 2))
logical :: log_
integer :: i
log_ = .false.
if (present(log_returns)) log_ = log_returns
if (log_) then
   prices = exp(returns)
else
   prices = 1.0_dp + returns
end if
prices(1, :) = 1.0_dp
do i = 2, size(prices, 1)
   prices(i, :) = prices(i - 1, :)*prices(i, :)
end do
end function prices_from_returns

!> warn if returns contain NaN after the first valid value, or infinities
subroutine check_returns(returns)
real(kind=dp), intent(in) :: returns(:, :)
integer :: j, i
logical :: started, bad
bad = .false.
do j = 1, size(returns, 2)
   started = .false.
   do i = 1, size(returns, 1)
      if (.not. is_nan(returns(i, j))) started = .true.
      if (started .and. is_nan(returns(i, j))) bad = .true.
   end do
end do
if (bad) call pfo_warn('Some returns are NaN. Please check your price data.')
if (any(.not. is_finite(returns) .and. .not. is_nan(returns))) &
   call pfo_warn('Some returns are infinite. Please check your price data.')
end subroutine check_returns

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

!> annualised mean historical return: geometric (CAGR) if compounding (default),
!> arithmetic otherwise
function mean_historical_return(prices, returns_data, compounding, frequency, log_returns) &
   result(mu)
real(kind=dp), intent(in) :: prices(:, :)
logical, intent(in), optional :: returns_data, compounding, log_returns
integer, intent(in), optional :: frequency
real(kind=dp) :: mu(size(prices, 2))
real(kind=dp), allocatable :: returns(:, :)
integer :: freq
logical :: comp
freq = 252
if (present(frequency)) freq = frequency
comp = .true.
if (present(compounding)) comp = compounding
call get_returns(prices, returns_data, log_returns, returns)
call check_returns(returns)
if (comp) then
   mu = nanprod(1.0_dp + returns)**(real(freq, dp)/nancount(returns)) - 1.0_dp
else
   mu = nanmean(returns)*freq
end if
end function mean_historical_return

!> annualised exponentially weighted mean of historical returns
function ema_historical_return(prices, returns_data, compounding, span, frequency, &
   log_returns) result(mu)
real(kind=dp), intent(in) :: prices(:, :)
logical, intent(in), optional :: returns_data, compounding, log_returns
integer, intent(in), optional :: span, frequency
real(kind=dp) :: mu(size(prices, 2))
real(kind=dp), allocatable :: returns(:, :)
integer :: freq, span_, j
logical :: comp
freq = 252
if (present(frequency)) freq = frequency
span_ = 500
if (present(span)) span_ = span
comp = .true.
if (present(compounding)) comp = compounding
call get_returns(prices, returns_data, log_returns, returns)
call check_returns(returns)
do j = 1, size(mu)
   mu(j) = ewm_mean_last(returns(:, j), real(span_, dp))
end do
if (comp) then
   mu = (1.0_dp + mu)**freq - 1.0_dp
else
   mu = mu*freq
end if
end function ema_historical_return

!> CAPM estimate of returns, R_i = R_f + beta_i (E(R_m) - R_f). Without
!> market_prices, the equally weighted portfolio of the assets is the market.
!> market_prices must have the same rows (dates) as prices.
function capm_return(prices, market_prices, returns_data, risk_free_rate, compounding, &
   frequency, log_returns) result(mu)
real(kind=dp), intent(in) :: prices(:, :)
real(kind=dp), intent(in), optional :: market_prices(:)
logical, intent(in), optional :: returns_data, compounding, log_returns
real(kind=dp), intent(in), optional :: risk_free_rate
integer, intent(in), optional :: frequency
real(kind=dp) :: mu(size(prices, 2))
real(kind=dp), allocatable :: returns(:, :), all_returns(:, :), c(:, :), mkt(:, :), r(:, :)
logical, allocatable :: keep(:)
real(kind=dp) :: rf, mkt_mean
integer :: freq, n, t
logical :: comp, rd, log_
freq = 252
if (present(frequency)) freq = frequency
comp = .true.
if (present(compounding)) comp = compounding
rf = 0.0_dp
if (present(risk_free_rate)) rf = risk_free_rate
rd = .false.
if (present(returns_data)) rd = returns_data
log_ = .false.
if (present(log_returns)) log_ = log_returns
n = size(prices, 2)
if (present(market_prices)) then
   if (rd) then
      returns = prices
      allocate (mkt(size(market_prices), 1))
      mkt(:, 1) = market_prices
   else
      r = pct_change(prices)
      if (log_) r = log(1.0_dp + r)
      call drop_all_nan_rows(r, returns, keep)
      t = size(market_prices)
      mkt = pct_change(reshape(market_prices, [t, 1]))
      if (log_) mkt = log(1.0_dp + mkt)
      mkt = reshape(pack(mkt(:, 1), keep), [count(keep), 1])
   end if
   allocate (all_returns(size(returns, 1), n + 1))
   all_returns(:, 1:n) = returns
   all_returns(:, n + 1) = mkt(:, 1)
else
   call get_returns(prices, returns_data, log_returns, returns)
   allocate (all_returns(size(returns, 1), n + 1))
   all_returns(:, 1:n) = returns
   all_returns(:, n + 1) = row_nanmean(returns)
end if
call check_returns(all_returns)
c = pairwise_cov(all_returns)
if (comp) then
   mkt_mean = product(1.0_dp + all_returns(:, n + 1), mask=.not. is_nan(all_returns(:, n + 1))) &
      **(real(freq, dp)/count(.not. is_nan(all_returns(:, n + 1)))) - 1.0_dp
else
   mkt_mean = sum(all_returns(:, n + 1), mask=.not. is_nan(all_returns(:, n + 1))) &
      /count(.not. is_nan(all_returns(:, n + 1)))*freq
end if
mu = rf + c(1:n, n + 1)/c(n + 1, n + 1)*(mkt_mean - rf)
end function capm_return

!> compute expected returns with the model named by method:
!> "mean_historical_return" (default), "ema_historical_return" or "capm_return"
function return_model(prices, method, returns_data, compounding, frequency, log_returns, &
   stat) result(mu)
real(kind=dp), intent(in) :: prices(:, :)
character(len=*), intent(in), optional :: method
logical, intent(in), optional :: returns_data, compounding, log_returns
integer, intent(in), optional :: frequency
integer, intent(out), optional :: stat
real(kind=dp) :: mu(size(prices, 2))
character(len=:), allocatable :: m
m = 'mean_historical_return'
if (present(method)) m = method
if (present(stat)) stat = 0
select case (m)
case ('mean_historical_return')
   mu = mean_historical_return(prices, returns_data, compounding, frequency, log_returns)
case ('ema_historical_return')
   mu = ema_historical_return(prices, returns_data, compounding, frequency=frequency, &
      log_returns=log_returns)
case ('capm_return')
   mu = capm_return(prices, returns_data=returns_data, compounding=compounding, &
      frequency=frequency, log_returns=log_returns)
case default
   mu = nan()
   call raise_error(pfo_not_implemented, 'Return model '//m//' not implemented', stat)
end select
end function return_model

end module pfo_expected_returns
