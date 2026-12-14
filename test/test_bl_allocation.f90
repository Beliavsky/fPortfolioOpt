!> Black-Litterman and discrete allocation against PyPortfolioOpt
program test_bl_allocation
use pfo_kinds, only: dp, set_warnings, ticker_len
use pfo_io, only: label_len
use pfo_expected_returns, only: mean_historical_return, ema_historical_return
use pfo_risk_models, only: sample_cov, covariance_shrinkage
use pfo_efficient_frontier, only: efficient_frontier
use pfo_black_litterman
use pfo_discrete_allocation
use pfo_test_utils
implicit none
character(len=label_len), allocatable :: dates(:), tickers(:)
real(kind=dp), allocatable :: prices(:, :), mu(:), s(:, :), spy(:), prior(:), p(:, :), &
   latest(:), w(:), mcaps(:), slw(:, :)
character(len=ticker_len) :: vt(4)
type(black_litterman_model) :: bl
type(covariance_shrinkage) :: cs
type(efficient_frontier) :: ef
type(discrete_allocation) :: da
real(kind=dp) :: delta, total
integer :: n, i
real(kind=dp), parameter :: tol = 1.0e-10_dp

call set_warnings(.false.)
call load_reference()
call load_stock_data(dates, tickers, prices)
n = size(prices, 2)
mu = mean_historical_return(prices)
s = sample_cov(prices)
mcaps = [927e9_dp, 1.19e12_dp, 574e9_dp, 533e9_dp, 867e9_dp, 96e9_dp, 43e9_dp, 339e9_dp, &
   301e9_dp, 51e9_dp, 61e9_dp, 78e9_dp, 0.0_dp, 295e9_dp, 1e9_dp, 22e9_dp, 288e9_dp, 212e9_dp, &
   422e9_dp, 102e9_dp]

! the SPY prices on their own dates
block
   use pfo_io, only: read_csv_table
   character(len=label_len), allocatable :: d(:), c(:)
   real(kind=dp), allocatable :: v(:, :)
   call read_csv_table('data/spy_prices.csv', d, c, v)
   spy = v(:, 1)
end block
delta = market_implied_risk_aversion(spy, risk_free_rate=0.02_dp)
call check('bl_delta', [delta], tol, tol)
prior = market_implied_prior_returns(mcaps, delta, s, 0.02_dp)
call check('bl_prior', prior, tol, tol)
vt = [character(len=ticker_len) :: 'GOOG', 'AAPL', 'FB', 'BABA']
bl = black_litterman_model(s, tickers, pi=prior, absolute_views=[0.4_dp, -0.3_dp, 0.3_dp, 0.0_dp], &
   view_tickers=vt)
call check('bl_rets', bl%bl_returns(), tol, tol)
call check('bl_cov', reshape(bl%bl_cov(), [n*n]), tol, tol)
call bl%bl_weights(delta)
call check('bl_w', bl%weights, tol, tol)
call check('bl_perf', bl%portfolio_performance(), tol, tol)
bl = black_litterman_model(s, tickers, pi_method='market', market_caps=mcaps, &
   risk_aversion=delta, risk_free_rate=0.02_dp, absolute_views=[0.4_dp, -0.3_dp, 0.3_dp, 0.0_dp], &
   view_tickers=vt)
call check('bl_mkt_rets', bl%bl_returns(), tol, tol)
bl = black_litterman_model(s, tickers, pi=prior, absolute_views=[0.4_dp, -0.3_dp, 0.3_dp, 0.0_dp], &
   view_tickers=vt, omega_method='idzorek', view_confidences=[0.6_dp, 0.2_dp, 0.9_dp, 0.5_dp])
call check('bl_idz_omega', [(bl%omega(i, i), i=1, 4)], tol, tol)
call check('bl_idz_rets', bl%bl_returns(), tol, tol)
allocate (p(2, n))
p = 0.0_dp
p(1, 1) = 1.0_dp; p(1, 2) = -1.0_dp; p(2, 5) = 0.5_dp; p(2, 6) = 0.5_dp
bl = black_litterman_model(s, tickers, pi_method='equal', q=[0.05_dp, 0.1_dp], p=p, tau=0.1_dp)
call check('bl_rel_rets', bl%bl_returns(), tol, tol)
call check('bl_rel_cov', reshape(bl%bl_cov(), [n*n]), tol, tol)
call cs%init(prices)
slw = cs%ledoit_wolf()
bl = black_litterman_model(slw, tickers, pi=ema_historical_return(prices), q=[(0.1_dp, i=1, n)])
call check('bl_allviews_rets', bl%bl_returns(), tol, tol)

! discrete allocation
latest = get_latest_prices(prices)
call check('latest_prices', latest)
ef = efficient_frontier(mu, s, tickers)
call ef%max_sharpe(0.02_dp)
w = ef%weights
da = discrete_allocation(w, latest, tickers, short_ratio=0.3_dp)
call da%greedy_portfolio()
call check('da_greedy_alloc', real(da%allocation, dp))
call check('da_greedy_left', [da%leftover], 1.0e-6_dp)
call check('da_greedy_rmse', [da%allocation_rmse_error()], 1.0e-8_dp)
da = discrete_allocation(w, latest, tickers, short_ratio=0.3_dp)
call da%lp_portfolio()
total = sum(da%allocation*latest) + da%leftover
call check('da_lp total', [total], 1.0e-6_dp, expected=[10000.0_dp])
call check_true('da_lp objective not above ECOS_BB''s', &
   lp_objective(da%allocation) <= lp_objective(nint(ref('da_lp_alloc'))) + 1.0e-6_dp)
call check_true('da_lp rmse < 0.02', da%allocation_rmse_error() < 0.02_dp)

ef = efficient_frontier(mu, s, tickers, lower=-1.0_dp, upper=1.0_dp)
call ef%max_sharpe(0.02_dp)
w = ef%weights
call check('da_short_weights', w, 1.0e-6_dp)
w = ref('da_short_weights') ! the allocation is sensitive to the 6th digit of the weights
da = discrete_allocation(w, latest, tickers, short_ratio=0.3_dp)
call da%greedy_portfolio()
call check('da_greedy_short_alloc', real(da%allocation, dp))
call check('da_greedy_short_left', [da%leftover], 1.0e-6_dp)
da = discrete_allocation(w, latest, tickers, total_portfolio_value=50000.0_dp, short_ratio=0.5_dp)
call da%greedy_portfolio(reinvest=.true.)
call check('da_greedy_reinvest_alloc', real(da%allocation, dp))
call check('da_greedy_reinvest_left', [da%leftover], 1.0e-6_dp)
da = discrete_allocation(w, latest, tickers, short_ratio=0.3_dp)
call da%lp_portfolio()
total = sum(abs(da%allocation)*latest) + da%leftover
call check('da_lp_short total', [total], 1.0e-6_dp, expected=[13000.0_dp])
call check_true('da_lp_short rmse < 0.1', da%allocation_rmse_error() < 0.1_dp)
call finish_tests()

contains

!> the objective of the integer program for the long part, with weights w
real(kind=dp) function lp_objective(x)
integer, intent(in) :: x(:)
real(kind=dp) :: v
v = 10000.0_dp
lp_objective = sum(abs(w*v - x*latest)) + v - sum(x*latest)
end function lp_objective

end program test_bl_allocation
