!> The examples of PyPortfolioOpt's README, in Fortran
program xreadme
use portfolioopt
implicit none
character(len=label_len), allocatable :: dates(:), tickers(:)
character(len=ticker_len) :: view_tickers(5)
real(kind=dp), allocatable :: prices(:, :), mu(:), s(:, :), w(:), latest(:), rets(:)
real(kind=dp) :: perf(3)
type(efficient_frontier) :: ef
type(discrete_allocation) :: da
type(black_litterman_model) :: bl
integer :: i

! read in price data
call read_csv_table('data/stock_prices.csv', dates, tickers, prices)

! expected returns and sample covariance
mu = mean_historical_return(prices)
s = sample_cov(prices)

! optimize for maximal Sharpe ratio
ef = efficient_frontier(mu, s, tickers)
call ef%max_sharpe()
w = ef%clean_weights()
call ef%save_weights_to_file('weights.csv')
write (*, '(a)') 'Maximum Sharpe ratio portfolio:'
call print_weights(tickers, w)
perf = ef%portfolio_performance(verbose=.true.)

! convert the weights to an allocation of shares
latest = get_latest_prices(prices)
da = discrete_allocation(w, latest, tickers, total_portfolio_value=10000.0_dp)
call da%greedy_portfolio()
write (*, '(/,a)') 'Discrete allocation:'
do i = 1, size(tickers)
   if (da%allocation(i) /= 0) write (*, '(a,": ",i0)') trim(tickers(i)), da%allocation(i)
end do
write (*, '(a,f0.2)') 'Funds remaining: $', da%leftover

! market neutral
ef = efficient_frontier(mu, s, tickers, lower=-1.0_dp, upper=1.0_dp)
call ef%efficient_return(0.2_dp, market_neutral=.true.)
write (*, '(/,a)') 'Market-neutral portfolio with a return of 20%:'
call print_weights(tickers, ef%weights)

! L2 regularisation: fewer negligible weights
ef = efficient_frontier(mu, s, tickers)
call ef%add_l2_reg(gamma=1.0_dp)
call ef%max_sharpe()
write (*, '(/,a)') 'Maximum Sharpe ratio with L2 regularisation (gamma = 1):'
call print_weights(tickers, ef%weights)

! Black-Litterman
view_tickers = [character(len=ticker_len) :: 'AAPL', 'BBY', 'BAC', 'SBUX', 'T']
bl = black_litterman_model(s, tickers, pi_method='equal', &
   absolute_views=[0.20_dp, -0.30_dp, 0.0_dp, -0.2_dp, 0.131321_dp], view_tickers=view_tickers, &
   omega_method='default')
rets = bl%bl_returns()
ef = efficient_frontier(rets, s, tickers)
call ef%max_sharpe()
write (*, '(/,a)') 'Maximum Sharpe ratio with Black-Litterman returns:'
call print_weights(tickers, ef%weights)

contains

subroutine print_weights(t, x)
character(len=*), intent(in) :: t(:)
real(kind=dp), intent(in) :: x(:)
integer :: k
do k = 1, size(t)
   write (*, '(a,": ",f7.4)') trim(t(k)), x(k)
end do
end subroutine print_weights

end program xreadme
