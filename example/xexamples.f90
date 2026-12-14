!> A tour of fPortfolioOpt, following PyPortfolioOpt's example/examples.py:
!> risk parity with a custom nonconvex objective, Black-Litterman with relative
!> views, HRP, CLA, the other risk measures, and plots (gnuplot scripts).
module risk_parity_objective
use portfolioopt, only: dp, custom_objective
implicit none
type, extends(custom_objective) :: deviation_risk_parity
   real(kind=dp), allocatable :: cov(:, :)
contains
   procedure :: value => drp_value
end type deviation_risk_parity
contains
!> sum over i, j of (w_i (S w)_i - w_j (S w)_j)**2
function drp_value(self, w) result(f)
class(deviation_risk_parity), intent(inout) :: self
real(kind=dp), intent(in) :: w(:)
real(kind=dp) :: f, rc(size(w))
integer :: i
rc = w*matmul(self%cov, w)
f = 0.0_dp
do i = 1, size(w)
   f = f + sum((rc - rc(i))**2)
end do
end function drp_value
end module risk_parity_objective

program xexamples
use portfolioopt
use risk_parity_objective
implicit none
character(len=label_len), allocatable :: dates(:), tickers(:), d(:), c(:)
real(kind=dp), allocatable :: prices(:, :), mu(:), s(:, :), r(:, :), spy(:, :), prior(:), &
   p(:, :), rets(:), pa(:, :), ra(:, :), mua(:)
real(kind=dp) :: perf(3), delta
type(efficient_frontier) :: ef
type(deviation_risk_parity) :: drp
type(black_litterman_model) :: bl
type(hrp_opt) :: h
type(cla) :: cl
type(efficient_semivariance) :: es
type(efficient_cvar) :: ecv
type(efficient_cdar) :: ecd
type(covariance_shrinkage) :: cs
real(kind=dp), parameter :: mcaps(20) = [927e9_dp, 1.19e12_dp, 574e9_dp, 533e9_dp, 867e9_dp, &
   96e9_dp, 43e9_dp, 339e9_dp, 301e9_dp, 51e9_dp, 61e9_dp, 78e9_dp, 0.0_dp, 295e9_dp, 1e9_dp, &
   22e9_dp, 288e9_dp, 212e9_dp, 422e9_dp, 102e9_dp]

call read_csv_table('data/stock_prices.csv', dates, tickers, prices)
mu = mean_historical_return(prices)
s = sample_cov(prices)

write (*, '(a)') '--- risk models: annualised volatility of GOOG'
call cs%init(prices)
write (*, '(a,f8.4)') 'sample covariance       ', sqrt(s(1, 1))
write (*, '(a,f8.4)') 'exponential covariance  ', sqrt(element11(exp_cov(prices)))
write (*, '(a,f8.4,a,f6.4)') 'Ledoit-Wolf             ', sqrt(element11(cs%ledoit_wolf())), &
   '   shrinkage ', cs%delta

write (*, '(/,a)') '--- deviation risk parity (a nonconvex objective, solved by SLSQP)'
drp%cov = s
ef = efficient_frontier(mu, s, tickers)
call ef%nonconvex_objective(drp)
perf = ef%portfolio_performance(verbose=.true.)

write (*, '(/,a)') '--- Black-Litterman with relative views'
call read_csv_table('data/spy_prices.csv', d, c, spy)
delta = market_implied_risk_aversion(spy(:, 1))
prior = market_implied_prior_returns(mcaps, delta, s)
allocate (p(3, 20))
p = 0.0_dp
p(1, 20) = 1.0_dp                       ! SBUX will drop 20%
p(2, 1) = 1.0_dp; p(2, 3) = -1.0_dp     ! GOOG will outperform FB by 10%
p(3, [6, 11]) = -0.5_dp; p(3, [9, 19]) = 0.5_dp ! BAC and JPM will outperform T and GE by 15%
bl = black_litterman_model(s, tickers, pi=prior, q=[-0.20_dp, 0.10_dp, 0.15_dp], p=p, tau=0.01_dp)
rets = bl%bl_returns()
ef = efficient_frontier(rets, s, tickers)
call ef%max_sharpe()
call ef%print_weights()
perf = ef%portfolio_performance(verbose=.true.)

write (*, '(/,a)') '--- Hierarchical Risk Parity'
r = returns_from_prices(prices)
h = hrp_opt(returns=r, tickers=tickers)
call h%optimize()
perf = h%portfolio_performance(verbose=.true.)
call h%print_weights()
call plot_dendrogram(h, 'hrp_dendrogram')

write (*, '(/,a)') '--- Critical Line Algorithm'
cl = cla(mu, s, tickers)
call cl%max_sharpe()
perf = cl%portfolio_performance(verbose=.true.)
call plot_efficient_frontier(cl, 'cla_frontier', show_tickers=.true.)

write (*, '(/,a)') '--- other risk measures (on the dates when all assets have prices)'
call drop_any_nan_rows(prices, pa)
mua = mean_historical_return(pa)
ra = returns_from_prices(pa)
es = efficient_semivariance(mua, ra, tickers=tickers)
call es%efficient_return(0.2_dp)
perf = es%portfolio_performance(verbose=.true.)
ecv = efficient_cvar(mua, ra, tickers=tickers)
call ecv%min_cvar()
perf = ecv%portfolio_performance(verbose=.true.)
ecd = efficient_cdar(mua, ra, tickers=tickers)
call ecd%efficient_return(0.3_dp)
perf = ecd%portfolio_performance(verbose=.true.)

write (*, '(/,a)') '--- plots: gnuplot scripts written (run "gnuplot <name>.gp")'
ef = efficient_frontier(mu, s, tickers)
call plot_efficient_frontier(ef, 'ef_frontier', points=50)
call plot_covariance(s, tickers, 'correlation', plot_correlation=.true.)
call plot_weights(h%weights, tickers, 'hrp_weights')
write (*, '(a)') 'hrp_dendrogram.gp cla_frontier.gp ef_frontier.gp correlation.gp hrp_weights.gp'

contains

real(kind=dp) function element11(a)
real(kind=dp), intent(in) :: a(:, :)
element11 = a(1, 1)
end function element11

end program xexamples
