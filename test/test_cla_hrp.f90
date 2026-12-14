!> CLA and HRPOpt against PyPortfolioOpt
program test_cla_hrp
use pfo_kinds, only: dp, set_warnings
use pfo_io, only: label_len, read_csv_table
use pfo_expected_returns, only: mean_historical_return, returns_from_prices
use pfo_risk_models, only: sample_cov
use pfo_cla
use pfo_efficient_frontier, only: efficient_frontier
use pfo_hierarchical_portfolio
use pfo_test_utils
implicit none
character(len=label_len), allocatable :: dates(:), tickers(:), rl(:), cl(:)
character(len=*), parameter :: methods(6) = [character(len=8) :: 'complete', 'average', 'ward', &
   'weighted', 'centroid', 'median']
real(kind=dp), allocatable :: prices(:, :), mu(:), s(:, :), r(:, :), big(:, :)
type(cla) :: c
type(hrp_opt) :: h
real(kind=dp) :: perf(3)
integer :: k, st

call set_warnings(.false.)
call load_reference()
call load_stock_data(dates, tickers, prices)
mu = mean_historical_return(prices)
s = sample_cov(prices)

c = cla(mu, s, tickers)
call c%max_sharpe()
call check('cla_maxsharpe_w', c%weights, 1.0e-7_dp) ! golden section search
perf = c%portfolio_performance()
call check('cla_maxsharpe_perf', perf, 1.0e-7_dp, 1.0e-7_dp)
c = cla(mu, s, tickers)
call c%min_volatility()
call check('cla_minvol_w', c%weights, 1.0e-10_dp)
call check('cla_minvol_perf', c%portfolio_performance(), 1.0e-10_dp, 1.0e-10_dp)
call check('cla_nturning', [real(c%ntp, dp)])
call c%efficient_frontier(100)
! PyPortfolioOpt's turning points include a duplicate and miss one (see pfo_cla), so
! its interpolated frontier differs: check instead that every point of this one is
! on the efficient frontier, against EfficientFrontier.efficient_return
call check_true('cla frontier has points', size(c%frontier_mu) > 50)
call check('cla frontier = efficient_return volatilities', c%frontier_sigma, 1.0e-7_dp, &
   expected=ef_sigma(c%frontier_mu))
c = cla(mu, s, tickers, lower=-1.0_dp, upper=1.0_dp)
call c%max_sharpe()
call check('cla_maxsharpe_short_w', c%weights, 1.0e-7_dp)
call check('cla_maxsharpe_short_perf', c%portfolio_performance(), 1.0e-7_dp, 1.0e-7_dp)
c = cla(mu, s, tickers, lower=0.01_dp, upper=0.13_dp)
call c%min_volatility()
call check('cla_minvol_bounds_w', c%weights, 1.0e-10_dp)
call check('cla_minvol_bounds_perf', c%portfolio_performance(), 1.0e-10_dp, 1.0e-10_dp)

r = returns_from_prices(prices)
h = hrp_opt(returns=r, tickers=tickers)
call h%optimize()
call check('hrp_w', h%weights, 1.0e-10_dp)
call check('hrp_perf', h%portfolio_performance(), 1.0e-10_dp, 1.0e-10_dp)
call check('hrp_order', real(quasi_diagonal_order(h%clusters), dp))
call check('hrp_linkage', reshape(transpose(h%clusters), [size(h%clusters)]), 1.0e-12_dp)
do k = 1, size(methods)
   h = hrp_opt(returns=r, tickers=tickers)
   call h%optimize(trim(methods(k)))
   call check('hrp_'//trim(methods(k))//'_w', h%weights, 1.0e-10_dp)
end do
call h%optimize('no_such_method', stat=st)
call check_true('hrp unknown linkage method', st /= 0)
call read_csv_table('data/cov_matrix.csv', rl, cl, big)
h = hrp_opt(cov_matrix=big, tickers=cl)
call h%optimize()
call check('hrp_cov_w', h%weights, 1.0e-10_dp)
perf = h%portfolio_performance()
call check('hrp_cov_perf', perf(2:2), 1.0e-10_dp)
call finish_tests()
contains

function ef_sigma(targets) result(sig)
real(kind=dp), intent(in) :: targets(:)
real(kind=dp) :: sig(size(targets))
type(efficient_frontier) :: ef
real(kind=dp) :: p(3)
integer :: i
do i = 1, size(targets)
   ef = efficient_frontier(mu, s, tickers)
   if (i == size(targets) .or. targets(i) >= maxval(mu) - 1.0e-12_dp) then
      call ef%efficient_return(min(targets(i), maxval(mu)) - 1.0e-12_dp)
   else
      call ef%efficient_return(targets(i))
   end if
   p = ef%portfolio_performance()
   sig(i) = p(2)
end do
end function ef_sigma

end program test_cla_hrp
