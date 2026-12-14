!> EfficientSemivariance, EfficientCVaR and EfficientCDaR against PyPortfolioOpt
program test_alt_frontiers
use pfo_kinds, only: dp, set_warnings
use pfo_io, only: label_len
use pfo_expected_returns, only: mean_historical_return, returns_from_prices
use pfo_stats, only: drop_any_nan_rows
use pfo_efficient_semivariance
use pfo_efficient_cvar
use pfo_efficient_cdar
use pfo_test_utils
implicit none
character(len=label_len), allocatable :: dates(:), tickers(:)
real(kind=dp), allocatable :: prices(:, :), pa(:, :), mua(:), ra(:, :)
type(efficient_semivariance) :: es
type(efficient_cvar) :: ec
type(efficient_cdar) :: ed
real(kind=dp) :: perf(3)
integer :: st
integer(kind=8) :: t0, t1, rate
real(kind=dp), parameter :: wtol = 1.0e-4_dp

call set_warnings(.false.)
call system_clock(t0)
call load_reference()
call load_stock_data(dates, tickers, prices)
call drop_any_nan_rows(prices, pa)
call check('dfa_shape', real(shape(pa), dp))
mua = mean_historical_return(pa)
call check('mua', mua, 1.0e-12_dp, 1.0e-12_dp)
ra = returns_from_prices(pa)

es = efficient_semivariance(mua, ra, tickers=tickers)
call es%min_semivariance()
call record_es('es_min')
es = efficient_semivariance(mua, ra, tickers=tickers, lower=-1.0_dp, upper=1.0_dp)
call es%min_semivariance()
call record_es('es_min_short')
es = efficient_semivariance(mua, ra, tickers=tickers)
call es%max_quadratic_utility(1.0_dp)
call record_es('es_mqu')
es = efficient_semivariance(mua, ra, tickers=tickers)
call es%efficient_risk(0.2_dp)
call record_es('es_risk')
es = efficient_semivariance(mua, ra, tickers=tickers)
call es%efficient_return(0.3_dp)
call record_es('es_return')
es = efficient_semivariance(mua, ra, tickers=tickers, lower=-1.0_dp, upper=1.0_dp)
call es%efficient_return(0.3_dp, market_neutral=.true.)
call record_es('es_return_mn')
es = efficient_semivariance(mua, ra, benchmark=0.0001_dp, tickers=tickers)
call es%min_semivariance()
call record_es('es_min_b')
call es%min_volatility(stat=st)
call check_true('semivariance min_volatility not implemented', st /= 0)
call es%efficient_return(10.0_dp, stat=st)
call check_true('semivariance efficient_return too high', st /= 0)

ec = efficient_cvar(mua, ra, tickers=tickers)
call ec%min_cvar()
call record_risk('ecvar_min', ec%weights, ec%portfolio_performance())
ec = efficient_cvar(mua, ra, beta=0.9_dp, tickers=tickers, lower=-1.0_dp, upper=1.0_dp)
call ec%min_cvar()
call record_risk('ecvar_min_short', ec%weights, ec%portfolio_performance())
ec = efficient_cvar(mua, ra, tickers=tickers)
call ec%efficient_return(0.3_dp)
call record_risk('ecvar_return', ec%weights, ec%portfolio_performance())
ec = efficient_cvar(mua, ra, tickers=tickers)
call ec%efficient_risk(0.04_dp)
! PyPortfolioOpt reports the value of the LP's CVaR expression (0.0398, with slack
! in alpha and u); here the CVaR of the portfolio is computed exactly (0.0385)
perf = ec%portfolio_performance()
call check('ecvar_risk_w', ec%weights, wtol)
call check('ecvar_risk return', perf(1:1), wtol, expected=[ref1('ecvar_risk_perf')])
call check_true('ecvar_risk CVaR within the target', perf(2) <= 0.04_dp + 1.0e-9_dp)
ec = efficient_cvar(mua, ra, tickers=tickers, lower=-1.0_dp, upper=1.0_dp)
call ec%efficient_risk(0.04_dp, market_neutral=.true.)
call record_risk('ecvar_risk_mn', ec%weights, ec%portfolio_performance())
call ec%max_sharpe(stat=st)
call check_true('cvar max_sharpe not implemented', st /= 0)

ed = efficient_cdar(mua, ra, tickers=tickers)
call ed%min_cdar()
call record_risk('ecdar_min', ed%weights, ed%portfolio_performance())
ed = efficient_cdar(mua, ra, tickers=tickers)
call ed%efficient_return(0.3_dp)
call record_risk('ecdar_return', ed%weights, ed%portfolio_performance())
ed = efficient_cdar(mua, ra, tickers=tickers)
call ed%efficient_risk(0.12_dp)
call record_risk('ecdar_risk', ed%weights, ed%portfolio_performance())
ed = efficient_cdar(mua, ra, beta=0.9_dp, tickers=tickers, lower=-1.0_dp, upper=1.0_dp)
call ed%min_cdar()
call record_risk('ecdar_min_short', ed%weights, ed%portfolio_performance())
call finish_tests()

contains

subroutine record_es(name)
! cvxpy solves these quadratic programs with OSQP, to about 1e-4: the weights are
! not well determined (the semivariance is flat around the optimum), so the
! objectives are compared instead: the semideviation must not be higher, or the
! return not lower, than PyPortfolioOpt's
character(len=*), intent(in) :: name
real(kind=dp), allocatable :: r(:)
call lap(name)
r = ref(name//'_perf')
perf = es%portfolio_performance()
call check(name//'_w (loose)', es%weights, 2.0e-2_dp, expected=ref(name//'_w'))
call check_true(name//' semideviation not above PyPortfolioOpt''s', perf(2) <= r(2)*(1 + 1.0e-6_dp) &
   .or. perf(1) >= r(1) - 1.0e-6_dp)
call check(name//'_perf', perf(1:2), 2.0e-3_dp, expected=r(1:2))
end subroutine record_es

subroutine record_risk(name, w, p)
character(len=*), intent(in) :: name
real(kind=dp), intent(in) :: w(:), p(3)
call lap(name)
call check(name//'_w', w, wtol)
call check(name//'_perf', p(1:2), wtol, 1.0e-4_dp)
end subroutine record_risk

real(kind=dp) function ref1(name)
character(len=*), intent(in) :: name
real(kind=dp), allocatable :: r(:)
r = ref(name)
ref1 = r(1)
end function ref1

subroutine lap(name)
character(len=*), intent(in) :: name
call system_clock(t1, rate)
write (*, '(a,f8.2,a)') 'time '//name//': ', real(t1 - t0)/rate, ' s'
t0 = t1
end subroutine lap

end program test_alt_frontiers
