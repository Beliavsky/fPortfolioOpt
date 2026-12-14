!> EfficientFrontier against PyPortfolioOpt (cvxpy)
module ef_test_objectives
use pfo_kinds, only: dp
use pfo_base, only: custom_objective
use pfo_objective_functions, only: ex_ante_tracking_error, ex_post_tracking_error
implicit none

!> w'Sw - k sum(log w)
type, extends(custom_objective) :: log_barrier
   real(kind=dp), allocatable :: cov(:, :)
   real(kind=dp) :: k = 0.1_dp
contains
   procedure :: value => log_barrier_value
   procedure :: gradient => log_barrier_gradient
end type log_barrier

!> 0.5 k w'Sw - w'mu
type, extends(custom_objective) :: kelly
   real(kind=dp), allocatable :: cov(:, :), mu(:)
   real(kind=dp) :: k = 3.0_dp
contains
   procedure :: value => kelly_value
end type kelly

!> deviation risk parity (nonconvex)
type, extends(custom_objective) :: risk_parity
   real(kind=dp), allocatable :: cov(:, :)
contains
   procedure :: value => risk_parity_value
end type risk_parity

!> minus the Sharpe ratio (nonconvex)
type, extends(custom_objective) :: neg_sharpe
   real(kind=dp), allocatable :: cov(:, :), mu(:)
contains
   procedure :: value => neg_sharpe_value
end type neg_sharpe

type, extends(custom_objective) :: te_ex_ante
   real(kind=dp), allocatable :: cov(:, :), bench(:)
contains
   procedure :: value => te_ex_ante_value
end type te_ex_ante

type, extends(custom_objective) :: te_ex_post
   real(kind=dp), allocatable :: r(:, :), b(:)
contains
   procedure :: value => te_ex_post_value
end type te_ex_post

contains

function log_barrier_value(self, w) result(f)
class(log_barrier), intent(inout) :: self
real(kind=dp), intent(in) :: w(:)
real(kind=dp) :: f
f = dot_product(w, matmul(self%cov, w)) - self%k*sum(log(max(w, 1.0e-300_dp)))
end function log_barrier_value

function log_barrier_gradient(self, w) result(g)
class(log_barrier), intent(inout) :: self
real(kind=dp), intent(in) :: w(:)
real(kind=dp) :: g(size(w))
g = 2.0_dp*matmul(self%cov, w) - self%k/max(w, 1.0e-300_dp)
end function log_barrier_gradient

function kelly_value(self, w) result(f)
class(kelly), intent(inout) :: self
real(kind=dp), intent(in) :: w(:)
real(kind=dp) :: f
f = 0.5_dp*self%k*dot_product(w, matmul(self%cov, w)) - dot_product(w, self%mu)
end function kelly_value

function risk_parity_value(self, w) result(f)
class(risk_parity), intent(inout) :: self
real(kind=dp), intent(in) :: w(:)
real(kind=dp) :: f, rc(size(w))
integer :: i
rc = w*matmul(self%cov, w)
f = 0.0_dp
do i = 1, size(w)
   f = f + sum((rc - rc(i))**2)
end do
end function risk_parity_value

function neg_sharpe_value(self, w) result(f)
class(neg_sharpe), intent(inout) :: self
real(kind=dp), intent(in) :: w(:)
real(kind=dp) :: f
f = -dot_product(w, self%mu)/sqrt(dot_product(w, matmul(self%cov, w)))
end function neg_sharpe_value

function te_ex_ante_value(self, w) result(f)
class(te_ex_ante), intent(inout) :: self
real(kind=dp), intent(in) :: w(:)
real(kind=dp) :: f
f = ex_ante_tracking_error(w, self%cov, self%bench)
end function te_ex_ante_value

function te_ex_post_value(self, w) result(f)
class(te_ex_post), intent(inout) :: self
real(kind=dp), intent(in) :: w(:)
real(kind=dp) :: f
f = ex_post_tracking_error(w, self%r, self%b)
end function te_ex_post_value

end module ef_test_objectives

program test_efficient_frontier
use pfo_kinds, only: dp, set_warnings
use pfo_io, only: label_len
use pfo_expected_returns, only: mean_historical_return, returns_from_prices
use pfo_risk_models, only: sample_cov, semicovariance, exp_cov, covariance_shrinkage
use pfo_stats, only: drop_any_nan_rows
use pfo_efficient_frontier
use pfo_objective_functions
use pfo_test_utils
use ef_test_objectives
implicit none
character(len=label_len), allocatable :: dates(:), tickers(:)
character(len=label_len) :: sectors(20)
real(kind=dp), allocatable :: prices(:, :), mu(:), s(:, :), w_prev(:), a(:), r(:, :), hist(:, :)
real(kind=dp) :: perf(3), mr
type(efficient_frontier) :: ef
type(covariance_shrinkage) :: cs
type(log_barrier) :: lb
type(kelly) :: kel
type(risk_parity) :: rp
type(neg_sharpe) :: ns
type(te_ex_ante) :: tea
type(te_ex_post) :: tep
integer :: st, n, i, t
real(kind=dp), parameter :: wtol = 1.0e-4_dp, ptol = 1.0e-4_dp

call set_warnings(.false.)
call load_reference()
call load_stock_data(dates, tickers, prices)
n = size(prices, 2)
mu = mean_historical_return(prices)
s = sample_cov(prices)
sectors = [character(len=label_len) :: 'tech', 'tech', 'tech', 'tech', 'tech', 'utility', 'tech', &
   'retail', 'fig', 'auto', 'auto', 'airline', 'retail', 'energy', 'energy', 'retail', 'fig', &
   'pharma', 'fig', 'retail']
! sectors are in ticker order: GOOG AAPL FB BABA AMZN GE AMD WMT BAC GM T UAA SHLD XOM RRC BBY MA PFE JPM SBUX

ef = efficient_frontier(mu, s, tickers)
call ef%min_volatility()
call record('ef_minvol')
ef = efficient_frontier(mu, s, tickers, lower=-1.0_dp, upper=1.0_dp)
call ef%min_volatility()
call record('ef_minvol_short')
ef = efficient_frontier(mu, s, tickers)
call ef%add_l2_reg(1.0_dp)
call ef%min_volatility()
call record('ef_minvol_l2')
w_prev = [(1.0_dp/20, i=1, 20)]
ef = efficient_frontier(mu, s, tickers)
call ef%add_transaction_cost(w_prev, 0.01_dp)
call ef%min_volatility()
call record('ef_minvol_tc')
ef = efficient_frontier(mu, s, tickers)
call ef%add_transaction_cost(w_prev, 0.001_dp)
call ef%add_l2_reg(0.05_dp)
call ef%min_volatility()
call record('ef_minvol_tc_l2')
ef = efficient_frontier(mu, s, tickers)
call add_sectors(ef)
call ef%min_volatility()
call record('ef_minvol_sector')
ef = efficient_frontier(mu, s, tickers)
a = unit(1); call ef%add_constraint(a, lo=0.2_dp)
a = unit(3); call ef%add_constraint(a, lo=0.15_dp, hi=0.15_dp)
a = unit(4) + unit(5); call ef%add_constraint(a, hi=0.10_dp)
call ef%min_volatility()
call record('ef_minvol_custom_cons')

ef = efficient_frontier(mu, s, tickers)
call ef%max_sharpe(0.02_dp)
call record('ef_maxsharpe', 0.02_dp)
ef = efficient_frontier(mu, s, tickers, lower=-1.0_dp, upper=1.0_dp)
call ef%max_sharpe(0.02_dp)
call record('ef_maxsharpe_short', 0.02_dp)
ef = efficient_frontier(mu, s, tickers)
call ef%add_l2_reg(1.0_dp)
call ef%max_sharpe()
call record('ef_maxsharpe_l2', 0.0_dp)
ef = efficient_frontier(mu, s, tickers, lower=0.01_dp, upper=0.13_dp)
call ef%max_sharpe()
call record('ef_maxsharpe_bounds', 0.0_dp)
ef = efficient_frontier(mu, s, tickers)
call add_sectors(ef)
call ef%max_sharpe()
call record('ef_maxsharpe_sector', 0.0_dp)
ef = efficient_frontier(mu, s, tickers)
a = unit(2) - 2*unit(1); call ef%add_constraint(a, lo=0.0_dp, hi=0.0_dp)
call ef%max_sharpe()
call record('ef_maxsharpe_pair', 0.0_dp)

ef = efficient_frontier(mu, s, tickers)
call ef%max_quadratic_utility(2.0_dp)
call record('ef_mqu')
ef = efficient_frontier(mu, s, tickers, lower=-1.0_dp, upper=1.0_dp)
call ef%max_quadratic_utility()
call record('ef_mqu_short')
ef = efficient_frontier(mu, s, tickers, lower=-1.0_dp, upper=1.0_dp)
call ef%max_quadratic_utility(market_neutral=.true.)
call record('ef_mqu_mn')
ef = efficient_frontier(mu, s, tickers)
call ef%add_l2_reg(2.0_dp)
call ef%max_quadratic_utility(5.0_dp)
call record('ef_mqu_l2')
ef = efficient_frontier(mu, s, tickers)
call ef%max_quadratic_utility(-1.0_dp, stat=st)
call check_true('max_quadratic_utility negative risk aversion', st /= 0)

ef = efficient_frontier(mu, s, tickers)
call ef%efficient_risk(0.19_dp)
call record('ef_risk')
ef = efficient_frontier(mu, s, tickers)
call ef%efficient_risk(1.0_dp)
call record('ef_risk_limit')
ef = efficient_frontier(mu, s, tickers, lower=-1.0_dp, upper=1.0_dp)
call ef%efficient_risk(0.19_dp)
call record('ef_risk_short')
ef = efficient_frontier(mu, s, tickers)
call ef%add_l2_reg(1.0_dp)
call ef%efficient_risk(0.19_dp)
call record('ef_risk_l2')
ef = efficient_frontier(mu, s, tickers, lower=-1.0_dp, upper=1.0_dp)
call ef%efficient_risk(0.21_dp, market_neutral=.true.)
call record('ef_risk_mn')
ef = efficient_frontier(mu, s, tickers)
call add_sectors(ef)
call ef%efficient_risk(0.19_dp)
call record('ef_risk_sector')
ef = efficient_frontier(mu, s, tickers)
call ef%efficient_risk(0.01_dp, stat=st)
call check_true('efficient_risk below the minimum volatility', st /= 0)

ef = efficient_frontier(mu, s, tickers)
call ef%efficient_return(0.25_dp)
call record('ef_return')
ef = efficient_frontier(mu, s, tickers, lower=-1.0_dp, upper=1.0_dp)
call ef%efficient_return(0.25_dp)
call record('ef_return_short')
ef = efficient_frontier(mu, s, tickers, lower=-1.0_dp, upper=1.0_dp)
call ef%efficient_return(0.25_dp, market_neutral=.true.)
call record('ef_return_mn')
ef = efficient_frontier(mu, s, tickers)
call ef%add_l2_reg(1.0_dp)
call ef%efficient_return(0.25_dp)
call record('ef_return_l2')
ef = efficient_frontier(mu, s, tickers)
call ef%efficient_return(2.0_dp, stat=st)
call check_true('efficient_return above the maximum return', st /= 0)
ef = efficient_frontier(mu, s, tickers)
mr = ef%max_return()
call check('ef_max_return', [mr], 1.0e-6_dp, 1.0e-6_dp)
ef = efficient_frontier(cov_matrix=s, tickers=tickers)
call ef%min_volatility()
call check('ef_minvol_norets_w', ef%weights, wtol)

ef = efficient_frontier(mu, semicovariance(prices), tickers)
call ef%max_sharpe()
call record('ef_maxsharpe_semicov', 0.0_dp)
call cs%init(prices)
ef = efficient_frontier(mu, cs%ledoit_wolf(), tickers)
call ef%add_l2_reg()
call ef%min_volatility()
call record('ef_minvol_lw_l2')
ef = efficient_frontier(mu, exp_cov(prices), tickers)
call ef%max_sharpe()
call record('ef_maxsharpe_expcov', 0.0_dp)

! custom objectives
tea%cov = s
tea%bench = w_prev
ef = efficient_frontier(mu, s, tickers)
call ef%convex_objective(tea)
call record('ef_te_exante')
call drop_any_nan_rows(returns_from_prices(prices), r)
t = size(r, 1)
hist = r(t - 499:t, :)
tep%r = hist
tep%b = sum(hist, dim=2)/n*1.1_dp
ef = efficient_frontier(mu, s, tickers)
call ef%convex_objective(tep)
call record('ef_te_expost', tol=1.0e-3_dp)
! the same tracking errors as quadratic additional objectives of min_volatility-like QPs
ef = efficient_frontier(mu, s*0.0_dp, tickers)
call ef%add_ex_ante_tracking_error(s, w_prev)
call ef%min_volatility()
call check('ef_te_exante_w (QP)', ef%weights, wtol, expected=ref('ef_te_exante_w'))
lb%cov = s
ef = efficient_frontier(mu, s, tickers)
call ef%convex_objective(lb)
call record('ef_logbarrier')
kel%cov = s
kel%mu = mu
ef = efficient_frontier(mu, s, tickers)
call ef%convex_objective(kel)
call record('ef_kelly')
rp%cov = s
ef = efficient_frontier(mu, s, tickers)
call ef%nonconvex_objective(rp)
! scipy's SLSQP stops early (ftol 1e-6): compare the objective, which must be lower
call check_true('ef_drp objective not above scipy''s', &
   rp%value(ef%weights) <= rp%value(ref('ef_drp_w')) .and. abs(sum(ef%weights) - 1) < 1.0e-9_dp)
call check('ef_drp_w (loose)', ef%weights, 5.0e-3_dp, expected=ref('ef_drp_w'))
ns%cov = s
ns%mu = mu
ef = efficient_frontier(mu, s, tickers)
call ef%nonconvex_objective(ns)
call record('ef_nc_sharpe', tol=2.0e-3_dp)

call finish_tests()

contains

function unit(i) result(e)
integer, intent(in) :: i
real(kind=dp) :: e(20)
e = 0.0_dp
e(i) = 1.0_dp
end function unit

subroutine add_sectors(opt)
type(efficient_frontier), intent(inout) :: opt
call opt%add_sector_constraints(sectors, &
   [character(len=label_len) :: 'utility', 'fig', 'airline'], [0.01_dp, 0.02_dp, 0.01_dp], &
   [character(len=label_len) :: 'tech', 'utility', 'retail', 'fig', 'airline', 'energy'], &
   [0.2_dp, 0.1_dp, 0.2_dp, 0.4_dp, 0.05_dp, 0.2_dp])
end subroutine add_sectors

subroutine record(name, rf, tol)
character(len=*), intent(in) :: name
real(kind=dp), intent(in), optional :: rf, tol
real(kind=dp) :: wt
wt = wtol
if (present(tol)) wt = tol
call check(name//'_w', ef%weights, wt)
perf = ef%portfolio_performance(risk_free_rate=rf)
call check(name//'_perf', perf, wt, ptol)
end subroutine record

end program test_efficient_frontier
