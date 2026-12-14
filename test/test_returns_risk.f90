!> expected returns and risk models against PyPortfolioOpt
program test_returns_risk
use pfo_kinds, only: dp, set_warnings, is_nan
use pfo_io, only: label_len
use pfo_expected_returns
use pfo_risk_models
use pfo_test_utils
implicit none
character(len=label_len), allocatable :: dates(:), tickers(:)
real(kind=dp), allocatable :: prices(:, :), r(:, :), spy(:), bad(:, :), p(:, :), c(:, :)
type(covariance_shrinkage) :: cs
integer :: n, st
real(kind=dp), parameter :: tol = 1.0e-10_dp

call set_warnings(.false.)
call load_reference()
call load_stock_data(dates, tickers, prices)
n = size(prices, 2)
call check_true('20 tickers', n == 20 .and. tickers(1) == 'GOOG' .and. tickers(20) == 'SBUX')

r = returns_from_prices(prices)
call check('returns_shape', real(shape(r), dp))
call check('returns_first_row', r(1, :), tol)
call check('returns_last_row', r(size(r, 1), :), tol)
call check('mhr', mean_historical_return(prices), tol, tol)
call check('mhr_arith', mean_historical_return(prices, compounding=.false.), tol, tol)
call check('mhr_log', mean_historical_return(prices, log_returns=.true.), tol, tol)
call check('mhr_weekly', mean_historical_return(prices, frequency=52), tol, tol)
call check('ema', ema_historical_return(prices), tol, tol)
call check('ema_span100_arith', ema_historical_return(prices, span=100, compounding=.false.), &
   tol, tol)
call check('capm', capm_return(prices), tol, tol)
call check('capm_arith', capm_return(prices, compounding=.false.), tol, tol)
call load_spy_aligned(dates, spy)
call check('capm_spy', capm_return(prices, market_prices=spy, risk_free_rate=0.02_dp), tol, tol)
call check('capm_spy_arith', capm_return(prices, market_prices=spy, risk_free_rate=0.02_dp, &
   compounding=.false.), tol, tol)
call check('return_model mean', return_model(prices, 'mean_historical_return'), tol, tol, &
   ref('mhr'))
call check('return_model capm', return_model(prices, 'capm_return'), tol, tol, ref('capm'))
call check('return_model ema', return_model(prices, 'ema_historical_return'), tol, tol, ref('ema'))
p = prices_from_returns(drop_nan_rows(r))
call check('prices_from_returns_last', p(size(p, 1), :), tol, 1.0e-9_dp)

call check('sample_cov', reshape(sample_cov(prices), [n*n]), tol, tol)
call check('sample_cov_log', reshape(sample_cov(prices, log_returns=.true.), [n*n]), tol, tol)
call check('semicov', reshape(semicovariance(prices), [n*n]), tol, tol)
call check('semicov_b0', reshape(semicovariance(prices, benchmark=0.0_dp), [n*n]), tol, tol)
call check('exp_cov', reshape(exp_cov(prices), [n*n]), tol, tol)
call check('exp_cov_span60', reshape(exp_cov(prices, span=60), [n*n]), tol, tol)
call cs%init(prices)
call check('shrunk_02', reshape(cs%shrunk_covariance(0.2_dp), [n*n]), tol, tol)
call check('lw_cv', reshape(cs%ledoit_wolf(), [n*n]), tol, tol)
call check('lw_cv_delta', [cs%delta], tol, tol)
call check('lw_sf', reshape(cs%ledoit_wolf('single_factor'), [n*n]), tol, tol)
call check('lw_sf_delta', [cs%delta], tol, tol)
call check('lw_cc', reshape(cs%ledoit_wolf('constant_correlation'), [n*n]), tol, tol)
call check('lw_cc_delta', [cs%delta], tol, tol)
call check('oas', reshape(cs%oracle_approximating(), [n*n]), tol, tol)
call check('oas_delta', [cs%delta], tol, tol)
call check('risk_matrix lw', reshape(risk_matrix(prices, 'ledoit_wolf_single_factor'), [n*n]), &
   tol, tol, ref('lw_sf'))
call check('risk_matrix oas', reshape(risk_matrix(prices, 'oracle_approximating'), [n*n]), &
   tol, tol, ref('oas'))
c = risk_matrix(prices, 'no_such_model', stat=st)
call check_true('risk_matrix unknown method', st /= 0)
call check('corr', reshape(cov_to_corr(sample_cov(prices)), [n*n]), tol, tol)
c = sample_cov(prices)
call check('corr_to_cov', reshape(corr_to_cov(cov_to_corr(c), sqrt([(c(st, st), st=1, n)])), &
   [n*n]), tol, tol, reshape(c, [n*n]))
bad = ref_matrix('bad_matrix', 3)
call check('fix_spectral', reshape(transpose(fix_nonpositive_semidefinite(bad, 'spectral')), &
   [9]), tol, tol)
call check('fix_diag', reshape(transpose(fix_nonpositive_semidefinite(bad, 'diag')), [9]), &
   tol, tol)
c = min_cov_determinant(prices, random_state=1)
call check_true('min_cov_determinant symmetric and finite', &
   all(abs(c - transpose(c)) < 1.0e-12_dp) .and. .not. any(is_nan(c)))
call check_true('min_cov_determinant positive variances', all([(c(st, st), st=1, n)] > 0))
call finish_tests()

contains

function drop_nan_rows(x) result(y)
use pfo_stats, only: drop_any_nan_rows
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable :: y(:, :)
call drop_any_nan_rows(x, y)
end function drop_nan_rows

end program test_returns_risk
