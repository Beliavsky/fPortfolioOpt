!> base optimizer, objective functions, I/O and plotting helpers
program test_base
use portfolioopt
use pfo_test_utils
implicit none
character(len=label_len), allocatable :: dates(:), tickers(:)
real(kind=dp), allocatable :: prices(:, :), mu(:), s(:, :), w(:), mus(:), sigmas(:), seg(:, :)
type(efficient_frontier) :: ef
type(cla) :: c
type(hrp_opt) :: h
real(kind=dp) :: x(4), cov4(4, 4), perf(3)
character(len=200) :: line
integer :: st, u, i

call set_warnings(.false.)
call load_reference()
call load_stock_data(dates, tickers, prices)
mu = mean_historical_return(prices)
s = sample_cov(prices)

! clean_weights: cutoff then rounding (half to even, as numpy)
ef = efficient_frontier(mu, s, tickers)
call ef%set_weights([0.123456789_dp, 0.00009_dp, -0.00005_dp, 0.876_dp, (0.0_dp, i=5, 20)])
w = ef%clean_weights()
call check('clean_weights', w(1:4), 0.0_dp, expected=[0.12346_dp, 0.0_dp, 0.0_dp, 0.876_dp])
w = ef%clean_weights(cutoff=1.0e-5_dp, rounding=2)
call check('clean_weights cutoff 1e-5 rounding 2', w(1:4), 0.0_dp, &
   expected=[0.12_dp, 0.0_dp, 0.0_dp, 0.88_dp])
w = ef%clean_weights(rounding=0)
call check('clean_weights no rounding', w(1:4), 0.0_dp, &
   expected=[0.123456789_dp, 0.0_dp, 0.0_dp, 0.876_dp])
call check('round half even', [round_half_even_(0.125_dp, 2), round_half_even_(0.135_dp, 2)], &
   1.0e-15_dp, expected=[0.12_dp, 0.14_dp])
call check('weight by ticker', [ef%weight('GOOG'), ef%weight('FB')], 0.0_dp, &
   expected=[0.123456789_dp, -0.00005_dp])

! save_weights_to_file
call ef%save_weights_to_file('test_weights.csv')
open (newunit=u, file='test_weights.csv', status='old')
read (u, '(a)') line
close (u, status='delete')
call check_true('weights csv first line', trim(line) == 'GOOG,0.12346')
call ef%save_weights_to_file('test_weights.json')
open (newunit=u, file='test_weights.json', status='old')
read (u, '(a)') line
close (u, status='delete')
call check_true('weights json', line(1:31) == '{"GOOG": 0.12346, "AAPL": 0.0, ')
call ef%save_weights_to_file('test_weights.txt')
open (newunit=u, file='test_weights.txt', status='old')
read (u, '(a)') line
close (u, status='delete')
call check_true('weights txt', line(1:31) == "{'GOOG': 0.12346, 'AAPL': 0.0, ")
call ef%save_weights_to_file('test_weights.xml', stat=st)
call check_true('weights file unknown extension', st /= 0)

! bounds
ef = efficient_frontier(mu, s, tickers, lower_bounds=[(0.02_dp, i=1, 20)], &
   upper_bounds=[(0.1_dp, i=1, 20)])
call ef%min_volatility()
call check_true('per-asset bounds respected', all(ef%weights >= 0.02_dp - 1.0e-9_dp) .and. &
   all(ef%weights <= 0.1_dp + 1.0e-9_dp) .and. abs(sum(ef%weights) - 1) < 1.0e-9_dp)
ef = efficient_frontier(mu, s, tickers, lower=0.06_dp)
call ef%min_volatility(stat=st)
call check_true('infeasible bounds give an error', st /= 0)
ef = efficient_frontier(mu, s, tickers)
call ef%max_quadratic_utility(market_neutral=.true.)
call check_true('market neutral amends the bounds', abs(sum(ef%weights)) < 1.0e-9_dp .and. &
   any(ef%weights < 0.0_dp))

! objective functions, small example of the Python tests
x = [0.3_dp, 0.2_dp, 0.4_dp, 0.1_dp]
cov4 = reshape([0.04_dp, 0.01_dp, 0.0_dp, 0.0_dp, 0.01_dp, 0.09_dp, 0.0_dp, 0.0_dp, &
   0.0_dp, 0.0_dp, 0.0225_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.01_dp], [4, 4])
call check('portfolio_variance', [portfolio_variance(x, cov4)], 1.0e-15_dp, &
   expected=[0.3_dp**2*0.04_dp + 2*0.3_dp*0.2_dp*0.01_dp + 0.2_dp**2*0.09_dp + &
   0.4_dp**2*0.0225_dp + 0.1_dp**2*0.01_dp])
call check('portfolio_return', [portfolio_return(x, [0.1_dp, 0.2_dp, 0.05_dp, 0.0_dp])], &
   1.0e-15_dp, expected=[-0.09_dp])
call check('l2_reg', [l2_reg(x, 2.0_dp)], 1.0e-15_dp, expected=[0.6_dp])
call check('transaction_cost', [transaction_cost(x, [0.25_dp, 0.25_dp, 0.25_dp, 0.25_dp], &
   0.01_dp)], 1.0e-15_dp, expected=[0.004_dp])
call check('ex_ante_tracking_error', [ex_ante_tracking_error(x, cov4, x)], 1.0e-15_dp, &
   expected=[0.0_dp])
perf = portfolio_performance(x, [0.1_dp, 0.2_dp, 0.05_dp, 0.0_dp], cov4, risk_free_rate=0.02_dp)
call check('portfolio_performance', perf, 1.0e-15_dp, expected=[0.09_dp, &
   sqrt(portfolio_variance(x, cov4)), (0.09_dp - 0.02_dp)/sqrt(portfolio_variance(x, cov4))])

! efficient frontier curve: the CLA frontier gives the same volatilities
ef = efficient_frontier(mu, s, tickers)
call efficient_frontier_curve(ef, mus, sigmas, points=20)
call check_true('frontier curve has 20 points', size(mus) == 20)
call check_true('frontier curve increasing', all(sigmas(2:) >= sigmas(:19) - 1.0e-12_dp) .and. &
   all(mus(2:) > mus(:19)))
c = cla(mu, s, tickers)
call c%min_volatility()
perf = c%portfolio_performance()
call check('frontier starts at the minimum volatility', [sigmas(1)], 1.0e-8_dp, &
   expected=[perf(2)])
call plot_efficient_frontier(ef, 'test_plot_ef', points=5)
call check_true('plot script written', file_exists('test_plot_ef.gp') .and. &
   file_exists('test_plot_ef_frontier.dat'))
call delete_files([character(len=32) :: 'test_plot_ef.gp', 'test_plot_ef_frontier.dat ', &
   'test_plot_ef_assets.dat   '])
call plot_efficient_frontier(c, 'test_plot_cla')
call delete_files([character(len=32) :: 'test_plot_cla.gp', 'test_plot_cla_frontier.dat', &
   'test_plot_cla_assets.dat  '])
call plot_covariance(s, tickers, 'test_plot_cov', plot_correlation=.true.)
call plot_weights(c%weights, tickers, 'test_plot_w')
h = hrp_opt(returns=returns_from_prices(prices), tickers=tickers)
call h%optimize()
seg = dendrogram_segments_(h%clusters)
call check_true('dendrogram has 3 segments per merge', size(seg, 1) == 3*19)
call check_true('dendrogram root height', abs(maxval(seg(:, 4)) - maxval(h%clusters(:, 3))) < 1.0e-15_dp)
call plot_dendrogram(h, 'test_plot_dendro')
call check_true('plot data written', file_exists('test_plot_cov.dat') .and. &
   file_exists('test_plot_w.dat') .and. file_exists('test_plot_dendro.dat'))
call delete_files([character(len=24) :: 'test_plot_cov.gp', 'test_plot_cov.dat  ', 'test_plot_w.gp     ', &
   'test_plot_w.dat    ', 'test_plot_dendro.gp', 'test_plot_dendro.dat'])
call finish_tests()

contains

real(kind=dp) function round_half_even_(v, d)
use pfo_kinds, only: round_half_even
real(kind=dp), intent(in) :: v
integer, intent(in) :: d
round_half_even_ = round_half_even(v, d)
end function round_half_even_

function dendrogram_segments_(z) result(sg)
use pfo_plotting, only: dendrogram_segments
real(kind=dp), intent(in) :: z(:, :)
real(kind=dp), allocatable :: sg(:, :)
sg = dendrogram_segments(z)
end function dendrogram_segments_

logical function file_exists(name)
character(len=*), intent(in) :: name
inquire (file=name, exist=file_exists)
end function file_exists

subroutine delete_files(names)
character(len=*), intent(in) :: names(:)
integer :: k, uu, ios
do k = 1, size(names)
   open (newunit=uu, file=trim(names(k)), status='old', iostat=ios)
   if (ios == 0) close (uu, status='delete')
end do
end subroutine delete_files

end program test_base
