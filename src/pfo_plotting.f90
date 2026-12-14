!> Plots, as gnuplot scripts and data files: a translation of pypfopt.plotting.
!>
!> Each routine writes <base>.dat (or several data files) and <base>.gp, a gnuplot
!> script that draws <base>.png. With run = .true. gnuplot is called (it must be
!> on the PATH). The points of the plots are also returned, so they can be used
!> without gnuplot.
module pfo_plotting
use pfo_kinds, only: dp, ticker_len, nan, is_nan, pfo_warn, raise_error, pfo_not_implemented, &
   pfo_value_error
use pfo_efficient_frontier, only: efficient_frontier
use pfo_cla, only: cla
use pfo_hierarchical_portfolio, only: hrp_opt, quasi_diagonal_order
use pfo_risk_models, only: cov_to_corr
implicit none
private
public :: plot_efficient_frontier, efficient_frontier_curve, plot_covariance, plot_weights, &
   plot_dendrogram, dendrogram_segments

interface plot_efficient_frontier
   module procedure plot_ef, plot_cla
end interface plot_efficient_frontier

contains

!> points (sigma, mu) of the efficient frontier of an EfficientFrontier object,
!> from the optimisation over ef_param = "return" (default), "risk" or "utility"
!> for each value of param_range (default: points returns from the minimum
!> volatility return to the maximum return). Points that fail are skipped.
subroutine efficient_frontier_curve(ef, mus, sigmas, ef_param, param_range, points)
class(efficient_frontier), intent(in) :: ef
real(kind=dp), allocatable, intent(out) :: mus(:), sigmas(:)
character(len=*), intent(in), optional :: ef_param
real(kind=dp), intent(in), optional :: param_range(:)
integer, intent(in), optional :: points
class(efficient_frontier), allocatable :: opt
real(kind=dp), allocatable :: range_(:)
real(kind=dp) :: perf(3), min_ret, max_ret
character(len=:), allocatable :: param
integer :: npts, i, st
param = 'return'
if (present(ef_param)) param = ef_param
npts = 100
if (present(points)) npts = points
if (present(param_range)) then
   range_ = param_range
else
   allocate (opt, source=ef)
   call opt%min_volatility(stat=st)
   perf = opt%portfolio_performance()
   min_ret = perf(1)
   deallocate (opt)
   allocate (opt, source=ef)
   max_ret = opt%max_return(stat=st)
   deallocate (opt)
   range_ = [(min_ret + (max_ret - 0.0001_dp - min_ret)*i/real(max(npts - 1, 1), dp), &
      i=0, npts - 1)]
end if
allocate (mus(0), sigmas(0))
do i = 1, size(range_)
   allocate (opt, source=ef)
   select case (param)
   case ('utility')
      call opt%max_quadratic_utility(range_(i), stat=st)
   case ('risk')
      call opt%efficient_risk(range_(i), stat=st)
   case ('return')
      call opt%efficient_return(range_(i), stat=st)
   case default
      call raise_error(pfo_not_implemented, "ef_param should be one of {'utility', 'risk', "// &
         "'return'}")
   end select
   if (st == 0) then
      perf = opt%portfolio_performance()
      mus = [mus, perf(1)]
      sigmas = [sigmas, perf(2)]
   end if
   deallocate (opt)
end do
end subroutine efficient_frontier_curve

!> plot the efficient frontier of an EfficientFrontier object (with the assets)
subroutine plot_ef(opt, filename, ef_param, param_range, points, show_assets, show_tickers, run)
class(efficient_frontier), intent(in) :: opt
character(len=*), intent(in) :: filename
character(len=*), intent(in), optional :: ef_param
real(kind=dp), intent(in), optional :: param_range(:)
integer, intent(in), optional :: points
logical, intent(in), optional :: show_assets, show_tickers, run
real(kind=dp), allocatable :: mus(:), sigmas(:), asset_sigma(:)
integer :: i
call efficient_frontier_curve(opt, mus, sigmas, ef_param, param_range, points)
asset_sigma = [(sqrt(opt%cov_matrix(i, i)), i=1, opt%n_assets)]
call write_frontier(filename, mus, sigmas, opt%expected_returns, asset_sigma, opt%tickers, &
   show_assets, show_tickers, run)
end subroutine plot_ef

!> plot the efficient frontier of a CLA object, with its turning points
subroutine plot_cla(opt, filename, points, show_assets, show_tickers, run)
class(cla), intent(inout) :: opt
character(len=*), intent(in) :: filename
integer, intent(in), optional :: points
logical, intent(in), optional :: show_assets, show_tickers, run
real(kind=dp), allocatable :: asset_sigma(:)
integer :: i
call opt%efficient_frontier(points)
asset_sigma = [(sqrt(opt%cov_matrix(i, i)), i=1, opt%n_assets)]
call write_frontier(filename, opt%frontier_mu, opt%frontier_sigma, opt%mean, asset_sigma, &
   opt%tickers, show_assets, show_tickers, run)
end subroutine plot_cla

subroutine write_frontier(filename, mus, sigmas, asset_mu, asset_sigma, tickers, show_assets, &
   show_tickers, run)
character(len=*), intent(in) :: filename
real(kind=dp), intent(in) :: mus(:), sigmas(:), asset_mu(:), asset_sigma(:)
character(len=*), intent(in) :: tickers(:)
logical, intent(in), optional :: show_assets, show_tickers, run
integer :: u, i
logical :: assets, labels
assets = .true.
if (present(show_assets)) assets = show_assets
labels = .false.
if (present(show_tickers)) labels = show_tickers
open (newunit=u, file=filename//'_frontier.dat', status='replace', action='write')
write (u, '(a)') '# volatility return'
do i = 1, size(mus)
   write (u, '(2es16.8)') sigmas(i), mus(i)
end do
close (u)
open (newunit=u, file=filename//'_assets.dat', status='replace', action='write')
write (u, '(a)') '# volatility return ticker'
do i = 1, size(asset_mu)
   write (u, '(2es16.8,1x,a)') asset_sigma(i), asset_mu(i), trim(tickers(i))
end do
close (u)
open (newunit=u, file=filename//'.gp', status='replace', action='write')
write (u, '(a)') 'set terminal pngcairo size 800,600'
write (u, '(a)') "set output '"//filename//".png'"
write (u, '(a)') "set xlabel 'Volatility'"
write (u, '(a)') "set ylabel 'Return'"
write (u, '(a)') 'set key bottom right'
write (u, '(a)', advance='no') "plot '"//filename//"_frontier.dat' using 1:2 with lines lw 2 "// &
   "title 'Efficient frontier'"
if (assets) write (u, '(a)', advance='no') ", '"//filename//"_assets.dat' using 1:2 with points "// &
   "pt 7 lc rgb 'black' title 'assets'"
if (labels) write (u, '(a)', advance='no') ", '"//filename//"_assets.dat' using 1:2:3 with "// &
   "labels offset 1,0.5 notitle"
write (u, '(a)') ''
close (u)
call maybe_run(filename, run)
end subroutine write_frontier

!> heatmap of a covariance (or, with plot_correlation, correlation) matrix
subroutine plot_covariance(cov_matrix, tickers, filename, plot_correlation, show_tickers, run)
real(kind=dp), intent(in) :: cov_matrix(:, :)
character(len=*), intent(in) :: tickers(:), filename
logical, intent(in), optional :: plot_correlation, show_tickers, run
real(kind=dp), allocatable :: m(:, :)
integer :: u, i, j
logical :: corr, labels
corr = .false.
if (present(plot_correlation)) corr = plot_correlation
labels = .true.
if (present(show_tickers)) labels = show_tickers
if (corr) then
   m = cov_to_corr(cov_matrix)
else
   m = cov_matrix
end if
open (newunit=u, file=filename//'.dat', status='replace', action='write')
do i = 1, size(m, 1)
   write (u, '(*(es16.8))') (m(i, j), j=1, size(m, 2))
end do
close (u)
open (newunit=u, file=filename//'.gp', status='replace', action='write')
write (u, '(a)') 'set terminal pngcairo size 800,700'
write (u, '(a)') "set output '"//filename//".png'"
write (u, '(a)') 'set palette defined (0 "white", 1 "steelblue")'
write (u, '(a)') 'set yrange [] reverse'
if (labels) then
   write (u, '(a)', advance='no') 'set xtics rotate by 90 right ('
   do i = 1, size(tickers)
      if (i > 1) write (u, '(a)', advance='no') ', '
      write (u, '(a,i0)', advance='no') '"'//trim(tickers(i))//'" ', i - 1
   end do
   write (u, '(a)') ')'
   write (u, '(a)', advance='no') 'set ytics ('
   do i = 1, size(tickers)
      if (i > 1) write (u, '(a)', advance='no') ', '
      write (u, '(a,i0)', advance='no') '"'//trim(tickers(i))//'" ', i - 1
   end do
   write (u, '(a)') ')'
end if
write (u, '(a)') "plot '"//filename//".dat' matrix with image notitle"
close (u)
call maybe_run(filename, run)
end subroutine plot_covariance

!> horizontal bar chart of the weights, largest at the top
subroutine plot_weights(weights, tickers, filename, run)
real(kind=dp), intent(in) :: weights(:)
character(len=*), intent(in) :: tickers(:), filename
logical, intent(in), optional :: run
integer, allocatable :: idx(:)
integer :: u, i, j, k
idx = [(i, i=1, size(weights))]
do i = 2, size(idx) ! ascending, so that the largest is drawn at the top
   k = idx(i)
   j = i - 1
   do while (j >= 1)
      if (weights(idx(j)) <= weights(k)) exit
      idx(j + 1) = idx(j)
      j = j - 1
   end do
   idx(j + 1) = k
end do
open (newunit=u, file=filename//'.dat', status='replace', action='write')
do i = 1, size(idx)
   write (u, '(i5,es16.8,1x,a)') i - 1, weights(idx(i)), trim(tickers(idx(i)))
end do
close (u)
open (newunit=u, file=filename//'.gp', status='replace', action='write')
write (u, '(a)') 'set terminal pngcairo size 800,600'
write (u, '(a)') "set output '"//filename//".png'"
write (u, '(a)') "set xlabel 'Weight'"
write (u, '(a)') 'set style fill solid 0.8'
write (u, '(a)') "plot '"//filename//".dat' using (0.5*$2):1:(0.5*abs($2)):(0.4):ytic(3) "// &
   "with boxxyerror notitle"
close (u)
call maybe_run(filename, run)
end subroutine plot_weights

!> line segments of the dendrogram of a linkage matrix, as scipy's dendrogram:
!> leaves at x = 5, 15, 25, ... in the quasi-diagonal order; each merge is a
!> U shape of three segments; seg(k, :) = (x1, y1, x2, y2)
function dendrogram_segments(z) result(seg)
real(kind=dp), intent(in) :: z(:, :)
real(kind=dp), allocatable :: seg(:, :)
real(kind=dp), allocatable :: xpos(:), ypos(:)
integer, allocatable :: order(:)
integer :: n, i, a, b, k
n = size(z, 1) + 1
order = quasi_diagonal_order(z)
allocate (xpos(0:2*n - 2), ypos(0:2*n - 2), seg(3*(n - 1), 4))
do i = 1, n
   xpos(order(i)) = 10.0_dp*(i - 1) + 5.0_dp
   ypos(order(i)) = 0.0_dp
end do
k = 0
do i = 1, n - 1
   a = nint(z(i, 1))
   b = nint(z(i, 2))
   xpos(n + i - 1) = 0.5_dp*(xpos(a) + xpos(b))
   ypos(n + i - 1) = z(i, 3)
   seg(k + 1, :) = [xpos(a), ypos(a), xpos(a), z(i, 3)]
   seg(k + 2, :) = [xpos(a), z(i, 3), xpos(b), z(i, 3)]
   seg(k + 3, :) = [xpos(b), ypos(b), xpos(b), z(i, 3)]
   k = k + 3
end do
end function dendrogram_segments

!> dendrogram of the clusters of an HRP optimizer (after optimize)
subroutine plot_dendrogram(hrp, filename, show_tickers, run)
class(hrp_opt), intent(in) :: hrp
character(len=*), intent(in) :: filename
logical, intent(in), optional :: show_tickers, run
real(kind=dp), allocatable :: seg(:, :)
integer, allocatable :: order(:)
integer :: u, i
logical :: labels
if (.not. allocated(hrp%clusters)) then
   call pfo_warn('hrp param has not been optimized. Attempting optimization.')
   call raise_error(pfo_value_error, 'call optimize before plot_dendrogram')
   return
end if
labels = .true.
if (present(show_tickers)) labels = show_tickers
seg = dendrogram_segments(hrp%clusters)
order = quasi_diagonal_order(hrp%clusters) + 1
open (newunit=u, file=filename//'.dat', status='replace', action='write')
do i = 1, size(seg, 1)
   write (u, '(4es16.8)') seg(i, 1), seg(i, 2), seg(i, 3) - seg(i, 1), seg(i, 4) - seg(i, 2)
end do
close (u)
open (newunit=u, file=filename//'.gp', status='replace', action='write')
write (u, '(a)') 'set terminal pngcairo size 900,600'
write (u, '(a)') "set output '"//filename//".png'"
write (u, '(a)') "set ylabel 'Distance'"
if (labels) then
   write (u, '(a)', advance='no') 'set xtics rotate by 90 right ('
   do i = 1, size(order)
      if (i > 1) write (u, '(a)', advance='no') ', '
      write (u, '(a,f0.1)', advance='no') '"'//trim(hrp%tickers(order(i)))//'" ', &
         10.0_dp*(i - 1) + 5.0_dp
   end do
   write (u, '(a)') ')'
else
   write (u, '(a)') 'unset xtics'
end if
write (u, '(a)') "plot '"//filename//".dat' using 1:2:3:4 with vectors nohead lw 1.5 notitle"
close (u)
call maybe_run(filename, run)
end subroutine plot_dendrogram

subroutine maybe_run(filename, run)
character(len=*), intent(in) :: filename
logical, intent(in), optional :: run
integer :: stat
if (present(run)) then
   if (run) call execute_command_line('gnuplot '//filename//'.gp', exitstat=stat)
end if
end subroutine maybe_run

end module pfo_plotting
