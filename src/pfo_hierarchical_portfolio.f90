!> Hierarchical Risk Parity (Lopez de Prado): a translation of
!> pypfopt.hierarchical_portfolio.HRPOpt, with an agglomerative clustering that
!> reproduces scipy.cluster.hierarchy.linkage (methods single, complete, average,
!> weighted, ward, centroid and median) and to_tree(...).pre_order().
module pfo_hierarchical_portfolio
use pfo_kinds, only: dp, ticker_len, nan, round_half_even, raise_error, pfo_value_error, &
   pfo_type_error
use pfo_stats, only: pairwise_cov, pairwise_corr, nanmean
use pfo_risk_models, only: cov_to_corr
use pfo_base, only: base_optimizer, portfolio_performance
implicit none
private
public :: hrp_opt, linkage, quasi_diagonal_order, linkage_methods

character(len=8), parameter :: linkage_methods(7) = [character(len=8) :: 'single', 'complete', &
   'average', 'weighted', 'ward', 'centroid', 'median']

type, extends(base_optimizer) :: hrp_opt
   real(kind=dp), allocatable :: returns(:, :)     !< returns (T, n), if given
   real(kind=dp), allocatable :: cov_matrix(:, :)  !< covariance matrix, if given
   real(kind=dp), allocatable :: clusters(:, :)    !< linkage matrix (n-1, 4), as scipy
   logical :: has_returns = .false.
contains
   procedure :: optimize => hrp_optimize
   procedure :: portfolio_performance => hrp_portfolio_performance
end type hrp_opt

interface hrp_opt
   module procedure new_hrp_opt
end interface hrp_opt

contains

!> create an HRP optimizer from returns (T, n) or a covariance matrix
function new_hrp_opt(returns, cov_matrix, tickers) result(h)
real(kind=dp), intent(in), optional :: returns(:, :), cov_matrix(:, :)
character(len=*), intent(in), optional :: tickers(:)
type(hrp_opt) :: h
if (.not. present(returns) .and. .not. present(cov_matrix)) &
   call raise_error(pfo_value_error, 'Either returns or cov_matrix must be provided')
if (present(returns)) then
   h%returns = returns
   h%has_returns = .true.
   call h%init_base(size(returns, 2), tickers)
else
   h%has_returns = .false.
   call h%init_base(size(cov_matrix, 1), tickers)
end if
if (present(cov_matrix)) h%cov_matrix = cov_matrix
end function new_hrp_opt

!> agglomerative clustering of n points from their distance matrix d(n,n).
!> Returns the linkage matrix z(n-1, 4) of scipy: the (0-based) ids of the two
!> merged clusters (smaller first), their distance and the size of the new
!> cluster, which gets id n + row - 1.
function linkage(d, method, stat) result(z)
real(kind=dp), intent(in) :: d(:, :)
character(len=*), intent(in), optional :: method
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: z(:, :)
real(kind=dp), allocatable :: dist(:, :)
integer, allocatable :: id(:), sz(:)
logical, allocatable :: active(:)
character(len=:), allocatable :: m
real(kind=dp) :: dmin, dij, dik, djk, ni, nj, nk, dnew
integer :: n, step, i, j, k, bi, bj
m = 'single'
if (present(method)) m = method
if (present(stat)) stat = 0
if (.not. any(linkage_methods == m)) then
   call raise_error(pfo_value_error, 'linkage_method must be one recognised by scipy', stat)
   allocate (z(0, 4))
   return
end if
n = size(d, 1)
allocate (z(n - 1, 4), id(n), sz(n), active(n))
dist = d
id = [(i - 1, i=1, n)]
sz = 1
active = .true.
do step = 1, n - 1
   ! closest pair of active clusters (in scan order for ties)
   dmin = huge(1.0_dp)
   bi = 0
   bj = 0
   do i = 1, n
      if (.not. active(i)) cycle
      do j = i + 1, n
         if (.not. active(j)) cycle
         if (dist(i, j) < dmin) then
            dmin = dist(i, j)
            bi = i
            bj = j
         end if
      end do
   end do
   z(step, 1) = min(id(bi), id(bj))
   z(step, 2) = max(id(bi), id(bj))
   z(step, 3) = dmin
   z(step, 4) = sz(bi) + sz(bj)
   ! merge bj into bi with the Lance-Williams update
   dij = dmin
   ni = sz(bi)
   nj = sz(bj)
   do k = 1, n
      if (.not. active(k) .or. k == bi .or. k == bj) cycle
      dik = dist(bi, k)
      djk = dist(bj, k)
      nk = sz(k)
      select case (m)
      case ('single')
         dnew = min(dik, djk)
      case ('complete')
         dnew = max(dik, djk)
      case ('average')
         dnew = (ni*dik + nj*djk)/(ni + nj)
      case ('weighted')
         dnew = 0.5_dp*(dik + djk)
      case ('ward')
         dnew = sqrt(((ni + nk)*dik**2 + (nj + nk)*djk**2 - nk*dij**2)/(ni + nj + nk))
      case ('centroid')
         dnew = sqrt(max(0.0_dp, (ni*dik**2 + nj*djk**2)/(ni + nj) - ni*nj*dij**2/(ni + nj)**2))
      case default ! median
         dnew = sqrt(max(0.0_dp, 0.5_dp*dik**2 + 0.5_dp*djk**2 - 0.25_dp*dij**2))
      end select
      dist(bi, k) = dnew
      dist(k, bi) = dnew
   end do
   active(bj) = .false.
   id(bi) = n + step - 1
   sz(bi) = sz(bi) + sz(bj)
end do
if (any(m == [character(len=8) :: 'single', 'complete', 'average', 'weighted', 'ward'])) &
   call sort_and_relabel(z, n)
end function linkage

!> sort the merges by distance (stable) and renumber the clusters, as scipy does
!> for the monotone methods
subroutine sort_and_relabel(z, n)
real(kind=dp), intent(inout) :: z(:, :)
integer, intent(in) :: n
real(kind=dp), allocatable :: zs(:, :)
integer, allocatable :: order(:), newid(:)
integer :: i, j, k, a, b, m
m = size(z, 1)
order = [(i, i=1, m)]
! stable insertion sort on the distance
do i = 2, m
   k = order(i)
   j = i - 1
   do while (j >= 1)
      if (z(order(j), 3) <= z(k, 3)) exit
      order(j + 1) = order(j)
      j = j - 1
   end do
   order(j + 1) = k
end do
if (all(order == [(i, i=1, m)])) return
! map old cluster ids (n + old row - 1) to new ids
allocate (newid(0:n + m - 1))
newid(0:n - 1) = [(i, i=0, n - 1)]
do i = 1, m
   newid(n + order(i) - 1) = n + i - 1
end do
zs = z(order, :)
do i = 1, m
   a = newid(nint(zs(i, 1)))
   b = newid(nint(zs(i, 2)))
   zs(i, 1) = min(a, b)
   zs(i, 2) = max(a, b)
end do
z = zs
end subroutine sort_and_relabel

!> leaves of the dendrogram in pre-order (left child first), 0-based as scipy's
!> to_tree(z).pre_order()
function quasi_diagonal_order(z) result(order)
real(kind=dp), intent(in) :: z(:, :)
integer, allocatable :: order(:)
integer :: n, k
n = size(z, 1) + 1
allocate (order(n))
k = 0
call visit(2*n - 2)
contains
recursive subroutine visit(node)
integer, intent(in) :: node
if (node < n) then
   k = k + 1
   order(k) = node
else
   call visit(nint(z(node - n + 1, 1)))
   call visit(nint(z(node - n + 1, 2)))
end if
end subroutine visit
end function quasi_diagonal_order

!> variance of the inverse-variance portfolio of a cluster
real(kind=dp) function cluster_var(cov, items)
real(kind=dp), intent(in) :: cov(:, :)
integer, intent(in) :: items(:)
real(kind=dp), allocatable :: w(:)
integer :: i
w = [(1.0_dp/cov(items(i), items(i)), i=1, size(items))]
w = w/sum(w)
cluster_var = dot_product(w, matmul(cov(items, items), w))
end function cluster_var

!> recursive bisection of the ordered assets
function raw_hrp_allocation(cov, ordered) result(w)
real(kind=dp), intent(in) :: cov(:, :)
integer, intent(in) :: ordered(:)
real(kind=dp) :: w(size(cov, 1))
integer, allocatable :: starts(:), lens(:), ns(:), nl(:)
real(kind=dp) :: v1, v2, alpha
integer :: i, nseg, k
w = 1.0_dp
starts = [1]
lens = [size(ordered)]
do
   ! split each cluster of more than one item into halves
   allocate (ns(0), nl(0))
   do i = 1, size(starts)
      if (lens(i) > 1) then
         ns = [ns, starts(i), starts(i) + lens(i)/2]
         nl = [nl, lens(i)/2, lens(i) - lens(i)/2]
      end if
   end do
   call move_alloc(ns, starts)
   call move_alloc(nl, lens)
   nseg = size(starts)
   if (nseg == 0) exit
   do k = 1, nseg, 2
      associate (c1 => ordered(starts(k):starts(k) + lens(k) - 1), &
                 c2 => ordered(starts(k + 1):starts(k + 1) + lens(k + 1) - 1))
         v1 = cluster_var(cov, c1)
         v2 = cluster_var(cov, c2)
         alpha = 1.0_dp - v1/(v1 + v2)
         w(c1) = w(c1)*alpha
         w(c2) = w(c2)*(1.0_dp - alpha)
      end associate
   end do
end do
end function raw_hrp_allocation

!> compute the HRP weights with the given linkage method (default "single")
subroutine hrp_optimize(self, linkage_method, stat)
class(hrp_opt), intent(inout) :: self
character(len=*), intent(in), optional :: linkage_method
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: corr(:, :), cov(:, :), dist(:, :)
integer, allocatable :: order(:)
character(len=:), allocatable :: m
integer :: st
m = 'single'
if (present(linkage_method)) m = linkage_method
if (present(stat)) stat = 0
if (.not. any(linkage_methods == m)) then
   call raise_error(pfo_value_error, 'linkage_method must be one recognised by scipy', stat)
   return
end if
if (self%has_returns) then
   corr = pairwise_corr(self%returns)
   cov = pairwise_cov(self%returns)
else
   cov = self%cov_matrix
   corr = round_half_even(cov_to_corr(cov), 6)
end if
dist = sqrt(min(max((1.0_dp - corr)/2.0_dp, 0.0_dp), 1.0_dp))
self%clusters = linkage(dist, m, st)
order = quasi_diagonal_order(self%clusters) + 1
self%weights = raw_hrp_allocation(cov, order)
end subroutine hrp_optimize

!> expected return, volatility and Sharpe ratio; with only a covariance matrix,
!> the return and Sharpe ratio are NaN
function hrp_portfolio_performance(self, verbose, risk_free_rate, frequency) result(perf)
class(hrp_opt), intent(in) :: self
logical, intent(in), optional :: verbose
real(kind=dp), intent(in), optional :: risk_free_rate
integer, intent(in), optional :: frequency
real(kind=dp) :: perf(3)
integer :: freq
freq = 252
if (present(frequency)) freq = frequency
if (self%has_returns) then
   perf = portfolio_performance(self%weights, nanmean(self%returns)*freq, &
      pairwise_cov(self%returns)*freq, verbose, risk_free_rate)
else
   perf = portfolio_performance(self%weights, cov_matrix=self%cov_matrix, verbose=verbose, &
      risk_free_rate=risk_free_rate)
end if
end function hrp_portfolio_performance

end module pfo_hierarchical_portfolio
