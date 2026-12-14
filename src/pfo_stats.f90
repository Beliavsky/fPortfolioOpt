!> Statistics with the NaN semantics of pandas, used to reproduce PyPortfolioOpt:
!> column means and counts that skip NaN, pairwise-complete covariance and
!> correlation (DataFrame.cov / corr), and exponentially weighted means
!> (Series.ewm(span).mean() with adjust=True, ignore_na=False).
module pfo_stats
use pfo_kinds, only: dp, nan, is_nan
implicit none
private
public :: pct_change, drop_all_nan_rows, drop_any_nan_rows, nanmean, nancount, nanprod, &
   pairwise_cov, pairwise_corr, ewm_mean_last, nan_to_num, row_nanmean, sample_var, argsort, &
   cvar_of_losses

contains

!> simple returns p(t)/p(t-1) - 1 (pandas pct_change(fill_method=None)); the
!> result has one fewer row than prices, NaN where either price is NaN
pure function pct_change(prices) result(r)
real(kind=dp), intent(in) :: prices(:, :)
real(kind=dp) :: r(size(prices, 1) - 1, size(prices, 2))
r = prices(2:, :)/prices(:size(prices, 1) - 1, :) - 1.0_dp
end function pct_change

!> remove rows that are entirely NaN (dropna(how="all")); keep(i) tells which
!> rows of x survive
subroutine drop_all_nan_rows(x, y, keep)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable, intent(out) :: y(:, :)
logical, allocatable, intent(out), optional :: keep(:)
logical :: k(size(x, 1))
integer :: i
do i = 1, size(x, 1)
   k(i) = .not. all(is_nan(x(i, :)))
end do
call select_rows(x, k, y)
if (present(keep)) keep = k
end subroutine drop_all_nan_rows

!> remove rows with any NaN (dropna(how="any"))
subroutine drop_any_nan_rows(x, y, keep)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable, intent(out) :: y(:, :)
logical, allocatable, intent(out), optional :: keep(:)
logical :: k(size(x, 1))
integer :: i
do i = 1, size(x, 1)
   k(i) = .not. any(is_nan(x(i, :)))
end do
call select_rows(x, k, y)
if (present(keep)) keep = k
end subroutine drop_any_nan_rows

subroutine select_rows(x, k, y)
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in) :: k(:)
real(kind=dp), allocatable, intent(out) :: y(:, :)
integer :: i, m
allocate (y(count(k), size(x, 2)))
m = 0
do i = 1, size(x, 1)
   if (k(i)) then
      m = m + 1
      y(m, :) = x(i, :)
   end if
end do
end subroutine select_rows

!> mean of each column, skipping NaN
pure function nanmean(x) result(m)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: m(size(x, 2))
integer :: j, n
do j = 1, size(x, 2)
   n = count(.not. is_nan(x(:, j)))
   if (n > 0) then
      m(j) = sum(x(:, j), mask=.not. is_nan(x(:, j)))/n
   else
      m(j) = nan()
   end if
end do
end function nanmean

!> mean of each row, skipping NaN (DataFrame.mean(axis=1))
pure function row_nanmean(x) result(m)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: m(size(x, 1))
integer :: i, n
do i = 1, size(x, 1)
   n = count(.not. is_nan(x(i, :)))
   if (n > 0) then
      m(i) = sum(x(i, :), mask=.not. is_nan(x(i, :)))/n
   else
      m(i) = nan()
   end if
end do
end function row_nanmean

!> number of non-NaN values in each column
pure function nancount(x) result(c)
real(kind=dp), intent(in) :: x(:, :)
integer :: c(size(x, 2))
integer :: j
do j = 1, size(x, 2)
   c(j) = count(.not. is_nan(x(:, j)))
end do
end function nancount

!> product of each column, skipping NaN
pure function nanprod(x) result(p)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: p(size(x, 2))
integer :: i, j
do j = 1, size(x, 2)
   p(j) = 1.0_dp
   do i = 1, size(x, 1)
      if (.not. is_nan(x(i, j))) p(j) = p(j)*x(i, j)
   end do
end do
end function nanprod

!> sample variance (ddof=1) of the non-NaN values of a vector
pure real(kind=dp) function sample_var(x)
real(kind=dp), intent(in) :: x(:)
logical :: ok(size(x))
integer :: n
real(kind=dp) :: m
ok = .not. is_nan(x)
n = count(ok)
if (n < 2) then
   sample_var = nan()
   return
end if
m = sum(x, mask=ok)/n
sample_var = sum((x - m)**2, mask=ok)/(n - 1)
end function sample_var

!> replace NaN by 0 (numpy.nan_to_num)
elemental function nan_to_num(x) result(y)
real(kind=dp), intent(in) :: x
real(kind=dp) :: y
if (is_nan(x)) then
   y = 0.0_dp
else
   y = x
end if
end function nan_to_num

!> covariance matrix (ddof=1) using pairwise-complete observations, as in
!> pandas.DataFrame.cov
pure function pairwise_cov(x) result(c)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: c(size(x, 2), size(x, 2))
call pairwise_moments(x, c, .false.)
end function pairwise_cov

!> correlation matrix using pairwise-complete observations (DataFrame.corr)
pure function pairwise_corr(x) result(c)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: c(size(x, 2), size(x, 2))
call pairwise_moments(x, c, .true.)
end function pairwise_corr

pure subroutine pairwise_moments(x, c, corr)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(out) :: c(:, :)
logical, intent(in) :: corr
logical :: ok(size(x, 1)), nn(size(x, 1), size(x, 2))
real(kind=dp) :: mi, mj, sij, sii, sjj
integer :: i, j, n
nn = .not. is_nan(x)
do j = 1, size(x, 2)
   do i = 1, j
      ok = nn(:, i) .and. nn(:, j)
      n = count(ok)
      if (n < 2) then
         c(i, j) = nan()
      else
         mi = sum(x(:, i), mask=ok)/n
         mj = sum(x(:, j), mask=ok)/n
         sij = sum((x(:, i) - mi)*(x(:, j) - mj), mask=ok)
         if (corr) then
            sii = sum((x(:, i) - mi)**2, mask=ok)
            sjj = sum((x(:, j) - mj)**2, mask=ok)
            c(i, j) = sij/sqrt(sii*sjj)
            if (i == j) c(i, j) = 1.0_dp
            c(i, j) = max(-1.0_dp, min(1.0_dp, c(i, j)))
         else
            c(i, j) = sij/(n - 1)
         end if
      end if
      c(j, i) = c(i, j)
   end do
end do
end subroutine pairwise_moments

!> last value of the exponentially weighted mean of a series,
!> pandas Series.ewm(span=span).mean().iloc[-1] (adjust=True, ignore_na=False)
pure real(kind=dp) function ewm_mean_last(x, span) result(weighted)
real(kind=dp), intent(in) :: x(:)
real(kind=dp), intent(in) :: span
real(kind=dp) :: alpha, old_wt_factor, old_wt, cur
logical :: is_obs
integer :: i
alpha = 2.0_dp/(span + 1.0_dp)
old_wt_factor = 1.0_dp - alpha
weighted = nan()
old_wt = 1.0_dp
do i = 1, size(x)
   cur = x(i)
   is_obs = .not. is_nan(cur)
   if (.not. is_nan(weighted)) then
      old_wt = old_wt*old_wt_factor
      if (is_obs) then
         if (weighted /= cur) weighted = (old_wt*weighted + cur)/(old_wt + 1.0_dp)
         old_wt = old_wt + 1.0_dp
      end if
   else if (is_obs) then
      weighted = cur
   end if
end do
end function ewm_mean_last

!> indices that sort x in ascending order (stable merge sort)
function argsort(x) result(idx)
real(kind=dp), intent(in) :: x(:)
integer :: idx(size(x))
integer :: tmp(size(x))
integer :: i
idx = [(i, i=1, size(x))]
call merge_sort(x, idx, tmp, 1, size(x))
end function argsort

recursive subroutine merge_sort(x, idx, tmp, lo, hi)
real(kind=dp), intent(in) :: x(:)
integer, intent(inout) :: idx(:), tmp(:)
integer, intent(in) :: lo, hi
integer :: mid, i, j, k
if (hi <= lo) return
mid = (lo + hi)/2
call merge_sort(x, idx, tmp, lo, mid)
call merge_sort(x, idx, tmp, mid + 1, hi)
i = lo; j = mid + 1; k = lo
do while (i <= mid .and. j <= hi)
   if (x(idx(j)) < x(idx(i))) then
      tmp(k) = idx(j); j = j + 1
   else
      tmp(k) = idx(i); i = i + 1
   end if
   k = k + 1
end do
do while (i <= mid)
   tmp(k) = idx(i); i = i + 1; k = k + 1
end do
do while (j <= hi)
   tmp(k) = idx(j); j = j + 1; k = k + 1
end do
idx(lo:hi) = tmp(lo:hi)
end subroutine merge_sort

!> conditional value at risk of a sample of losses at confidence level beta:
!> min over alpha of alpha + sum(max(loss - alpha, 0))/(T (1 - beta))
!> (Rockafellar and Uryasev)
function cvar_of_losses(losses, beta) result(cvar)
real(kind=dp), intent(in) :: losses(:), beta
real(kind=dp) :: cvar
integer, allocatable :: idx(:)
real(kind=dp), allocatable :: s(:)
real(kind=dp) :: tail, c, scale
integer :: t, k
t = size(losses)
idx = argsort(losses)
s = losses(idx)
scale = 1.0_dp/(t*(1.0_dp - beta))
cvar = huge(1.0_dp)
tail = 0.0_dp ! sum of s(k+1:t)
do k = t, 1, -1
   c = s(k) + scale*(tail - (t - k)*s(k))
   cvar = min(cvar, c)
   tail = tail + s(k)
end do
end function cvar_of_losses

end module pfo_stats
