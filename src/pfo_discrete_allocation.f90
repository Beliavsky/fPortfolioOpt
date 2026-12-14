!> Conversion of continuous weights into numbers of shares: a translation of
!> pypfopt.discrete_allocation.
!>
!> greedy_portfolio is the greedy algorithm of PyPortfolioOpt. lp_portfolio solves
!> the same integer program as PyPortfolioOpt,
!>     minimise sum(|w_i V - p_i x_i|) + (V - p'x),  x >= 0 integer, p'x <= V,
!> which PyPortfolioOpt hands to a mixed-integer solver (ECOS_BB). Here it is
!> solved exactly by a depth-first branch and bound: the objective is separable
!> apart from the budget, and a fractional-knapsack relaxation gives the bounds.
!> Allocations are integer arrays aligned with the tickers (negative for shorts).
module pfo_discrete_allocation
use pfo_kinds, only: dp, fixed, ticker_len, is_nan, raise_error, pfo_value_error, pfo_type_error, &
   output_unit
implicit none
private
public :: discrete_allocation, get_latest_prices

type :: discrete_allocation
   character(len=ticker_len), allocatable :: tickers(:)
   real(kind=dp), allocatable :: weights(:)        !< target weights
   real(kind=dp), allocatable :: latest_prices(:)  !< prices, aligned with tickers
   real(kind=dp) :: total_portfolio_value = 10000.0_dp
   real(kind=dp) :: short_ratio = 0.0_dp
   integer, allocatable :: allocation(:)          !< shares, aligned with tickers
   real(kind=dp) :: leftover = 0.0_dp
contains
   procedure :: greedy_portfolio
   procedure :: lp_portfolio
   procedure :: allocation_rmse_error
end type discrete_allocation

interface discrete_allocation
   module procedure new_discrete_allocation
end interface discrete_allocation

contains

!> the last non-NaN price of each asset
function get_latest_prices(prices) result(latest)
real(kind=dp), intent(in) :: prices(:, :)
real(kind=dp) :: latest(size(prices, 2))
integer :: i, j
do j = 1, size(prices, 2)
   latest(j) = prices(size(prices, 1), j)
   do i = size(prices, 1), 1, -1
      if (.not. is_nan(prices(i, j))) then
         latest(j) = prices(i, j)
         exit
      end if
   end do
end do
end function get_latest_prices

!> weights and latest prices aligned with tickers; total_portfolio_value defaults
!> to 10000; short_ratio defaults to the sum of the short weights
function new_discrete_allocation(weights, latest_prices, tickers, total_portfolio_value, &
   short_ratio) result(da)
real(kind=dp), intent(in) :: weights(:), latest_prices(:)
character(len=*), intent(in), optional :: tickers(:)
real(kind=dp), intent(in), optional :: total_portfolio_value, short_ratio
type(discrete_allocation) :: da
integer :: i
if (any(is_nan(weights))) call raise_error(pfo_value_error, 'weights should have no NaNs')
if (any(is_nan(latest_prices))) call raise_error(pfo_type_error, &
   'latest_prices should be a pd.Series with no NaNs')
da%weights = weights
da%latest_prices = latest_prices
allocate (da%tickers(size(weights)))
if (present(tickers)) then
   da%tickers = tickers
else
   do i = 1, size(weights)
      write (da%tickers(i), '(i0)') i - 1
   end do
end if
da%total_portfolio_value = 10000.0_dp
if (present(total_portfolio_value)) da%total_portfolio_value = total_portfolio_value
if (da%total_portfolio_value <= 0.0_dp) &
   call raise_error(pfo_value_error, 'total_portfolio_value must be greater than zero')
if (present(short_ratio)) then
   if (short_ratio < 0.0_dp) call raise_error(pfo_value_error, 'short_ratio must be non-negative')
   da%short_ratio = short_ratio
else
   da%short_ratio = -sum(weights, mask=weights < 0.0_dp)
end if
end function new_discrete_allocation

!> stable sort of indices by weight, descending (as Python's sort with reverse=True)
function order_by_weight(w) result(idx)
real(kind=dp), intent(in) :: w(:)
integer :: idx(size(w))
integer :: i, j, k
idx = [(i, i=1, size(w))]
do i = 2, size(w)
   k = idx(i)
   j = i - 1
   do while (j >= 1)
      if (w(idx(j)) >= w(k)) exit
      idx(j + 1) = idx(j)
      j = j - 1
   end do
   idx(j + 1) = k
end do
end function order_by_weight

!> the greedy allocation of long-only weights (weights sorted in descending order)
subroutine greedy_long(w, p, total, shares, leftover)
real(kind=dp), intent(in) :: w(:), p(:), total
integer, intent(out) :: shares(:)
real(kind=dp), intent(out) :: leftover
real(kind=dp) :: available, price
real(kind=dp), allocatable :: current(:), deficit(:)
integer :: i, idx, counter
available = total
do i = 1, size(w)
   shares(i) = int(w(i)*total/p(i))
   available = available - shares(i)*p(i)
end do
do while (available > 0.0_dp)
   current = p*shares
   current = current/sum(current)
   deficit = w - current
   idx = maxloc(deficit, dim=1)
   price = p(idx)
   counter = 0
   do while (price > available)
      deficit(idx) = 0.0_dp
      idx = maxloc(deficit, dim=1)
      if (deficit(idx) < 0.0_dp .or. counter == 10) exit
      price = p(idx)
      counter = counter + 1
   end do
   if (deficit(idx) <= 0.0_dp .or. counter == 10) exit
   shares(idx) = shares(idx) + 1
   available = available - price
end do
leftover = available
end subroutine greedy_long

!> split long and short weights, normalise each to sum to one, allocate both with
!> the long-only method (greedy or lp), and combine
subroutine allocate_long_short(self, reinvest, use_lp)
class(discrete_allocation), intent(inout) :: self
logical, intent(in) :: reinvest, use_lp
real(kind=dp), allocatable :: wl(:), ws(:), pl(:), ps(:)
integer, allocatable :: il(:), is(:), sl(:), ss(:)
real(kind=dp) :: long_val, short_val, left_l, left_s
integer :: n, i
n = size(self%weights)
il = pack([(i, i=1, n)], self%weights >= 0.0_dp)
is = pack([(i, i=1, n)], self%weights < 0.0_dp)
wl = self%weights(il)/sum(self%weights(il))
ws = -self%weights(is)/sum(-self%weights(is))
pl = self%latest_prices(il)
ps = self%latest_prices(is)
short_val = self%total_portfolio_value*self%short_ratio
long_val = self%total_portfolio_value
if (reinvest) long_val = long_val + short_val
allocate (sl(size(il)), ss(size(is)))
call allocate_long(wl, pl, long_val, use_lp, sl, left_l)
call allocate_long(ws, ps, short_val, use_lp, ss, left_s)
allocate (self%allocation(n))
self%allocation = 0
self%allocation(il) = sl
self%allocation(is) = -ss
self%leftover = left_l + left_s
end subroutine allocate_long_short

!> long-only allocation in the order of the weights (greedy sorts them first)
subroutine allocate_long(w, p, total, use_lp, shares, leftover)
real(kind=dp), intent(in) :: w(:), p(:), total
logical, intent(in) :: use_lp
integer, intent(out) :: shares(:)
real(kind=dp), intent(out) :: leftover
integer, allocatable :: idx(:), s(:)
if (use_lp) then
   call lp_long(w, p, total, shares, leftover)
else
   idx = order_by_weight(w)
   allocate (s(size(w)))
   call greedy_long(w(idx), p(idx), total, s, leftover)
   shares(idx) = s
end if
end subroutine allocate_long

!> allocate by the greedy algorithm; with shorts, the long and short parts are
!> allocated separately (with reinvest, the proceeds of the shorts are invested)
subroutine greedy_portfolio(self, reinvest, verbose)
class(discrete_allocation), intent(inout) :: self
logical, intent(in), optional :: reinvest, verbose
logical :: reinv, verb
real(kind=dp) :: r
reinv = .false.
if (present(reinvest)) reinv = reinvest
verb = .false.
if (present(verbose)) verb = verbose
if (allocated(self%allocation)) deallocate (self%allocation)
if (any(self%weights < 0.0_dp)) then
   call allocate_long_short(self, reinv, .false.)
else
   allocate (self%allocation(size(self%weights)))
   call allocate_long(self%weights, self%latest_prices, self%total_portfolio_value, .false., &
      self%allocation, self%leftover)
end if
if (verb) then
   write (output_unit, '(a)') 'Funds remaining: '//fixed(self%leftover, 2)
   r = self%allocation_rmse_error(verbose)
end if
end subroutine greedy_portfolio

!> allocate by solving the integer program exactly; with shorts, the long and
!> short parts are allocated separately
subroutine lp_portfolio(self, reinvest, verbose)
class(discrete_allocation), intent(inout) :: self
logical, intent(in), optional :: reinvest, verbose
logical :: reinv, verb
real(kind=dp) :: r
reinv = .false.
if (present(reinvest)) reinv = reinvest
verb = .false.
if (present(verbose)) verb = verbose
if (allocated(self%allocation)) deallocate (self%allocation)
if (any(self%weights < 0.0_dp)) then
   call allocate_long_short(self, reinv, .true.)
else
   allocate (self%allocation(size(self%weights)))
   call lp_long(self%weights, self%latest_prices, self%total_portfolio_value, &
      self%allocation, self%leftover)
end if
if (verb) then
   write (output_unit, '(a)') 'Funds remaining: '//fixed(self%leftover, 2)
   r = self%allocation_rmse_error(verbose)
end if
end subroutine lp_portfolio

!> exact solution of min sum(|a_i - p_i x_i|) + (V - p'x), x integer >= 0,
!> p'x <= V, with a = w V
subroutine lp_long(w, p, total, shares, leftover)
real(kind=dp), intent(in) :: w(:), p(:), total
integer, intent(out) :: shares(:)
real(kind=dp), intent(out) :: leftover
real(kind=dp), allocatable :: a(:), frac(:)
integer, allocatable :: order(:), ub(:), fl(:), x(:), best_x(:)
real(kind=dp) :: best
integer :: n, i, j, k
n = size(w)
a = max(w, 0.0_dp)*total
allocate (ub(n), fl(n), frac(n), x(n), best_x(n))
do i = 1, n
   fl(i) = floor(a(i)/p(i))
   frac(i) = a(i)/p(i) - fl(i)
   ub(i) = ceiling(a(i)/p(i)) ! more shares never lower the objective
end do
! expensive assets first: their choices matter most for the budget
order = [(i, i=1, n)]
do i = 2, n
   k = order(i)
   j = i - 1
   do while (j >= 1)
      if (p(order(j)) >= p(k)) exit
      order(j + 1) = order(j)
      j = j - 1
   end do
   order(j + 1) = k
end do
! start from the incumbent of floors plus a greedy use of the remainder
best_x = fl
do i = 1, n
   k = order(i)
   if (best_x(k) < ub(k) .and. p(k) <= total - sum(best_x*p)) best_x(k) = best_x(k) + 1
end do
best = objective(best_x)
x = 0
call search(1, 0.0_dp, total)
shares = best_x
leftover = total - sum(shares*p)
contains

real(kind=dp) function objective(xx)
integer, intent(in) :: xx(:)
objective = sum(abs(a - p*xx)) + (total - sum(p*xx))
end function objective

!> lower bound for the assets order(k:) with budget r: each dollar spent on the
!> first fl shares lowers the cost by 2, on the extra share by 2*frac
real(kind=dp) function bound(k, r)
integer, intent(in) :: k
real(kind=dp), intent(in) :: r
real(kind=dp) :: cap_a, spend, rem, gain
real(kind=dp), allocatable :: rat(:), cost(:)
integer :: m, ii, jj, mm, kk
cap_a = 0.0_dp
do ii = k, n
   cap_a = cap_a + fl(order(ii))*p(order(ii))
end do
spend = min(r, cap_a)
gain = 2.0_dp*spend
rem = r - spend
m = n - k + 1
if (rem > 0.0_dp .and. m > 0) then
   rat = [(2.0_dp*frac(order(ii)), ii=k, n)]
   cost = [(p(order(ii)), ii=k, n)]
   ! fractional knapsack over the extra shares, best ratio first
   do mm = 1, m
      jj = maxloc(rat, dim=1)
      if (rat(jj) <= 0.0_dp) exit
      kk = order(k + jj - 1)
      if (ub(kk) <= fl(kk)) then
         rat(jj) = -1.0_dp
         cycle
      end if
      spend = min(rem, cost(jj))
      gain = gain + rat(jj)*spend
      rem = rem - spend
      rat(jj) = -1.0_dp
      if (rem <= 0.0_dp) exit
   end do
end if
bound = sum(a(order(k:n))) + r - gain
end function bound

recursive subroutine search(k, cost, r)
integer, intent(in) :: k
real(kind=dp), intent(in) :: cost, r
integer :: i, xi, xmax
real(kind=dp) :: c
if (k > n) then
   c = cost + r
   if (c < best - 1.0e-9_dp) then
      best = c
      best_x = x
   end if
   return
end if
i = order(k)
xmax = min(ub(i), floor(r/p(i)))
if (k == n) then ! the best choice for the last asset is direct
   x(i) = xmax
   call search(k + 1, cost + abs(a(i) - p(i)*xmax), r - p(i)*xmax)
   x(i) = 0
   return
end if
do xi = xmax, 0, -1
   c = cost + abs(a(i) - p(i)*xi)
   if (c + bound(k + 1, r - p(i)*xi) >= best - 1.0e-9_dp) cycle
   x(i) = xi
   call search(k + 1, c, r - p(i)*xi)
end do
x(i) = 0
end subroutine search
end subroutine lp_long

!> root mean square difference between the target weights and the weights of
!> the allocation
function allocation_rmse_error(self, verbose) result(rmse)
class(discrete_allocation), intent(in) :: self
logical, intent(in), optional :: verbose
real(kind=dp) :: rmse
real(kind=dp) :: portfolio_val, aw, sse
integer :: i
logical :: verb
verb = .false.
if (present(verbose)) verb = verbose
portfolio_val = sum(self%allocation*self%latest_prices)
sse = 0.0_dp
do i = 1, size(self%weights)
   aw = self%allocation(i)*self%latest_prices(i)/portfolio_val
   sse = sse + (self%weights(i) - aw)**2
   if (verb) write (output_unit, '(a)') trim(self%tickers(i))//': allocated '//fixed(aw, 3)// &
      ', desired '//fixed(self%weights(i), 3)
end do
rmse = sqrt(sse/size(self%weights))
if (verb) write (output_unit, '(a)') 'Allocation has RMSE: '//fixed(rmse, 3)
end function allocation_rmse_error

end module pfo_discrete_allocation
