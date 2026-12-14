!> Helpers for the tests: the reference values written by tools/make_reference.py
!> (PyPortfolioOpt's results) and comparisons against them.
module pfo_test_utils
use pfo_kinds, only: dp, is_nan
use pfo_io, only: read_csv_table, label_len, align_to_labels
implicit none
private
public :: load_reference, ref, check, check_true, finish_tests, load_stock_data, &
   load_spy_aligned, ref_matrix, nfail

type :: ref_entry
   character(len=:), allocatable :: name
   real(kind=dp), allocatable :: values(:)
end type ref_entry

type(ref_entry), allocatable, save :: entries(:)
integer, save :: nfail = 0, npass = 0

contains

subroutine load_reference(filename)
character(len=*), intent(in), optional :: filename
character(len=:), allocatable :: fname
character(len=200000) :: line
character(len=200) :: name
integer :: unit, ios, n, count_lines, k
fname = 'test/reference.txt'
if (present(filename)) fname = filename
open (newunit=unit, file=fname, status='old', action='read')
count_lines = 0
do
   read (unit, '(a)', iostat=ios) line
   if (ios /= 0) exit
   count_lines = count_lines + 1
end do
rewind (unit)
allocate (entries(count_lines))
do k = 1, count_lines
   read (unit, '(a)') line
   read (line, *) name, n
   entries(k)%name = trim(name)
   allocate (entries(k)%values(n))
   read (line, *) name, n, entries(k)%values
end do
close (unit)
end subroutine load_reference

!> reference values with the given name
function ref(name) result(v)
character(len=*), intent(in) :: name
real(kind=dp), allocatable :: v(:)
integer :: k
do k = 1, size(entries)
   if (entries(k)%name == name) then
      v = entries(k)%values
      return
   end if
end do
write (*, '(a)') 'reference value not found: '//name
error stop 2
end function ref

!> a reference matrix written row by row (numpy order)
function ref_matrix(name, n) result(a)
character(len=*), intent(in) :: name
integer, intent(in) :: n
real(kind=dp), allocatable :: a(:, :)
real(kind=dp), allocatable :: v(:)
v = ref(name)
a = transpose(reshape(v, [size(v)/n, n]))
end function ref_matrix

!> compare actual with the reference values: |a - r| <= atol + rtol*|r|
subroutine check(name, actual, atol, rtol, expected)
character(len=*), intent(in) :: name
real(kind=dp), intent(in) :: actual(:)
real(kind=dp), intent(in), optional :: atol, rtol
real(kind=dp), intent(in), optional :: expected(:)
real(kind=dp), allocatable :: r(:)
real(kind=dp) :: at, rt, err
logical :: ok
at = 1.0e-8_dp
if (present(atol)) at = atol
rt = 0.0_dp
if (present(rtol)) rt = rtol
if (present(expected)) then
   r = expected
else
   r = ref(name)
end if
if (size(r) /= size(actual)) then
   write (*, '(a,i0,a,i0)') 'FAIL '//name//': size ', size(actual), ' expected ', size(r)
   nfail = nfail + 1
   return
end if
ok = all(abs(actual - r) <= at + rt*abs(r) .or. (is_nan(actual) .and. is_nan(r)))
err = maxval(abs(actual - r), mask=.not. (is_nan(actual) .or. is_nan(r)))
if (.not. any(.not. (is_nan(actual) .or. is_nan(r)))) err = 0.0_dp
if (ok) then
   npass = npass + 1
   write (*, '(a,es9.2)') 'pass '//name//'  max abs diff ', err
else
   nfail = nfail + 1
   write (*, '(a,es9.2)') 'FAIL '//name//'  max abs diff ', err
   if (size(r) <= 25) then
      write (*, '(a,*(f11.6))') '   actual  ', actual
      write (*, '(a,*(f11.6))') '   expected', r
   end if
end if
end subroutine check

subroutine check_true(name, cond)
character(len=*), intent(in) :: name
logical, intent(in) :: cond
if (cond) then
   npass = npass + 1
   write (*, '(a)') 'pass '//name
else
   nfail = nfail + 1
   write (*, '(a)') 'FAIL '//name
end if
end subroutine check_true

subroutine finish_tests()
write (*, '(/,i0,a,i0,a)') npass, ' passed, ', nfail, ' failed'
if (nfail > 0) error stop 1
end subroutine finish_tests

!> data/stock_prices.csv
subroutine load_stock_data(dates, tickers, prices)
character(len=label_len), allocatable, intent(out) :: dates(:), tickers(:)
real(kind=dp), allocatable, intent(out) :: prices(:, :)
call read_csv_table('data/stock_prices.csv', dates, tickers, prices)
end subroutine load_stock_data

!> SPY prices aligned to the given dates (NaN where missing)
subroutine load_spy_aligned(dates, spy)
character(len=*), intent(in) :: dates(:)
real(kind=dp), allocatable, intent(out) :: spy(:)
character(len=label_len), allocatable :: d(:), c(:)
real(kind=dp), allocatable :: v(:, :)
call read_csv_table('data/spy_prices.csv', d, c, v)
spy = align_to_labels(dates, d, v(:, 1))
end subroutine load_spy_aligned

end module pfo_test_utils
