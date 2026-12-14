!> Reading and writing the CSV files used with fPortfolioOpt.
!>
!> A table has a header line and a label in the first column of every row, as
!> written by pandas.DataFrame.to_csv: prices indexed by date, covariance matrices
!> indexed by ticker. Empty fields (missing prices) are read as NaN.
module pfo_io
use pfo_kinds, only: dp, nan, is_nan, raise_error, pfo_io_error
implicit none
private
public :: read_csv_table, write_csv_table, read_csv_series, split_csv_line, label_len, &
   align_to_labels

integer, parameter :: label_len = 32 !< length of row and column labels

contains

!> split a line at commas (no quoting is supported)
subroutine split_csv_line(line, fields)
character(len=*), intent(in) :: line
character(len=label_len), allocatable, intent(out) :: fields(:)
integer :: i, n, start, k
n = 1
do i = 1, len_trim(line)
   if (line(i:i) == ',') n = n + 1
end do
allocate (fields(n))
start = 1
k = 0
do i = 1, len_trim(line) + 1
   if (i > len_trim(line)) then
      k = k + 1
      fields(k) = adjustl(line(start:len_trim(line)))
   else if (line(i:i) == ',') then
      k = k + 1
      fields(k) = adjustl(line(start:i - 1))
      start = i + 1
   end if
end do
end subroutine split_csv_line

!> read a full line of any length
subroutine read_line(unit, line, iostat)
integer, intent(in) :: unit
character(len=:), allocatable, intent(out) :: line
integer, intent(out) :: iostat
character(len=4096) :: buf
integer :: nread
line = ''
do
   read (unit, '(a)', advance='no', iostat=iostat, size=nread) buf
   line = line//buf(1:nread)
   if (iostat /= 0) exit
end do
if (is_iostat_eor_(iostat)) iostat = 0
! remove a carriage return left by Windows line endings
if (len(line) > 0) then
   if (line(len(line):len(line)) == achar(13)) line = line(1:len(line) - 1)
end if
end subroutine read_line

logical function is_iostat_eor_(iostat)
use, intrinsic :: iso_fortran_env, only: iostat_eor
integer, intent(in) :: iostat
is_iostat_eor_ = (iostat == iostat_eor)
end function is_iostat_eor_

!> read a CSV table: row_labels(nrow), col_labels(ncol) and values(nrow, ncol)
subroutine read_csv_table(filename, row_labels, col_labels, values, stat)
character(len=*), intent(in) :: filename
character(len=label_len), allocatable, intent(out) :: row_labels(:), col_labels(:)
real(kind=dp), allocatable, intent(out) :: values(:, :)
integer, intent(out), optional :: stat
character(len=:), allocatable :: line
character(len=label_len), allocatable :: fields(:)
integer :: unit, ios, nrow, ncol, i, j
open (newunit=unit, file=filename, status='old', action='read', iostat=ios)
if (ios /= 0) then
   call raise_error(pfo_io_error, 'cannot open '//trim(filename), stat)
   return
end if
call read_line(unit, line, ios)
call split_csv_line(line, fields)
ncol = size(fields) - 1
col_labels = fields(2:)
nrow = 0
do
   call read_line(unit, line, ios)
   if (ios /= 0) exit
   if (len_trim(line) > 0) nrow = nrow + 1
end do
rewind (unit)
call read_line(unit, line, ios)
allocate (row_labels(nrow), values(nrow, ncol))
i = 0
do
   call read_line(unit, line, ios)
   if (ios /= 0) exit
   if (len_trim(line) == 0) cycle
   i = i + 1
   call split_csv_line(line, fields)
   row_labels(i) = fields(1)
   do j = 1, ncol
      values(i, j) = nan()
      if (j + 1 <= size(fields)) then
         if (len_trim(fields(j + 1)) > 0) then
            read (fields(j + 1), *, iostat=ios) values(i, j)
            if (ios /= 0) values(i, j) = nan()
         end if
      end if
   end do
end do
close (unit)
if (present(stat)) stat = 0
end subroutine read_csv_table

!> read a two-column CSV (label,value), e.g. a pandas Series; a header line
!> is skipped if its second field is not a number
subroutine read_csv_series(filename, labels, values, stat)
character(len=*), intent(in) :: filename
character(len=label_len), allocatable, intent(out) :: labels(:)
real(kind=dp), allocatable, intent(out) :: values(:)
integer, intent(out), optional :: stat
character(len=label_len), allocatable :: rl(:), cl(:)
real(kind=dp), allocatable :: v(:, :)
character(len=:), allocatable :: line
character(len=label_len), allocatable :: fields(:)
real(kind=dp) :: x
integer :: unit, ios, ios2
call read_csv_table(filename, rl, cl, v, stat)
if (.not. allocated(v)) return
! was the first line data rather than a header?
open (newunit=unit, file=filename, status='old', action='read')
call read_line(unit, line, ios)
close (unit)
call split_csv_line(line, fields)
ios2 = 1
if (size(fields) >= 2) read (fields(2), *, iostat=ios2) x
if (ios2 == 0) then
   labels = [character(len=label_len) :: fields(1), rl]
   values = [x, v(:, 1)]
else
   labels = rl
   values = v(:, 1)
end if
end subroutine read_csv_series

!> write a table in the format read by read_csv_table (NaN written as empty)
subroutine write_csv_table(filename, row_labels, col_labels, values, corner)
character(len=*), intent(in) :: filename
character(len=*), intent(in) :: row_labels(:), col_labels(:)
real(kind=dp), intent(in) :: values(:, :)
character(len=*), intent(in), optional :: corner
integer :: unit, i, j
character(len=32) :: buf
open (newunit=unit, file=filename, status='replace', action='write')
if (present(corner)) then
   write (unit, '(a)', advance='no') trim(corner)
end if
do j = 1, size(col_labels)
   write (unit, '(a)', advance='no') ','//trim(col_labels(j))
end do
write (unit, '(a)') ''
do i = 1, size(row_labels)
   write (unit, '(a)', advance='no') trim(row_labels(i))
   do j = 1, size(col_labels)
      if (is_nan(values(i, j))) then
         write (unit, '(a)', advance='no') ','
      else
         write (buf, '(es24.16e3)') values(i, j)
         write (unit, '(a)', advance='no') ','//trim(adjustl(buf))
      end if
   end do
   write (unit, '(a)') ''
end do
close (unit)
end subroutine write_csv_table

!> values of a series with labels src_labels, aligned to target_labels (a left
!> join, as pandas DataFrame.join(how="left")): NaN where a label is missing.
!> Sorted labels (such as ISO dates) are merged in linear time.
function align_to_labels(target_labels, src_labels, src_values) result(y)
character(len=*), intent(in) :: target_labels(:), src_labels(:)
real(kind=dp), intent(in) :: src_values(:)
real(kind=dp) :: y(size(target_labels))
integer :: i, j
logical :: sorted
sorted = .true.
do i = 2, size(src_labels)
   if (src_labels(i) < src_labels(i - 1)) sorted = .false.
end do
do i = 2, size(target_labels)
   if (target_labels(i) < target_labels(i - 1)) sorted = .false.
end do
y = nan()
if (sorted) then
   j = 1
   do i = 1, size(target_labels)
      do while (j <= size(src_labels))
         if (src_labels(j) >= target_labels(i)) exit
         j = j + 1
      end do
      if (j > size(src_labels)) exit
      if (src_labels(j) == target_labels(i)) y(i) = src_values(j)
   end do
else
   do i = 1, size(target_labels)
      do j = 1, size(src_labels)
         if (src_labels(j) == target_labels(i)) then
            y(i) = src_values(j)
            exit
         end if
      end do
   end do
end if
end function align_to_labels

end module pfo_io
