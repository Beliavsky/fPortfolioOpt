!> Dense linear algebra needed by fPortfolioOpt, written without LAPACK:
!> Cholesky factorization, LU solves, inverse, symmetric eigendecomposition
!> (cyclic Jacobi), pseudo-inverse and least squares.
module pfo_linalg
use pfo_kinds, only: dp
implicit none
private
public :: cholesky, is_positive_semidefinite, lu_solve, solve, inverse, eigh, pinv, lstsq, &
   eye, outer, diag_matrix, trace

interface solve
   module procedure solve_vec, solve_mat
end interface solve

contains

!> identity matrix of order n
pure function eye(n) result(a)
integer, intent(in) :: n
real(kind=dp) :: a(n, n)
integer :: i
a = 0.0_dp
do i = 1, n
   a(i, i) = 1.0_dp
end do
end function eye

pure function outer(x, y) result(a)
real(kind=dp), intent(in) :: x(:), y(:)
real(kind=dp) :: a(size(x), size(y))
integer :: j
do j = 1, size(y)
   a(:, j) = x*y(j)
end do
end function outer

pure function diag_matrix(d) result(a)
real(kind=dp), intent(in) :: d(:)
real(kind=dp) :: a(size(d), size(d))
integer :: i
a = 0.0_dp
do i = 1, size(d)
   a(i, i) = d(i)
end do
end function diag_matrix

pure real(kind=dp) function trace(a)
real(kind=dp), intent(in) :: a(:, :)
integer :: i
trace = 0.0_dp
do i = 1, min(size(a, 1), size(a, 2))
   trace = trace + a(i, i)
end do
end function trace

!> Cholesky factorization a = l l^T. ok is false if a pivot is not positive
!> (or is NaN), as with LAPACK dpotrf.
pure subroutine cholesky(a, l, ok)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), intent(out) :: l(:, :)
logical, intent(out) :: ok
integer :: n, j, i
real(kind=dp) :: s
n = size(a, 1)
l = 0.0_dp
ok = .true.
do j = 1, n
   s = a(j, j) - sum(l(j, 1:j - 1)**2)
   if (.not. (s > 0.0_dp)) then
      ok = .false.
      return
   end if
   l(j, j) = sqrt(s)
   do i = j + 1, n
      l(i, j) = (a(i, j) - sum(l(i, 1:j - 1)*l(j, 1:j - 1)))/l(j, j)
   end do
end do
end subroutine cholesky

!> numpy-style test used by PyPortfolioOpt: Cholesky of a + 1e-16 I succeeds
logical function is_positive_semidefinite(a)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: l(:, :)
allocate (l(size(a, 1), size(a, 1)))
call cholesky(a + 1.0e-16_dp*eye(size(a, 1)), l, is_positive_semidefinite)
end function is_positive_semidefinite

!> solve a x = b for several right-hand sides by LU with partial pivoting.
!> ok is false if a is (numerically) singular.
subroutine lu_solve(a, b, x, ok)
real(kind=dp), intent(in) :: a(:, :), b(:, :)
real(kind=dp), intent(out) :: x(:, :)
logical, intent(out) :: ok
real(kind=dp), allocatable :: lu(:, :), row(:)
real(kind=dp) :: piv, amax
integer :: n, k, p, i
integer, allocatable :: perm(:)
n = size(a, 1)
lu = a
x = b
allocate (perm(n), row(n))
ok = .true.
amax = maxval(abs(a))
do k = 1, n
   p = k - 1 + maxloc(abs(lu(k:n, k)), dim=1)
   if (abs(lu(p, k)) <= epsilon(1.0_dp)*amax*n .or. amax == 0.0_dp) then
      ok = .false.
      return
   end if
   if (p /= k) then
      row = lu(k, :); lu(k, :) = lu(p, :); lu(p, :) = row
      row(1:size(x, 2)) = x(k, :); x(k, :) = x(p, :); x(p, :) = row(1:size(x, 2))
   end if
   piv = lu(k, k)
   do i = k + 1, n
      lu(i, k) = lu(i, k)/piv
      if (lu(i, k) /= 0.0_dp) then
         lu(i, k + 1:n) = lu(i, k + 1:n) - lu(i, k)*lu(k, k + 1:n)
         x(i, :) = x(i, :) - lu(i, k)*x(k, :)
      end if
   end do
end do
do k = n, 1, -1
   x(k, :) = (x(k, :) - matmul(lu(k, k + 1:n), x(k + 1:n, :)))/lu(k, k)
end do
end subroutine lu_solve

!> numpy.linalg.solve with a fallback to least squares if a is singular
function solve_vec(a, b) result(x)
real(kind=dp), intent(in) :: a(:, :), b(:)
real(kind=dp) :: x(size(a, 2))
real(kind=dp) :: xm(size(a, 2), 1)
logical :: ok
call lu_solve(a, reshape(b, [size(b), 1]), xm, ok)
if (ok) then
   x = xm(:, 1)
else
   x = lstsq(a, b)
end if
end function solve_vec

function solve_mat(a, b) result(x)
real(kind=dp), intent(in) :: a(:, :), b(:, :)
real(kind=dp) :: x(size(a, 2), size(b, 2))
logical :: ok
integer :: j
call lu_solve(a, b, x, ok)
if (.not. ok) then
   do j = 1, size(b, 2)
      x(:, j) = lstsq(a, b(:, j))
   end do
end if
end function solve_mat

!> inverse of a square matrix (pseudo-inverse if it is singular)
function inverse(a) result(ainv)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp) :: ainv(size(a, 1), size(a, 1))
logical :: ok
call lu_solve(a, eye(size(a, 1)), ainv, ok)
if (.not. ok) ainv = pinv(a)
end function inverse

!> eigenvalues (ascending) and eigenvectors (columns of v) of a symmetric matrix,
!> by the cyclic Jacobi method
subroutine eigh(a, w, v)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), intent(out) :: w(:), v(:, :)
real(kind=dp), allocatable :: b(:, :), col(:)
real(kind=dp) :: off, theta, t, c, s, app, aqq, apq, tmp, scale
integer :: n, p, q, sweep, k, i
n = size(a, 1)
b = 0.5_dp*(a + transpose(a))
v = eye(n)
scale = max(sqrt(sum(b**2)), tiny(1.0_dp))
do sweep = 1, 100
   off = 0.0_dp
   do q = 2, n
      off = off + sum(b(1:q - 1, q)**2)
   end do
   if (sqrt(off) <= 1.0e-15_dp*scale) exit
   do p = 1, n - 1
      do q = p + 1, n
         apq = b(p, q)
         if (abs(apq) <= tiny(1.0_dp)) cycle
         app = b(p, p)
         aqq = b(q, q)
         theta = (aqq - app)/(2.0_dp*apq)
         t = sign(1.0_dp, theta)/(abs(theta) + sqrt(theta**2 + 1.0_dp))
         c = 1.0_dp/sqrt(t**2 + 1.0_dp)
         s = t*c
         do k = 1, n
            tmp = b(k, p)
            b(k, p) = c*tmp - s*b(k, q)
            b(k, q) = s*tmp + c*b(k, q)
         end do
         do k = 1, n
            tmp = b(p, k)
            b(p, k) = c*tmp - s*b(q, k)
            b(q, k) = s*tmp + c*b(q, k)
         end do
         do k = 1, n
            tmp = v(k, p)
            v(k, p) = c*tmp - s*v(k, q)
            v(k, q) = s*tmp + c*v(k, q)
         end do
      end do
   end do
end do
do i = 1, n
   w(i) = b(i, i)
end do
! sort ascending (insertion sort, n is small)
allocate (col(n))
do i = 2, n
   tmp = w(i)
   col = v(:, i)
   k = i - 1
   do while (k >= 1)
      if (w(k) <= tmp) exit
      w(k + 1) = w(k)
      v(:, k + 1) = v(:, k)
      k = k - 1
   end do
   w(k + 1) = tmp
   v(:, k + 1) = col
end do
end subroutine eigh

!> Moore-Penrose pseudo-inverse, through the eigendecomposition of a^T a
function pinv(a) result(ap)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp) :: ap(size(a, 2), size(a, 1))
real(kind=dp), allocatable :: w(:), v(:, :), ata(:, :), d(:)
real(kind=dp) :: tol
integer :: n, i
n = size(a, 2)
allocate (w(n), v(n, n), d(n))
if (size(a, 1) == n) then
   if (all(a == transpose(a))) then ! symmetric: use its own eigendecomposition
      call eigh(a, w, v)
      tol = maxval(abs(w))*n*epsilon(1.0_dp)
      do i = 1, n
         if (abs(w(i)) > tol) then
            d(i) = 1.0_dp/w(i)
         else
            d(i) = 0.0_dp
         end if
      end do
      ap = matmul(v, matmul(diag_matrix(d), transpose(v)))
      return
   end if
end if
ata = matmul(transpose(a), a)
call eigh(ata, w, v)
tol = maxval(abs(w))*max(size(a, 1), n)*epsilon(1.0_dp)
do i = 1, n
   if (w(i) > tol) then
      d(i) = 1.0_dp/w(i)
   else
      d(i) = 0.0_dp
   end if
end do
do i = 1, n
   v(:, i) = v(:, i)*sqrt(d(i))
end do
ap = matmul(matmul(v, transpose(v)), transpose(a))
end function pinv

!> minimum-norm least-squares solution of a x = b
function lstsq(a, b) result(x)
real(kind=dp), intent(in) :: a(:, :), b(:)
real(kind=dp) :: x(size(a, 2))
x = matmul(pinv(a), b)
end function lstsq

end module pfo_linalg
