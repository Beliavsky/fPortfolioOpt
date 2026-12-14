!> A small builder for dense quadratic and linear programs
!>
!>     minimize    0.5 x'Hx + f'x
!>     subject to  lb <= x <= ub,   lo <= A x <= hi
!>
!> Small problems are solved by daqp-fortran (https://github.com/jacobwilliams/daqp-fortran,
!> MIT license, Copyright (c) 2026 Jacob Williams and (c) 2022 Daniel Arnstrom), a dual
!> active-set solver that is exact and fast for dense problems; a positive semidefinite
!> H (including H = 0, an LP) is handled by daqp's proximal-point outer loop. Large
!> sparse problems (CVaR, CDaR, semivariance: thousands of variables) are solved by
!> the interior-point method of pfo_ipm. This module takes the place of cvxpy in
!> PyPortfolioOpt.
module pfo_qp
use pfo_kinds, only: dp, is_finite
use pfo_ipm, only: ipm_solve, ipm_optimal
use daqp_module, only: daqp_type, daqp_inf, daqp_success, daqp_optimal, daqp_soft_optimal, &
   daqp_optimal_inexact, daqp_wp
implicit none
private
public :: qp_problem, qp_inf, qp_status_message, lp_regularization, ipm_threshold

real(kind=dp), parameter :: qp_inf = 1.0e30_dp !< "infinity" in bounds and constraint rows

!> A linear program is solved as the QP with H = lp_regularization * I. For a small
!> enough value this gives an exact solution of the LP (the solution of least norm,
!> Mangasarian's exact regularization), in one strictly convex QP instead of daqp's
!> proximal-point loop. Set it to 0 to use the proximal-point loop.
real(kind=dp), save :: lp_regularization = 0.0_dp

!> with method "auto", problems with at least this many variables use the
!> interior-point method
integer, save :: ipm_threshold = 200

type :: qp_problem
   integer :: nx = 0                       !< number of variables
   integer :: m = 0                        !< number of general constraint rows
   real(kind=dp), allocatable :: h(:, :)   !< Hessian (nx, nx)
   real(kind=dp), allocatable :: f(:)      !< linear term (nx)
   real(kind=dp), allocatable :: lb(:), ub(:) !< bounds on x
   real(kind=dp), allocatable :: a(:, :)   !< constraint rows (capacity, nx)
   real(kind=dp), allocatable :: lo(:), hi(:)
   real(kind=dp) :: const = 0.0_dp         !< constant added to the objective value
   logical :: quadratic = .false.          !< .true. once a nonzero H term was added
   ! results
   real(kind=dp), allocatable :: x(:)
   real(kind=dp) :: fval = 0.0_dp           !< objective value at x, including const
   integer :: status = 0                    !< daqp exit status
   integer :: iterations = 0
   character(len=8) :: method = 'auto'    !< "auto", "daqp" or "ipm"
   character(len=8) :: solver_used = ''
contains
   procedure :: init => qp_init
   procedure :: add_row => qp_add_row
   procedure :: add_rows => qp_add_rows
   procedure :: add_hessian => qp_add_hessian
   procedure :: solve => qp_solve
   procedure :: objective => qp_objective
   procedure :: success => qp_success
end type qp_problem

contains

!> start a problem with nx free variables and no objective
subroutine qp_init(self, nx)
class(qp_problem), intent(inout) :: self
integer, intent(in) :: nx
self%nx = nx
self%m = 0
if (allocated(self%h)) deallocate (self%h)
if (allocated(self%a)) deallocate (self%a, self%lo, self%hi)
if (allocated(self%x)) deallocate (self%x)
allocate (self%h(nx, nx), self%f(nx), self%lb(nx), self%ub(nx))
self%h = 0.0_dp
self%f = 0.0_dp
self%lb = -qp_inf
self%ub = qp_inf
self%const = 0.0_dp
self%quadratic = .false.
allocate (self%a(16, nx), self%lo(16), self%hi(16))
end subroutine qp_init

!> add h to the Hessian block of the variables idx(:)
subroutine qp_add_hessian(self, h, idx)
class(qp_problem), intent(inout) :: self
real(kind=dp), intent(in) :: h(:, :)
integer, intent(in) :: idx(:)
self%h(idx, idx) = self%h(idx, idx) + h
if (any(h /= 0.0_dp)) self%quadratic = .true.
end subroutine qp_add_hessian

!> add the row lo <= a'x <= hi (use -qp_inf or qp_inf for a one-sided row);
!> a has nx elements
subroutine qp_add_row(self, a, lo, hi)
class(qp_problem), intent(inout) :: self
real(kind=dp), intent(in) :: a(:), lo, hi
real(kind=dp), allocatable :: tmp(:, :), t1(:)
integer :: cap
cap = size(self%lo)
if (self%m == cap) then
   allocate (tmp(2*cap, self%nx))
   tmp(1:cap, :) = self%a
   call move_alloc(tmp, self%a)
   allocate (t1(2*cap)); t1(1:cap) = self%lo; call move_alloc(t1, self%lo)
   allocate (t1(2*cap)); t1(1:cap) = self%hi; call move_alloc(t1, self%hi)
end if
self%m = self%m + 1
self%a(self%m, :) = a
self%lo(self%m) = clip_inf(lo)
self%hi(self%m) = clip_inf(hi)
end subroutine qp_add_row

!> add the rows lo(i) <= a(i,:) x <= hi(i)
subroutine qp_add_rows(self, a, lo, hi)
class(qp_problem), intent(inout) :: self
real(kind=dp), intent(in) :: a(:, :), lo(:), hi(:)
real(kind=dp), allocatable :: tmp(:, :), t1(:)
integer :: cap, k, newcap
k = size(a, 1)
cap = size(self%lo)
if (self%m + k > cap) then
   newcap = max(2*cap, self%m + k)
   allocate (tmp(newcap, self%nx))
   tmp(1:self%m, :) = self%a(1:self%m, :)
   call move_alloc(tmp, self%a)
   allocate (t1(newcap)); t1(1:self%m) = self%lo(1:self%m); call move_alloc(t1, self%lo)
   allocate (t1(newcap)); t1(1:self%m) = self%hi(1:self%m); call move_alloc(t1, self%hi)
end if
self%a(self%m + 1:self%m + k, :) = a
self%lo(self%m + 1:self%m + k) = clip_inf(lo)
self%hi(self%m + 1:self%m + k) = clip_inf(hi)
self%m = self%m + k
end subroutine qp_add_rows

elemental function clip_inf(x) result(y)
real(kind=dp), intent(in) :: x
real(kind=dp) :: y
if (.not. is_finite(x)) then
   y = sign(qp_inf, x)
else
   y = max(-qp_inf, min(qp_inf, x))
end if
end function clip_inf

!> objective value 0.5 x'Hx + f'x + const
real(kind=dp) function qp_objective(self, x)
class(qp_problem), intent(in) :: self
real(kind=dp), intent(in) :: x(:)
qp_objective = 0.5_dp*dot_product(x, matmul(self%h, x)) + dot_product(self%f, x) + self%const
end function qp_objective

logical function qp_success(self)
class(qp_problem), intent(in) :: self
qp_success = self%status == daqp_optimal .or. self%status == daqp_soft_optimal &
   .or. self%status == daqp_optimal_inexact
end function qp_success

!> solve the problem; ok is .true. if daqp reports a solution
subroutine qp_solve(self, ok)
class(qp_problem), intent(inout) :: self
logical, intent(out) :: ok
type(daqp_type) :: solver
real(kind=daqp_wp), allocatable :: bu(:), bl(:), lam(:), amat(:, :)
integer :: istat, mtot, i
logical :: regularized
if (self%method == 'ipm' .or. (self%method == 'auto' .and. self%nx >= ipm_threshold)) then
   if (allocated(self%x)) deallocate (self%x)
   allocate (self%x(self%nx))
   call ipm_solve(self%h, self%f, self%lb, self%ub, self%a(1:self%m, :), self%lo(1:self%m), &
      self%hi(1:self%m), self%x, istat, self%iterations)
   self%solver_used = 'ipm'
   if (istat == ipm_optimal) then
      self%status = daqp_optimal
   else
      self%status = istat
   end if
   ok = self%success()
   if (ok) self%fval = self%objective(self%x)
   return
end if
self%solver_used = 'daqp'
regularized = .false.
mtot = self%nx + self%m
allocate (bu(mtot), bl(mtot), lam(mtot))
bu(1:self%nx) = to_daqp(self%ub)
bl(1:self%nx) = to_daqp(self%lb)
bu(self%nx + 1:) = to_daqp(self%hi(1:self%m))
bl(self%nx + 1:) = to_daqp(self%lo(1:self%m))
amat = self%a(1:self%m, :)
if (allocated(self%x)) deallocate (self%x)
allocate (self%x(self%nx))
self%x = 0.0_dp
if (.not. self%quadratic .and. lp_regularization > 0.0_dp) then
   do i = 1, self%nx
      self%h(i, i) = lp_regularization
   end do
   self%quadratic = .true.
   regularized = .true.
end if
if (self%quadratic) then
   if (self%m > 0) then
      call solver%setup(H=self%h, f=self%f, A=amat, bupper=bu, blower=bl, istat=istat, &
         ms=self%nx)
   else
      call solver%setup(H=self%h, f=self%f, bupper=bu, blower=bl, istat=istat, ms=self%nx)
   end if
else
   if (self%m > 0) then
      call solver%setup(f=self%f, A=amat, bupper=bu, blower=bl, istat=istat, ms=self%nx)
   else
      call solver%setup(f=self%f, bupper=bu, blower=bl, istat=istat, ms=self%nx)
   end if
end if
if (istat /= daqp_success) then
   self%status = istat
   ok = .false.
   return
end if
call solver%solve(self%x, lam, istat)
self%status = istat
self%iterations = solver%iter
ok = self%success()
call solver%destroy()
if (regularized) then ! restore the LP
   do i = 1, self%nx
      self%h(i, i) = 0.0_dp
   end do
   self%quadratic = .false.
end if
if (ok) self%fval = self%objective(self%x)
end subroutine qp_solve

elemental function to_daqp(x) result(y)
real(kind=dp), intent(in) :: x
real(kind=daqp_wp) :: y
if (x >= qp_inf) then
   y = daqp_inf
else if (x <= -qp_inf) then
   y = -daqp_inf
else
   y = x
end if
end function to_daqp

!> describe a daqp exit status
function qp_status_message(status) result(msg)
integer, intent(in) :: status
character(len=:), allocatable :: msg
select case (status)
case (1); msg = 'optimal'
case (2); msg = 'soft optimal'
case (4); msg = 'optimal (inexact)'
case (-1); msg = 'infeasible'
case (-2); msg = 'cycling'
case (-3); msg = 'unbounded'
case (-4); msg = 'iteration limit'
case (-5); msg = 'nonconvex'
case (-6); msg = 'overdetermined'
case (-7); msg = 'time limit'
case default; msg = 'error'
end select
end function qp_status_message

end module pfo_qp
