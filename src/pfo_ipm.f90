!> A primal-dual interior-point method (Mehrotra's predictor-corrector) for
!> large, sparse convex quadratic and linear programs
!>
!>     minimize    0.5 x'Hx + f'x
!>     subject to  lb <= x <= ub,   lo <= A x <= hi
!>
!> such as the CVaR and CDaR programs, which have a few dense columns (the
!> weights) and many sparse ones. Inequality rows get slack variables, so the
!> constraints are Abar z = b with bounds on z. The Newton systems are solved by
!> block elimination: the sparse columns, whose Hessian must be diagonal, are
!> eliminated first; the rows that contain sparse columns form a sparse positive
!> definite matrix M, factored by a banded Cholesky after a reverse Cuthill-McKee
!> ordering; what is left is a small dense system for the dense columns and the
!> rows that contain only dense columns.
module pfo_ipm
use pfo_kinds, only: dp
implicit none
private
public :: ipm_solve, ipm_optimal, ipm_max_iter, ipm_failed, ipm_verbose

integer, parameter :: ipm_optimal = 1, ipm_max_iter = -4, ipm_failed = -9
real(kind=dp), parameter :: big = 1.0e20_dp
logical, save :: ipm_verbose = .false. !< print the progress of each iteration

!> a sparse column: row indices and values
type :: sparse_col
   integer, allocatable :: r(:)
   real(kind=dp), allocatable :: v(:)
end type sparse_col

contains

!> solve the problem; x is the solution, status ipm_optimal on success
subroutine ipm_solve(h, f, lb_in, ub_in, a, lo, hi, x, status, iterations, tol)
real(kind=dp), intent(in) :: h(:, :), f(:), lb_in(:), ub_in(:), a(:, :), lo(:), hi(:)
real(kind=dp), intent(out) :: x(:)
integer, intent(out) :: status, iterations
real(kind=dp), intent(in), optional :: tol
! problem in standard form: variables z = [x, slacks], Abar z = b
integer :: nx, m, ns, nz, i, j, k, it, nd, nsp, m1, m2, bw
integer, allocatable :: slack_row(:), dense_cols(:), sparse_cols(:), is_dense(:), rows1(:), &
   rows2(:), row_pos(:), row2_pos(:), perm(:), iperm(:)
type(sparse_col), allocatable :: col(:)
real(kind=dp), allocatable :: b(:), c(:), lb(:), ub(:), hd(:), z(:), y(:), zl(:), zu(:), &
   tl(:), tu(:), sig(:), kdiag(:), rd(:), rp(:), dz(:), dy(:), dzl(:), dzu(:), &
   dz_a(:), dzl_a(:), dzu_a(:), corr_l(:), corr_u(:), ad(:, :), hdd(:, :), band(:, :), &
   s_mat(:, :), minv_b(:, :), bmat(:, :), ad1p(:, :)
integer, allocatable :: s_piv(:)
logical, allocatable :: has_l(:), has_u(:)
real(kind=dp) :: mu, mu_aff, sigma, alpha_p, alpha_d, alpha, eps, nrm_b, nrm_c, pobj, gap, &
   rp_nrm, rd_nrm, delta, sc
integer :: nb
logical :: ok
eps = 1.0e-9_dp
if (present(tol)) eps = tol
nx = size(f)
m = size(lo)
status = ipm_failed
iterations = 0
! slacks for inequality rows, b = rhs of equality rows
allocate (slack_row(m), b(m))
ns = 0
b = 0.0_dp
do i = 1, m
   if (lo(i) == hi(i)) then
      slack_row(i) = 0
      b(i) = lo(i)
   else
      ns = ns + 1
      slack_row(i) = nx + ns
   end if
end do
nz = nx + ns
allocate (lb(nz), ub(nz), c(nz), hd(nz))
lb(1:nx) = lb_in
ub(1:nx) = ub_in
c = 0.0_dp
c(1:nx) = f
do i = 1, m
   if (slack_row(i) > 0) then
      lb(slack_row(i)) = lo(i)
      ub(slack_row(i)) = hi(i)
   end if
end do
has_l = lb > -big
has_u = ub < big
! columns: dense if many nonzeros or coupled through H
allocate (col(nz), is_dense(nz))
is_dense = 0
do j = 1, nx
   col(j)%r = pack([(i, i=1, m)], a(:, j) /= 0.0_dp)
   col(j)%v = pack(a(:, j), a(:, j) /= 0.0_dp)
   if (size(col(j)%r) > max(10, m/20)) is_dense(j) = 1
   if (any(h(:, j) /= 0.0_dp .and. [(i /= j, i=1, nx)])) is_dense(j) = 1
end do
do i = 1, m
   if (slack_row(i) > 0) then
      col(slack_row(i))%r = [i]
      col(slack_row(i))%v = [-1.0_dp]
   end if
end do
hd = 0.0_dp
do j = 1, nx
   hd(j) = h(j, j)
end do
dense_cols = pack([(j, j=1, nz)], is_dense == 1)
sparse_cols = pack([(j, j=1, nz)], is_dense == 0)
nd = size(dense_cols)
nsp = size(sparse_cols)
! R1: rows with a few sparse columns; R2: rows with none, or with many (such as a
! CVaR constraint), which join the small dense system
block
   integer :: cnt(m)
   cnt = 0
   do k = 1, nsp
      cnt(col(sparse_cols(k))%r) = cnt(col(sparse_cols(k))%r) + 1
   end do
   rows1 = pack([(i, i=1, m)], cnt > 0 .and. cnt <= max(10, m/20))
   rows2 = pack([(i, i=1, m)], .not. (cnt > 0 .and. cnt <= max(10, m/20)))
end block
m1 = size(rows1)
m2 = size(rows2)
allocate (row_pos(m), row2_pos(m))
row_pos = 0
row2_pos = 0
do k = 1, m1
   row_pos(rows1(k)) = k
end do
do k = 1, m2
   row2_pos(rows2(k)) = k
end do
! dense part of Abar (m, nd) and of H (nd, nd)
allocate (ad(m, nd), hdd(nd, nd))
ad = 0.0_dp
do k = 1, nd
   j = dense_cols(k)
   ad(col(j)%r, k) = col(j)%v
end do
do k = 1, nd
   do i = 1, nd
      if (dense_cols(i) <= nx .and. dense_cols(k) <= nx) then
         hdd(i, k) = h(dense_cols(i), dense_cols(k))
      else
         hdd(i, k) = 0.0_dp
      end if
   end do
end do
! ordering of the R1 rows for a small bandwidth of M
call rcm_order(m1, nsp, sparse_cols, col, row_pos, perm, bw)
iperm = perm ! iperm(row of R1) = its position in the new order
allocate (band(0:bw, m1))
! the dense columns of the R1 rows, in the new order
allocate (ad1p(m1, nd))
do k = 1, m1
   ad1p(iperm(k), :) = ad(rows1(k), :)
end do
! fixed variables: give them a tiny width
where (has_l .and. has_u .and. ub - lb < 1.0e-12_dp)
   lb = lb - 1.0e-9_dp
   ub = ub + 1.0e-9_dp
end where
! starting point
allocate (z(nz), y(m), zl(nz), zu(nz), tl(nz), tu(nz))
do j = 1, nz
   if (has_l(j) .and. has_u(j)) then
      z(j) = 0.5_dp*(lb(j) + ub(j))
      if (ub(j) - lb(j) <= 0.0_dp) z(j) = lb(j)
   else if (has_l(j)) then
      z(j) = lb(j) + 1.0_dp
   else if (has_u(j)) then
      z(j) = ub(j) - 1.0_dp
   else
      z(j) = 0.0_dp
   end if
end do
y = 0.0_dp
zl = merge(1.0_dp, 0.0_dp, has_l)
zu = merge(1.0_dp, 0.0_dp, has_u)
nb = count(has_l) + count(has_u)
nrm_b = 1.0_dp
if (m > 0) nrm_b = 1.0_dp + maxval(abs(b))
nrm_c = 1.0_dp + maxval(abs(c))
delta = 1.0e-11_dp
allocate (sig(nz), kdiag(nz), rd(nz), rp(m), dz(nz), dy(m), dzl(nz), dzu(nz), dz_a(nz), &
   dzl_a(nz), dzu_a(nz), corr_l(nz), corr_u(nz))
do it = 1, 200
   iterations = it
   where (has_l)
      tl = max(z - lb, 1.0e-300_dp)
   elsewhere
      tl = 1.0_dp
   end where
   where (has_u)
      tu = max(ub - z, 1.0e-300_dp)
   elsewhere
      tu = 1.0_dp
   end where
   ! residuals: rd = Hz + c - Abar'y - zl + zu, rp = Abar z - b
   rd = c - zl + zu + hz(z)
   rp = -b
   do j = 1, nz
      rd(j) = rd(j) - dot_product(col(j)%v, y(col(j)%r))
      rp(col(j)%r) = rp(col(j)%r) + col(j)%v*z(j)
   end do
   mu = 0.0_dp
   if (nb > 0) mu = (sum(tl*zl, mask=has_l) + sum(tu*zu, mask=has_u))/nb
   rp_nrm = 0.0_dp
   if (m > 0) rp_nrm = maxval(abs(rp))/nrm_b
   rd_nrm = maxval(abs(rd))/nrm_c
   pobj = 0.5_dp*dot_product(z, hz(z)) + dot_product(c, z)
   gap = nb*mu/(1.0_dp + abs(pobj))
   if (ipm_verbose) write (*, '(a,i4,5es11.3,2i6)') 'ipm', it, pobj, rp_nrm, rd_nrm, gap, mu, &
      nd, bw
   if (rp_nrm < eps .and. rd_nrm < eps .and. gap < eps) then
      status = ipm_optimal
      exit
   end if
   ! scaling matrix
   sig = 0.0_dp
   where (has_l) sig = sig + zl/tl
   where (has_u) sig = sig + zu/tu
   kdiag = hd + sig + delta
   call factor(ok)
   if (.not. ok) exit
   ! predictor
   corr_l = 0.0_dp
   corr_u = 0.0_dp
   call direction(0.0_dp, dz_a, dy, dzl_a, dzu_a)
   alpha_p = step_primal(dz_a)
   alpha_d = step_dual(dzl_a, dzu_a)
   alpha = min(alpha_p, alpha_d)
   if (nb > 0) then
      mu_aff = (sum((tl + alpha*dz_a)*(zl + alpha*dzl_a), mask=has_l) + &
         sum((tu - alpha*dz_a)*(zu + alpha*dzu_a), mask=has_u))/nb
      sigma = (mu_aff/mu)**3
   else
      sigma = 0.0_dp
   end if
   ! corrector
   where (has_l) corr_l = dz_a*dzl_a
   where (has_u) corr_u = -dz_a*dzu_a
   call direction(sigma*mu, dz, dy, dzl, dzu)
   alpha_p = min(1.0_dp, 0.995_dp*step_primal(dz))
   alpha_d = min(1.0_dp, 0.995_dp*step_dual(dzl, dzu))
   if (any(hd /= 0.0_dp) .or. any(hdd /= 0.0_dp)) then ! a QP: one step length
      alpha_p = min(alpha_p, alpha_d)
      alpha_d = alpha_p
   end if
   z = z + alpha_p*dz
   y = y + alpha_d*dy
   zl = zl + alpha_d*dzl
   zu = zu + alpha_d*dzu
   where (.not. has_l) zl = 0.0_dp
   where (.not. has_u) zu = 0.0_dp
end do
if (status /= ipm_optimal .and. iterations >= 200) status = ipm_max_iter
x = z(1:nx)
! clean tiny bound violations
where (has_l(1:nx)) x = max(x, lb(1:nx))
where (has_u(1:nx)) x = min(x, ub(1:nx))
contains

function hz(v) result(w)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: w(nz)
w = 0.0_dp
w(1:nx) = matmul(h, v(1:nx))
end function hz

!> largest step in (0, 1] keeping the bound slacks positive
real(kind=dp) function step_primal(d)
real(kind=dp), intent(in) :: d(:)
integer :: jj
step_primal = 1.0_dp
do jj = 1, nz
   if (has_l(jj) .and. d(jj) < 0.0_dp) step_primal = min(step_primal, -tl(jj)/d(jj))
   if (has_u(jj) .and. d(jj) > 0.0_dp) step_primal = min(step_primal, tu(jj)/d(jj))
end do
end function step_primal

real(kind=dp) function step_dual(dl, du)
real(kind=dp), intent(in) :: dl(:), du(:)
integer :: jj
step_dual = 1.0_dp
do jj = 1, nz
   if (has_l(jj) .and. dl(jj) < 0.0_dp) step_dual = min(step_dual, -zl(jj)/dl(jj))
   if (has_u(jj) .and. du(jj) < 0.0_dp) step_dual = min(step_dual, -zu(jj)/du(jj))
end do
end function step_dual

!> factor M11 = Abar_1s K_s^-1 Abar_1s' (banded, in the RCM order) and the small
!> dense system for the dense columns and the R2 rows:
!>   S = C - B' M11^-1 B,  C = [-K_d, Ad2'; Ad2, M22],  B = [Ad1, M12]
subroutine factor(ok)
logical, intent(out) :: ok
integer :: kk, jj, p, q, ii, ip, iq, r, nsm, ra, rb
real(kind=dp) :: wgt
real(kind=dp), allocatable :: m12(:, :), m22(:, :)
band = 0.0_dp
allocate (m12(m1, m2), m22(m2, m2))
m12 = 0.0_dp
m22 = 0.0_dp
do kk = 1, nsp
   jj = sparse_cols(kk)
   wgt = 1.0_dp/kdiag(jj)
   do p = 1, size(col(jj)%r)
      ra = col(jj)%r(p)
      do q = 1, size(col(jj)%r)
         rb = col(jj)%r(q)
         if (row_pos(ra) > 0 .and. row_pos(rb) > 0) then
            ip = iperm(row_pos(ra))
            iq = iperm(row_pos(rb))
            if (iq <= ip) band(ip - iq, iq) = band(ip - iq, iq) + wgt*col(jj)%v(p)*col(jj)%v(q)
         else if (row_pos(ra) > 0) then ! R1 x R2
            m12(iperm(row_pos(ra)), row2_pos(rb)) = m12(iperm(row_pos(ra)), row2_pos(rb)) + &
               wgt*col(jj)%v(p)*col(jj)%v(q)
         else if (row_pos(rb) == 0) then ! R2 x R2
            m22(row2_pos(ra), row2_pos(rb)) = m22(row2_pos(ra), row2_pos(rb)) + &
               wgt*col(jj)%v(p)*col(jj)%v(q)
         end if
      end do
   end do
end do
! dual regularisation
if (m1 > 0) band(0, :) = band(0, :) + 1.0e-13_dp*(1.0_dp + maxval(band(0, :)))
call band_cholesky(band, bw, ok)
if (.not. ok) return
nsm = nd + m2
if (allocated(bmat)) deallocate (bmat)
allocate (bmat(m1, nsm))
if (nd > 0) bmat(:, 1:nd) = ad1p
if (m2 > 0) bmat(:, nd + 1:) = m12
minv_b = bmat
do r = 1, nsm
   call band_solve(band, bw, minv_b(:, r))
end do
if (allocated(s_mat)) deallocate (s_mat)
allocate (s_mat(nsm, nsm))
s_mat = 0.0_dp
s_mat(1:nd, 1:nd) = -hdd
do r = 1, nd
   s_mat(r, r) = s_mat(r, r) - sig(dense_cols(r)) - delta
end do
do r = 1, m2
   do ii = 1, nd
      s_mat(nd + r, ii) = ad(rows2(r), ii)
      s_mat(ii, nd + r) = ad(rows2(r), ii)
   end do
end do
s_mat(nd + 1:, nd + 1:) = m22
do r = 1, m2
   s_mat(nd + r, nd + r) = s_mat(nd + r, nd + r) + 1.0e-13_dp
end do
if (m1 > 0) s_mat = s_mat - matmul(transpose(bmat), minv_b)
call lu_factor(s_mat, s_piv, ok)
end subroutine factor

!> Newton direction for the target sigma*mu (target 0: affine scaling direction)
subroutine direction(target, ddz, ddy, ddzl, ddzu)
real(kind=dp), intent(in) :: target
real(kind=dp), intent(out) :: ddz(:), ddy(:), ddzl(:), ddzu(:)
real(kind=dp), allocatable :: rho_d(:), g(:), g1(:), xi(:), v(:)
integer :: kk, jj, ii
! rho_d = -rd + (target - tl zl - corr_l)/tl - (target - tu zu - corr_u)/tu
rho_d = -rd
where (has_l) rho_d = rho_d + (target - tl*zl - corr_l)/tl
where (has_u) rho_d = rho_d - (target - tu*zu - corr_u)/tu
! g = -rp - Abar_s K_s^-1 rho_ds
g = -rp
do kk = 1, nsp
   jj = sparse_cols(kk)
   g(col(jj)%r) = g(col(jj)%r) - col(jj)%v*rho_d(jj)/kdiag(jj)
end do
allocate (g1(m1))
do ii = 1, m1
   g1(iperm(ii)) = g(rows1(ii))
end do
v = g1 ! g(R1) in the new order
call band_solve(band, bw, g1)
! small system: S xi = [-rho_dd; g2] - B' M11^-1 g1
allocate (xi(nd + m2))
do kk = 1, nd
   xi(kk) = -rho_d(dense_cols(kk))
end do
do ii = 1, m2
   xi(nd + ii) = g(rows2(ii))
end do
if (m1 > 0) xi = xi - matmul(transpose(bmat), g1)
call lu_solve_small(s_mat, s_piv, xi)
! dy1 = M11^-1 (g1 - B xi)
ddy = 0.0_dp
if (m1 > 0) then
   v = v - matmul(bmat, xi)
   call band_solve(band, bw, v)
   do ii = 1, m1
      ddy(rows1(ii)) = v(iperm(ii))
   end do
end if
do ii = 1, m2
   ddy(rows2(ii)) = xi(nd + ii)
end do
! dz: dense part, then sparse dz_s = K_s^-1 (rho_ds + Abar_s' dy)
ddz = 0.0_dp
do kk = 1, nd
   ddz(dense_cols(kk)) = xi(kk)
end do
do kk = 1, nsp
   jj = sparse_cols(kk)
   ddz(jj) = (rho_d(jj) + dot_product(col(jj)%v, ddy(col(jj)%r)))/kdiag(jj)
end do
! bound duals
ddzl = 0.0_dp
ddzu = 0.0_dp
where (has_l) ddzl = (target - tl*zl - corr_l - zl*ddz)/tl
where (has_u) ddzu = (target - tu*zu - corr_u + zu*ddz)/tu
end subroutine direction

end subroutine ipm_solve

!> reverse Cuthill-McKee ordering of the rows R1, whose graph joins two rows
!> that share a sparse column; returns perm (new position -> row index in R1)
!> and the bandwidth
subroutine rcm_order(m1, nsp, sparse_cols, col, row_pos, perm, bw)
integer, intent(in) :: m1, nsp, sparse_cols(:), row_pos(:)
type(sparse_col), intent(in) :: col(:)
integer, allocatable, intent(out) :: perm(:)
integer, intent(out) :: bw
integer, allocatable :: deg(:), adj_start(:), adj(:), queue(:), cnt(:), iperm(:)
logical, allocatable :: visited(:)
integer :: k, j, p, q, a, b, head, tail, start, nadj, v, w, i
! adjacency lists (with duplicates, harmless)
allocate (cnt(m1))
cnt = 0
do k = 1, nsp
   j = sparse_cols(k)
   do p = 1, size(col(j)%r)
      a = row_pos(col(j)%r(p))
      if (a == 0) cycle
      cnt(a) = cnt(a) + count(row_pos(col(j)%r) > 0) - 1
   end do
end do
allocate (adj_start(m1 + 1))
adj_start(1) = 1
do a = 1, m1
   adj_start(a + 1) = adj_start(a) + cnt(a)
end do
nadj = adj_start(m1 + 1) - 1
allocate (adj(max(nadj, 1)))
cnt = 0
do k = 1, nsp
   j = sparse_cols(k)
   do p = 1, size(col(j)%r)
      a = row_pos(col(j)%r(p))
      if (a == 0) cycle
      do q = 1, size(col(j)%r)
         if (q == p) cycle
         b = row_pos(col(j)%r(q))
         if (b == 0) cycle
         adj(adj_start(a) + cnt(a)) = b
         cnt(a) = cnt(a) + 1
      end do
   end do
end do
deg = adj_start(2:m1 + 1) - adj_start(1:m1)
allocate (visited(m1), queue(m1), perm(m1))
visited = .false.
tail = 0
do while (tail < m1)
   ! start a component from an unvisited row of minimum degree
   start = 0
   do a = 1, m1
      if (.not. visited(a)) then
         if (start == 0) then
            start = a
         else if (deg(a) < deg(start)) then
            start = a
         end if
      end if
   end do
   head = tail + 1
   tail = tail + 1
   queue(tail) = start
   visited(start) = .true.
   do while (head <= tail)
      v = queue(head)
      head = head + 1
      ! neighbours in order of increasing degree (simple selection)
      do
         w = 0
         do p = adj_start(v), adj_start(v + 1) - 1
            b = adj(p)
            if (.not. visited(b)) then
               if (w == 0) then
                  w = b
               else if (deg(b) < deg(w)) then
                  w = b
               end if
            end if
         end do
         if (w == 0) exit
         visited(w) = .true.
         tail = tail + 1
         queue(tail) = w
      end do
   end do
end do
perm = queue(m1:1:-1)
allocate (iperm(m1))
do i = 1, m1
   iperm(perm(i)) = i
end do
bw = 0
do a = 1, m1
   do p = adj_start(a), adj_start(a + 1) - 1
      bw = max(bw, abs(iperm(a) - iperm(adj(p))))
   end do
end do
! perm(new) = old; the caller uses iperm(old) = new
perm = iperm
end subroutine rcm_order

!> in-place Cholesky of a symmetric positive definite band matrix stored as
!> band(k, j) = M(j + k, j), k = 0..bw
subroutine band_cholesky(band, bw, ok)
real(kind=dp), intent(inout) :: band(0:, :)
integer, intent(in) :: bw
logical, intent(out) :: ok
integer :: n, j, k, i, lo
real(kind=dp) :: s
n = size(band, 2)
ok = .true.
do j = 1, n
   lo = max(1, j - bw)
   ! diagonal
   s = band(0, j)
   do k = lo, j - 1
      s = s - band(j - k, k)**2
   end do
   if (.not. (s > 0.0_dp)) then
      ok = .false.
      return
   end if
   band(0, j) = sqrt(s)
   do i = j + 1, min(n, j + bw)
      s = band(i - j, j)
      do k = max(1, i - bw), j - 1
         s = s - band(i - k, k)*band(j - k, k)
      end do
      band(i - j, j) = s/band(0, j)
   end do
end do
end subroutine band_cholesky

!> solve L L' x = b in place with the band Cholesky factor
subroutine band_solve(band, bw, x)
real(kind=dp), intent(in) :: band(0:, :)
integer, intent(in) :: bw
real(kind=dp), intent(inout) :: x(:)
integer :: n, i, k
n = size(x)
do i = 1, n
   do k = max(1, i - bw), i - 1
      x(i) = x(i) - band(i - k, k)*x(k)
   end do
   x(i) = x(i)/band(0, i)
end do
do i = n, 1, -1
   do k = i + 1, min(n, i + bw)
      x(i) = x(i) - band(k - i, i)*x(k)
   end do
   x(i) = x(i)/band(0, i)
end do
end subroutine band_solve

!> in-place dense Cholesky (lower triangle)
subroutine dense_cholesky(a, ok)
real(kind=dp), intent(inout) :: a(:, :)
logical, intent(out) :: ok
integer :: n, j, i
n = size(a, 1)
ok = .true.
do j = 1, n
   a(j, j) = a(j, j) - sum(a(j, 1:j - 1)**2)
   if (.not. (a(j, j) > 0.0_dp)) then
      ok = .false.
      return
   end if
   a(j, j) = sqrt(a(j, j))
   do i = j + 1, n
      a(i, j) = (a(i, j) - sum(a(i, 1:j - 1)*a(j, 1:j - 1)))/a(j, j)
   end do
end do
end subroutine dense_cholesky

subroutine dense_solve(l, x)
real(kind=dp), intent(in) :: l(:, :)
real(kind=dp), intent(inout) :: x(:)
integer :: n, i
n = size(x)
do i = 1, n
   x(i) = (x(i) - sum(l(i, 1:i - 1)*x(1:i - 1)))/l(i, i)
end do
do i = n, 1, -1
   x(i) = (x(i) - sum(l(i + 1:n, i)*x(i + 1:n)))/l(i, i)
end do
end subroutine dense_solve

!> LU factorization with partial pivoting of a small dense matrix (in place)
subroutine lu_factor(a, piv, ok)
real(kind=dp), intent(inout) :: a(:, :)
integer, allocatable, intent(inout) :: piv(:)
logical, intent(out) :: ok
integer :: n, k, p, i
real(kind=dp), allocatable :: row(:)
n = size(a, 1)
if (allocated(piv)) deallocate (piv)
allocate (piv(n), row(n))
ok = .true.
do k = 1, n
   p = k - 1 + maxloc(abs(a(k:n, k)), dim=1)
   piv(k) = p
   if (a(p, k) == 0.0_dp) then
      ok = .false.
      return
   end if
   if (p /= k) then
      row = a(k, :); a(k, :) = a(p, :); a(p, :) = row
   end if
   do i = k + 1, n
      a(i, k) = a(i, k)/a(k, k)
      a(i, k + 1:n) = a(i, k + 1:n) - a(i, k)*a(k, k + 1:n)
   end do
end do
end subroutine lu_factor

!> solve with the factors of lu_factor
subroutine lu_solve_small(a, piv, x)
real(kind=dp), intent(in) :: a(:, :)
integer, intent(in) :: piv(:)
real(kind=dp), intent(inout) :: x(:)
integer :: n, k, i
real(kind=dp) :: t
n = size(x)
do k = 1, n
   if (piv(k) /= k) then
      t = x(k); x(k) = x(piv(k)); x(piv(k)) = t
   end if
end do
do i = 2, n
   x(i) = x(i) - dot_product(a(i, 1:i - 1), x(1:i - 1))
end do
do i = n, 1, -1
   x(i) = (x(i) - dot_product(a(i, i + 1:n), x(i + 1:n)))/a(i, i)
end do
end subroutine lu_solve_small

end module pfo_ipm
