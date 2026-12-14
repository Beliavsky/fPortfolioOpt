!> Kinds, constants and small helpers shared by all fPortfolioOpt modules.
module pfo_kinds
use, intrinsic :: iso_fortran_env, only: real64, error_unit, output_unit
use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan, &
   ieee_positive_inf, ieee_negative_inf, ieee_is_finite
implicit none
private
public :: dp, ticker_len, error_unit, output_unit, nan, pos_inf, neg_inf, is_nan, is_finite, &
   pfo_warn, set_warnings, warnings_enabled, raise_error, round_half_even, &
   pfo_ok, pfo_value_error, pfo_type_error, pfo_optimization_error, pfo_instantiation_error, &
   pfo_not_implemented, pfo_io_error, fixed

integer, parameter :: dp = real64      !< real kind used throughout
integer, parameter :: ticker_len = 32  !< length of ticker (asset label) strings

! error codes, playing the role of the Python exceptions
integer, parameter :: pfo_ok = 0
integer, parameter :: pfo_value_error = 1          !< ValueError
integer, parameter :: pfo_type_error = 2           !< TypeError
integer, parameter :: pfo_optimization_error = 3   !< OptimizationError
integer, parameter :: pfo_instantiation_error = 4  !< InstantiationError
integer, parameter :: pfo_not_implemented = 5      !< NotImplementedError
integer, parameter :: pfo_io_error = 6             !< file errors

logical, save :: warnings_on = .true.

contains

!> quiet NaN
elemental function nan() result(x)
real(kind=dp) :: x
x = ieee_value(1.0_dp, ieee_quiet_nan)
end function nan

pure function pos_inf() result(x)
real(kind=dp) :: x
x = ieee_value(1.0_dp, ieee_positive_inf)
end function pos_inf

pure function neg_inf() result(x)
real(kind=dp) :: x
x = ieee_value(1.0_dp, ieee_negative_inf)
end function neg_inf

elemental logical function is_nan(x)
real(kind=dp), intent(in) :: x
is_nan = ieee_is_nan(x)
end function is_nan

elemental logical function is_finite(x)
real(kind=dp), intent(in) :: x
is_finite = ieee_is_finite(x)
end function is_finite

!> turn warning messages (written to stderr) on or off
subroutine set_warnings(on)
logical, intent(in) :: on
warnings_on = on
end subroutine set_warnings

logical function warnings_enabled()
warnings_enabled = warnings_on
end function warnings_enabled

!> write a warning to stderr, the analogue of warnings.warn
subroutine pfo_warn(msg)
character(len=*), intent(in) :: msg
if (warnings_on) write (error_unit, "('Warning: ',a)") trim(msg)
end subroutine pfo_warn

!> report an error: set stat (and errmsg) if present, otherwise stop with the message
subroutine raise_error(code, msg, stat, errmsg)
integer, intent(in) :: code
character(len=*), intent(in) :: msg
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
if (present(errmsg)) errmsg = msg
if (present(stat)) then
   stat = code
else
   write (error_unit, "('Error: ',a)") trim(msg)
   error stop 1
end if
end subroutine raise_error

!> numpy.round(x, decimals): round half to even
elemental function round_half_even(x, decimals) result(y)
real(kind=dp), intent(in) :: x
integer, intent(in) :: decimals
real(kind=dp) :: y, s, t, f
s = 10.0_dp**decimals
t = x*s
f = floor(t)
if (t - f > 0.5_dp) then
   y = f + 1.0_dp
else if (t - f < 0.5_dp) then
   y = f
else if (mod(f, 2.0_dp) == 0.0_dp) then
   y = f
else
   y = f + 1.0_dp
end if
y = y/s
end function round_half_even

!> x written with d decimals and a leading zero (0.89, -0.05), like Python's format
function fixed(x, d) result(s)
real(kind=dp), intent(in) :: x
integer, intent(in) :: d
character(len=:), allocatable :: s
character(len=40) :: buf, fmt
write (fmt, '(a,i0,a)') '(f0.', d, ')'
write (buf, fmt) x
s = trim(adjustl(buf))
if (s(1:1) == '.') s = '0'//s
if (len(s) >= 2) then
   if (s(1:2) == '-.') s = '-0'//s(2:)
end if
end function fixed

end module pfo_kinds
