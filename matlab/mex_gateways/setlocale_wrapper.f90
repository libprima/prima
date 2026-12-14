module setlocale_wrapper_mod
!--------------------------------------------------------------------------------------------------!
! This module wraps setlocale to circumvent a MinGW libgfortran issue that may crash MATLAB on
! Windows during formatted I/O in MEX functions, which did happen with MinGW 12.1 (see
! https://github.com/libprima/prima/issues/296). Briefly speaking, libgfortran may save a pointer
! returned by setlocale before changing LC_NUMERIC; UCRT can invalidate that pointer before it is
! restored. We return a stable copy of the locale name. Locale names too long for the fixed buffer
! are not copied (rather than truncated); libgfortran receives a null saved locale and the "C"
! locale may remain set process-wide after formatted I/O.
! For details, see https://github.com/libprima/prima/pull/321.
!
! N.B.:
! 1. Due to the module variable numeric_locale, this module is NOT thread-safe or reentrant. This is
! why we should apply this workaround only when necessary.
! 2. the `wrap_setlocale` function is private to this module and inaccessible to other Fortran code
! through `use setlocale_wrapper_mod`. However, it does not hide the C-linkage symbol declared by
! `bind(c, name="__wrap_setlocale")`. The linker uses that external symbol: `-Wl,--wrap=setlocale`
! redirects unresolved `setlocale` references to `__wrap_setlocale`, while the wrapper’s
! `__real_setlocale` call resolves to the original function. Keeping the Fortran procedure private
! is intentional; the linker can use it without exposing it as part of the Fortran module’s API.
!--------------------------------------------------------------------------------------------------!

use iso_c_binding, only: c_char, c_int, c_size_t
implicit none
private

! LC_NUMERIC is the C locale.h category value for numeric formatting.
integer(c_int), parameter :: lc_numeric = 4
integer(c_size_t), parameter :: numeric_locale_capacity = 256_c_size_t
character(kind=c_char), target, save :: numeric_locale(numeric_locale_capacity)
public :: copy_numeric_locale

interface
    ! The interface for the C strlen function, which returns the length of a null-terminated string,
    ! not including the null terminator.
    function c_strlen(string) result(length) bind(c, name="strlen")
    use iso_c_binding, only: c_ptr, c_size_t
    type(c_ptr), value, intent(in) :: string
    integer(c_size_t) :: length
    end function c_strlen

    ! The interface for the real setlocale function, which is called by wrap_setlocale.
    function original_setlocale(category, locale) result(result) bind(c, name="__real_setlocale")
    use iso_c_binding, only: c_int, c_ptr
    integer(c_int), value, intent(in) :: category
    type(c_ptr), value, intent(in) :: locale
    type(c_ptr) :: result
    end function original_setlocale
end interface

! MinGW can call via __imp_setlocale, which must point to a function pointer, not the function.
procedure(original_setlocale), pointer, public, bind(c) :: prima_setlocale_import => wrap_setlocale

contains

function copy_numeric_locale(locale_name) result(saved_locale)
use iso_c_binding, only: c_associated, c_char, c_f_pointer, c_loc, c_null_ptr, c_ptr, c_size_t
implicit none

type(c_ptr), value, intent(in) :: locale_name
type(c_ptr) :: saved_locale
character(kind=c_char), pointer :: current_locale(:)
integer(c_size_t) :: length

saved_locale = c_null_ptr
if (.not. c_associated(locale_name)) return

length = c_strlen(locale_name)
! Reserve a byte for the null terminator and reject oversized names rather than truncating.
if (length >= numeric_locale_capacity) return

length = length + 1_c_size_t
call c_f_pointer(locale_name, current_locale, [length])
numeric_locale(1:length) = current_locale
saved_locale = c_loc(numeric_locale(1))
end function copy_numeric_locale

function wrap_setlocale(category, locale) result(result) bind(c, name="__wrap_setlocale")
use iso_c_binding, only: c_associated, c_int, c_ptr
implicit none

! Inputs
integer(c_int), value, intent(in) :: category
type(c_ptr), value, intent(in) :: locale
! Outputs
type(c_ptr) :: result

! Call the real setlocale function to get the locale string.
result = original_setlocale(category, locale)

! If the condition is false, the wrapper leaves result as returned by the real setlocale and returns
! it unchanged. That is expected for other categories, locale-setting calls, or failed queries. The
! wrapper only needs to copy the string when there is a successful LC_NUMERIC query, because that is
! the pointer libgfortran may retain and later use to restore the locale.
if (category == lc_numeric .and. .not. c_associated(locale) .and. c_associated(result)) then
    result = copy_numeric_locale(result)
end if
end function wrap_setlocale

end module setlocale_wrapper_mod
