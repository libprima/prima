module setlocale_wrapper_mod
!--------------------------------------------------------------------------------------------------!
! This module wraps setlocale to work around a MinGW libgfortran issue that may crash MATLAB during
! formatted I/O, which did happen with MinGW 12.1 (https://github.com/libprima/prima/issues/296).
! libgfortran may save a pointer returned by setlocale before changing LC_NUMERIC; UCRT can invalidate
! that pointer before it is restored. We return a stable copy of the locale name.
! The shared buffer remains unsafe for concurrent or nested queries. Locale names of 256 bytes or more
! are not saved; libgfortran receives a null saved locale, so its later setlocale(LC_NUMERIC, NULL)
! call only queries the current locale and the "C" locale remains set process-wide after formatted I/O.
! For details, see https://github.com/libprima/prima/pull/321.
!--------------------------------------------------------------------------------------------------!

    use iso_c_binding, only: c_associated, c_char, c_f_pointer, c_int, c_loc, c_null_ptr, c_ptr, c_size_t
    implicit none
    private

    integer(c_int), parameter :: lc_numeric = 4
    integer(c_size_t), parameter :: numeric_locale_capacity = 256_c_size_t
    character(kind=c_char), target, save :: numeric_locale(numeric_locale_capacity)

    interface
        function c_strlen(string) result(length) bind(c, name="strlen")
            import c_ptr, c_size_t
            type(c_ptr), value, intent(in) :: string
            integer(c_size_t) :: length
        end function c_strlen

        function original_setlocale(category, locale) result(result) bind(c, name="__real_setlocale")
            import c_int, c_ptr
            integer(c_int), value, intent(in) :: category
            type(c_ptr), value, intent(in) :: locale
            type(c_ptr) :: result
        end function original_setlocale
    end interface

    ! MinGW may call through __imp_setlocale rather than the setlocale function symbol. The linker
    ! aliases __wrap___imp_setlocale to this initialized function pointer (not to the function itself).
    procedure(original_setlocale), pointer, bind(c) :: prima_setlocale_import => wrap_setlocale

contains

    function wrap_setlocale(category, locale) result(result) bind(c, name="__wrap_setlocale")
        integer(c_int), value, intent(in) :: category
        type(c_ptr), value, intent(in) :: locale
        type(c_ptr) :: result
        character(kind=c_char), pointer :: current_locale(:)
        integer(c_size_t) :: length

        result = original_setlocale(category, locale)
        ! Other categories, locale-setting calls, and failed queries need no pointer preservation.
        if (category == lc_numeric .and. .not. c_associated(locale) .and. c_associated(result)) then
            length = c_strlen(result)
            ! Leave room for the null byte; never return a truncated locale name.
            if (length >= numeric_locale_capacity) then
                result = c_null_ptr
                return
            end if
            length = length + 1_c_size_t
            call c_f_pointer(result, current_locale, [length])
            numeric_locale(1:length) = current_locale
            result = c_loc(numeric_locale(1))
        end if
    end function wrap_setlocale

end module setlocale_wrapper_mod
