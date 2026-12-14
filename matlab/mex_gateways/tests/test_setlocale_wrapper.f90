program test_setlocale_wrapper
    use setlocale_wrapper_mod, only: copy_numeric_locale
    use iso_c_binding, only: c_associated, c_char, c_f_pointer, c_int, c_loc, c_null_char, c_null_ptr, c_ptr
    implicit none
    integer(c_int), parameter :: lc_numeric = 4
    integer :: i
    type(c_ptr) :: saved, imported, changed
    character(kind=c_char), pointer :: locale(:)
    character(kind=c_char), target :: name_at_limit(256), oversized_name(257)
    character(len=10) :: output
    interface
        function setlocale(category, name) result(value) bind(c, name="setlocale")
            import c_int, c_ptr
            integer(c_int), value :: category
            type(c_ptr), value :: name
            type(c_ptr) :: value
        end function setlocale
        function imported_setlocale(category, name) result(value) bind(c, name="test_imported_setlocale")
            import c_int, c_ptr
            integer(c_int), value :: category
            type(c_ptr), value :: name
            type(c_ptr) :: value
        end function imported_setlocale
    end interface

    saved = setlocale(lc_numeric, c_null_ptr)
    if (.not. c_associated(saved)) stop 1
    call c_f_pointer(saved, locale, [2])
    if (locale(1) /= 'C' .or. locale(2) /= c_null_char) stop 2
    imported = imported_setlocale(lc_numeric, c_null_ptr)
    if (.not. c_associated(imported, saved)) stop 3

    ! A formatted write must refresh the wrapper's saved copy through libgfortran.
    locale(1) = 'X'
    write(output, '(i0)') 42
    if (trim(output) /= '42' .or. locale(1) /= 'C') stop 4
    changed = imported_setlocale(lc_numeric, c_null_ptr)
    if (.not. c_associated(changed, saved)) stop 5

    do i = 1, 255
        name_at_limit(i) = 'A'
    end do
    name_at_limit(256) = c_null_char
    changed = copy_numeric_locale(c_loc(name_at_limit(1)))
    if (.not. c_associated(changed)) stop 6
    call c_f_pointer(changed, locale, [256])
    if (locale(1) /= 'A' .or. locale(255) /= 'A' .or. locale(256) /= c_null_char) stop 7

    do i = 1, 256
        oversized_name(i) = 'B'
    end do
    oversized_name(257) = c_null_char
    changed = copy_numeric_locale(c_loc(oversized_name(1)))
    if (c_associated(changed)) stop 8

end program test_setlocale_wrapper
