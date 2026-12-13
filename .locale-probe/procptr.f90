module wrap_mod
  use iso_c_binding
  implicit none
  interface
    function wrapper(category, locale) bind(c, name="__wrap_setlocale") result(p)
      import
      integer(c_int), value :: category
      type(c_ptr), value :: locale
      type(c_ptr) :: p
    end function
  end interface
  procedure(wrapper), pointer, bind(c, name="__wrap___imp_setlocale") :: slot => wrapper
end module
  function wrapper(category, locale) bind(c, name="__wrap_setlocale") result(p)
    use iso_c_binding
    integer(c_int), value :: category
    type(c_ptr), value :: locale
    type(c_ptr) :: p
    p = c_null_ptr
  end function
