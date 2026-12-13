module test
  use iso_c_binding
  interface
    function wrapper(category, locale) bind(c, name="__wrap_setlocale") result(p)
      import
      integer(c_int), value :: category
      type(c_ptr), value :: locale
      type(c_ptr) :: p
    end function
  end interface
  procedure(wrapper), pointer :: slot => wrapper
  common /slots/ slot
  bind(c, name="__wrap___imp_setlocale") /slots/
end module
