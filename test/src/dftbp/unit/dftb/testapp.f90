program testapp
  use fortuno_serial, only : execute_serial_cmd_app, test_list
  use test_dftb_periodic, only : periodic_tests => tests
  use test_dftb_coulomb, only : coulomb_tests => tests
  use test_dftb_dispdftd4, only : dispdftd4_tests => tests
  implicit none (type, external)

  call execute_serial_cmd_app(test_list([&
      periodic_tests(),&
      coulomb_tests(),&
      dispdftd4_tests()&
    ])&
  )

end program testapp
