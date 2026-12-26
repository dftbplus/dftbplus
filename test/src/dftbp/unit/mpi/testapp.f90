program testapp
  use fortuno_mpi, only : execute_mpi_cmd_app, test_list
  use test_mpi_commbinding, only : commbinding_tests => tests
  use test_mpi_environment, only : environment_tests => tests
  implicit none (type, external)

  call execute_mpi_cmd_app(test_list([&
      commbinding_tests(),&
      environment_tests()&
    ])&
  )

end program testapp
