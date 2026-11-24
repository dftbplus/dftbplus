set(builddir ${CMAKE_CURRENT_BINARY_DIR})
set(srcdir ${CMAKE_CURRENT_SOURCE_DIR})
set(projectdir ${PROJECT_SOURCE_DIR})

execute_process(
  COMMAND ${projectdir}/utils/test/testlist_to_fypp
  INPUT_FILE ${srcdir}/tests
  OUTPUT_FILE ${builddir}/_dftbplus_tests.fypp)

set(fypp_flags ${FYPP_CONFIG_FLAGS})
list(APPEND fypp_flags -I${projectdir}/src/dftbp/include)

execute_process(
  COMMAND ${FYPP} ${fypp_flags} -DMPI_PROCS=${TEST_MPI_PROCS} -DOMP_THREADS=${TEST_OMP_THREADS}
  INPUT_FILE ${builddir}/_dftbplus_tests.fypp
  OUTPUT_FILE ${builddir}/_dftbplus_tests)

file(STRINGS ${builddir}/_dftbplus_tests dftbplus_tests_raw)
foreach(line IN LISTS dftbplus_tests_raw)
  string(STRIP "${line}" testname)
  if(NOT "${testname}" STREQUAL "")
    list(APPEND tests ${testname})
  endif()
endforeach()

foreach(test IN LISTS tests)
  # Tests of the GPU solver need a CUDA device: started through test_cudense_device, they are
  # skipped on a machine without one (test/src/dftbp/cudense)
  set(device)
  if(WITH_CUSOLVER AND test MATCHES "_CuSolver")
    set(device $<TARGET_FILE:test_cudense_device>)
  endif()
  add_test(
    NAME app/dftb+/${test}
    COMMAND ${device} ${srcdir}/bin/autotest2
        -r ${srcdir} -w ${builddir} -d ${srcdir}/bin/tagdiff
        -P "${TEST_RUNNER}" -p "$<TARGET_FILE:dftb+>"
	-G ${srcdir}/bin/globalpostrun.sh
        -s P,R,C,S ${test})
  set_tests_properties(
    app/dftb+/${test}
    PROPERTIES
    ENVIRONMENT "DFTBPLUS_PARAM_DIR=${PROJECT_SOURCE_DIR}/external")
  if(device)
    set_tests_properties(app/dftb+/${test} PROPERTIES LABELS "gpu" SKIP_RETURN_CODE 77)
  endif()
endforeach()
