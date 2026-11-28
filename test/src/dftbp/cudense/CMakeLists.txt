# Tests of the GPU solver (cudensec.c): through its C functions, the C API and dftb+ decks
# (decks.sh; with callcount.c, a library for LD_PRELOAD that counts calls to the CUDA libraries).
# They run as the other tests of the build, through the test runner (MPI launcher), on one
# process (the GPU solver needs a single process): only with TEST_MPI_PROCS = 1.
# The tests that need an NVIDIA GPU (label "gpu") are started through test_cudense_device
# (cudadevice.c), which reports them as skipped on a machine without one; the refusals stop before
# the GPU is used. The application tests of the solver (test/app/dftb+, *_CuSolver*) are started
# the same way.

set(slakos ${PROJECT_SOURCE_DIR}/external/slakos/origin)
set(decks ${CMAKE_CURRENT_SOURCE_DIR}/decks)
separate_arguments(test_runner UNIX_COMMAND "${TEST_RUNNER}")

add_executable(test_cudense_device cudadevice.c)
target_link_libraries(test_cudense_device CUDA::cudart)

add_executable(test_cudense_mixedprecision mixedprecision.c)
target_link_libraries(test_cudense_mixedprecision dftbplus m)
set_target_properties(test_cudense_mixedprecision PROPERTIES LINKER_LANGUAGE C)

add_library(test_cudense_callcount MODULE callcount.c)
target_link_libraries(test_cudense_callcount ${CMAKE_DL_LIBS})

# through the C API, which the library has only with WITH_API
if(WITH_API)
  add_executable(test_cudense_instances instances.c)
  target_link_libraries(test_cudense_instances dftbplus MPI::MPI_C)
  target_include_directories(test_cudense_instances PRIVATE ${PROJECT_SOURCE_DIR}/src/dftbp/api)
  set_target_properties(test_cudense_instances PROPERTIES LINKER_LANGUAGE C)
endif()

if(NOT TEST_MPI_PROCS EQUAL 1)
  return()
endif()

set(device $<TARGET_FILE:test_cudense_device>)
set(run_decks sh ${CMAKE_CURRENT_SOURCE_DIR}/decks.sh $<TARGET_FILE:dftb+> ${slakos} ${decks}
    ${CMAKE_CURRENT_BINARY_DIR}/decks)

add_test(NAME cudense/mixedprecision
    COMMAND ${device} ${test_runner} $<TARGET_FILE:test_cudense_mixedprecision>)
set_tests_properties(cudense/mixedprecision PROPERTIES LABELS "gpu" SKIP_RETURN_CODE 77)

if(WITH_API)
  add_test(NAME cudense/instances
      COMMAND ${device} ${test_runner} $<TARGET_FILE:test_cudense_instances> ${slakos}
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  set_tests_properties(cudense/instances PROPERTIES LABELS "gpu" SKIP_RETURN_CODE 77)
endif()

add_test(NAME cudense/refusals
    COMMAND ${run_decks} refuse_cusolver_noncolinear refuse_cusolver_elecdyn)
set_tests_properties(cudense/refusals PROPERTIES ENVIRONMENT "RUNNER=${TEST_RUNNER}")

add_test(NAME cudense/resident COMMAND ${device} ${run_decks} resident_cell)
set_tests_properties(cudense/resident PROPERTIES LABELS "gpu" SKIP_RETURN_CODE 77
    ENVIRONMENT "RUNNER=${TEST_RUNNER};LD_PRELOAD=$<TARGET_FILE:test_cudense_callcount>")

add_test(NAME cudense/factor COMMAND ${device} ${run_decks} factor_checked_cell)
set_tests_properties(cudense/factor PROPERTIES LABELS "gpu" SKIP_RETURN_CODE 77
    ENVIRONMENT "RUNNER=${TEST_RUNNER};LD_PRELOAD=$<TARGET_FILE:test_cudense_callcount>")

# the coordinate updates of D4 (EEQ) and ChIMES during the solve: start-up line and the calls of
# cudaSetDevice (one per solve on the helper thread)
set(option_decks option_overlap_on option_overlap_off option_overlap_d4sc)
if(WITH_CHIMES)
  list(APPEND option_decks option_overlap_chimes)
endif()
add_test(NAME cudense/options COMMAND ${device} ${run_decks} ${option_decks})
set_tests_properties(cudense/options PROPERTIES LABELS "gpu" SKIP_RETURN_CODE 77
    ENVIRONMENT "RUNNER=${TEST_RUNNER};LD_PRELOAD=$<TARGET_FILE:test_cudense_callcount>")

add_test(NAME cudense/mixeddense
    COMMAND ${device} ${run_decks} mixed_dense_cell mixed_dense_pattern)
set_tests_properties(cudense/mixeddense PROPERTIES LABELS "gpu" SKIP_RETURN_CODE 77
    ENVIRONMENT "RUNNER=${TEST_RUNNER}")
