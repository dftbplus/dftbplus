# This CMakeLists.txt should be invoked via dftbp_config_hybrid_dependency()!

set(FORTUNO_WITH_MPI ${WITH_MPI})
add_subdirectory(${FORTUNO_SOURCE_DIR} ${FORTUNO_BINARY_DIR})
