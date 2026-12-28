# This CMakeLists.txt should be invoked via dftbp_config_hybrid_dependency()!

# Install FExcept (and export its targets), as the exported DFTB+ targets depend on it
set(FEXCEPT_INSTALL TRUE)
set(FEXCEPT_WITH_MPI ${WITH_MPI})

add_subdirectory(${FEXCEPT_SOURCE_DIR} ${FEXCEPT_BINARY_DIR})

# Variables propagated by FExcept (via return(PROPAGATE ...)) only reach this directory scope,
# pass them further to the calling scope.
set(FExcept_FYPP_INCLUDE_DIR "${FExcept_FYPP_INCLUDE_DIR}" PARENT_SCOPE)
