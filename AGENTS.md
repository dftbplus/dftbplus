# Notes for coding agents

DFTB+ is written in Fortran (2018+, preprocessed with fypp: `#:if`, `@:ASSERT`,
`$:` lines). Code design documentation is in `doc/dftb+/code/source/`. Read
the relevant page before changing code in that area:

- Fortran conventions: `fortranpatterns/`

- Testing (regression and unit tests): `testing/`

- MPI parallelization: `parallelization.rst`. Read it before changing any
  routine that receives an environment (`TLocalEnv`, `TGroupEnv`,
  `TEnvPartition`) or makes MPI calls.


## Building and testing

See `INSTALL.rst` for build options. Configure with CMake (`-DWITH_MPI=TRUE`
for MPI builds, `-DWITH_UNIT_TESTS=TRUE` for unit tests) and run tests from
the build directory with `ctest`. The full suite is long: select tests with
`ctest -R <regex>`.
