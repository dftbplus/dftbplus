set(curdir ${CMAKE_CURRENT_SOURCE_DIR})

set(sources-fpp
  ${curdir}/cusolver.F90
  ${curdir}/dmsolvertypes.F90
  ${curdir}/elecsolvers.F90
  ${curdir}/elecsolvertypes.F90
  ${curdir}/elpa.F90
  ${curdir}/elsicsc.F90
  ${curdir}/elsisolver.F90
  ${curdir}/partialdiag.F90)

set(ALL-SOURCES-FPP ${ALL-SOURCES-FPP} ${sources-fpp} PARENT_SCOPE)
