#!/usr/bin/env bash
#------------------------------------------------------------------------------#
#  DFTB+: general package for performing fast atomistic simulations            #
#  Copyright (C) 2006 - 2026  DFTB+ developers group                           #
#                                                                              #
#  See the LICENSE file for terms of usage and distribution.                   #
#------------------------------------------------------------------------------#


DFTBPLUS_CMD=$*

# Calculate spin-polarized solution for starting charges and chemical potential
rm -f dftb_in.hsd
cp eigensolver.hsd dftb_in.hsd
$DFTBPLUS_CMD

#Get the Fermi energy for the closed system reference
Ef=$(grep "Fermi level" detailed.out | sed 's/.*: *//g' | sed 's/ H .*//g')

# Calculate the solution with the Green's function solver
rm -f dftb_in.hsd
cp GF.hsd dftb_in.hsd

echo "" >> dftb_in.hsd
echo "+Hamiltonian = +DFTB {" >> dftb_in.hsd
echo "  +Solver = +GreensFunction {" >> dftb_in.hsd
echo "    FermiLevel = $Ef" >> dftb_in.hsd
echo "  }" >> dftb_in.hsd
echo "}" >> dftb_in.hsd

$DFTBPLUS_CMD
