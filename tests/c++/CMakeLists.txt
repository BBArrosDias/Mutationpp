#
# Copyright 2014-2020 von Karman Institute for Fluid Dynamics (VKI)
#
# This file is part of MUlticomponent Thermodynamic And Transport
# properties for IONized gases in C++ (Mutation++) software package.
#
# Mutation++ is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as
# published by the Free Software Foundation, either version 3 of the
# License, or (at your option) any later version.
#
# Mutation++ is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public
# License along with Mutation++.  If not, see
# <http://www.gnu.org/licenses/>.
#

include_directories(${CMAKE_CURRENT_BINARY_DIR})
configure_file(Configuration.h.in Configuration.h)

file(GLOB test_sources "test_*.cpp")
add_executable(run_tests run_tests.cpp ${test_sources})
target_link_libraries(run_tests 
    PRIVATE
        mutation++
    PUBLIC
        Catch2::Catch2
)

# Add all Catch TEST_CASEs as individual CTest tests
include(CTest)
include(ParseAndAddCatchTests)
set(PARSE_CATCH_TESTS_VERBOSE ON)
ParseAndAddCatchTests(run_tests)

add_executable(update_comparison update_comparison.cpp)
target_link_libraries(update_comparison mutation++)

add_test(
    NAME bugfix_120
    COMMAND mppequil -T 300 -P 101325 -s 15,16 --species-list "O O2"
)

# Sodium at 1000 K and three densities: the pressure is the saturation
# pressure, 19,766.48 Pa from the Gibbs energies of the species, whatever the
# density, and the amount of gas goes with the volume.  No row at the default
# pressure of 1 atm follows.
add_test(
    NAME mppequil_density_vapour_pressure
    COMMAND mppequil -T 1000 --density 0.5:0.5:1.5 -m 0,1,3 -o 2
            --thermo-db NASA-9 --species-list "Na Na2 Na(cr) Na(L)"
)
set_tests_properties(mppequil_density_vapour_pressure PROPERTIES
    PASS_REGULAR_EXPRESSION
    "1000 +19766\\.5 +0\\.5 +0\\.10931 +0 +0\\.882117[ \n]+1000 +19766\\.5 +1 +0\\.0546549 +0 +0\\.941059[ \n]+1000 +19766\\.5 +1\\.5 +0\\.0364366 +0 +0\\.960706"
    FAIL_REGULAR_EXPRESSION "101325")

# The other columns for sodium at 1000 K and 1 kg/m^3: the magnetic field as
# given, the molar mass and the mass fractions from the mole fractions
# 0.0505854 (Na), 0.00430484 (Na2) and 0.94511 (liquid), the element potential,
# which is the Gibbs energy of the liquid over RT, and the two counts.
add_test(
    NAME mppequil_density_other_columns
    COMMAND mppequil -T 1000 --density 1 -B 0.25 -m 2,5 -s 2 -o 1,3,4
            --thermo-db NASA-9 --species-list "Na Na2 Na(cr) Na(L)"
)
set_tests_properties(mppequil_density_other_columns PROPERTIES
    PASS_REGULAR_EXPRESSION
    " 0\\.25 +0\\.0230887 +0\\.0503685 +0\\.00857278 +0 +0\\.941059 +-8\\.54561 +[1-9] +[1-9][0-9]?[ \n]")

# Air at 6000 K and the density that the program prints for 1 atm: the
# pressure is 1 atm again, with the mole fractions of N2 and N of that state.
add_test(
    NAME mppequil_density_gives_pressure
    COMMAND mppequil -T 6000 --density 4.440314517220852e-02 -m 0,1,3,5 -s 0
            --scientific 7 air_11
)
set_tests_properties(mppequil_density_gives_pressure PROPERTIES
    PASS_REGULAR_EXPRESSION
    "6\\.0000000e\\+03 +1\\.0132500e\\+05 +4\\.4403145e-02 +2\\.1861654e-02 +2\\.0638013e-04 .* 1\\.7393939e-01 +3\\.1011956e-01 +7\\.4935739e-03 +5\\.0781323e-01 +2\\.2149000e-04")

# With the density only what follows from the answer of the solver is printed.
add_test(
    NAME mppequil_density_refuses_pressure
    COMMAND mppequil -T 1000 --density 1 -P 101325 -m 0,1 air_11
)
set_tests_properties(mppequil_density_refuses_pressure PROPERTIES
    PASS_REGULAR_EXPRESSION "the pressure \\(-P\\) or the density \\(--density\\), not both")
foreach(refused "-m;7" "-s;1" "-r;0" "-o;0")
    list(GET refused 0 refused_option)
    list(GET refused 1 refused_value)
    add_test(
        NAME mppequil_density_refuses${refused_option}
        COMMAND mppequil -T 1000 --density 1 ${refused_option} ${refused_value} air_11
    )
    set_tests_properties(mppequil_density_refuses${refused_option} PROPERTIES
        PASS_REGULAR_EXPRESSION "With --density only mixture values 0-3,5"
        FAIL_REGULAR_EXPRESSION "1000 ")
endforeach()

# A density that is not positive has no answer, as a pressure that is not.
add_test(
    NAME mppequil_density_no_answer
    COMMAND mppequil -T 1000 --density -1 -m 0,1 air_11
)
set_tests_properties(mppequil_density_no_answer PROPERTIES
    PASS_REGULAR_EXPRESSION "Equilibrium failure.[ \n]+T = 1000 K, density = -1 kg/m\\^3")

# Without -cp the surface is carbon, which air_11 does not have.
add_test(
    NAME bprime_needs_carbon
    COMMAND bprime -T 2000 -P 101325 -bl air -m air_11
)
set_tests_properties(bprime_needs_carbon PROPERTIES
    PASS_REGULAR_EXPRESSION "this mixture has no carbon")

# B'c, the wall enthalpy, the parts of Mg, N and Na, and the supply flag for
# sodium and magnesium under nitrogen at 700 K and 1000 Pa.
add_test(
    NAME bprime_element_parts
    COMMAND bprime -T 700 -P 1000 -bl nitrogen -cp alloy -es
            -m sodium_magnesium_NASA9_equil
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/data
)
set_tests_properties(bprime_element_parts PROPERTIES
    PASS_REGULAR_EXPRESSION
    "700 +0\\.195209 +29\\.5591 +0\\.00200569 +[-+0-9.e]+ +0\\.193203 +1 ")
