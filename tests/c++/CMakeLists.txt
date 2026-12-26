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
