/*
 * Copyright 2014-2020 von Karman Institute for Fluid Dynamics (VKI)
 *
 * This file is part of MUlticomponent Thermodynamic And Transport
 * properties for IONized gases in C++ (Mutation++) software package.
 *
 * Mutation++ is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as
 * published by the Free Software Foundation, either version 3 of the
 * License, or (at your option) any later version.
 *
 * Mutation++ is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with Mutation++.  If not, see
 * <http://www.gnu.org/licenses/>.
 */

#include "mutation++.h"
#include <catch.hpp>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

using namespace Mutation;

namespace {

MixtureOptions equilibrium(const std::string& mixture)
{
    MixtureOptions opts(mixture);
    opts.setStateModel("Equil");
    return opts;
}

// Everything which defines the state, compared bit for bit
std::vector<double> snapshot(const Mixture& mix)
{
    const int ns = mix.nSpecies();
    std::vector<double> s(mix.X(), mix.X() + ns);
    s.insert(s.end(), mix.Y(), mix.Y() + ns);
    s.insert(s.end(),
        {mix.T(), mix.Tr(), mix.Tv(), mix.Tel(), mix.Te(), mix.P()});
    return s;
}

// A mixture at (T0, P0) is asked, by density and energy density, for the
// state that a second mixture has at (T1, P1).
void recover(
    Mixture& mix, Mixture& reference, double T0, double P0, double T1,
    double P1)
{
    INFO("from " << T0 << " K, " << P0 << " Pa to " << T1 << " K, " << P1
        << " Pa");

    reference.setState(&P1, &T1, 1);
    const double rho  = reference.density();
    const double rhoe = rho*reference.mixtureEnergyMass();

    mix.setState(&P0, &T0, 1);
    REQUIRE_NOTHROW(mix.setState(&rho, &rhoe, 0));

    CHECK(mix.T() == Approx(T1).epsilon(1.0e-9));
    CHECK(mix.P() == Approx(P1).epsilon(1.0e-9));
    CHECK(mix.Te() == mix.T());
    CHECK(mix.Tv() == mix.T());
    CHECK(mix.density() == Approx(rho).epsilon(1.0e-10));
    // The pressure has the size of the terms that make up the energy density
    CHECK(mix.density()*mix.mixtureEnergyMass() ==
        Approx(rhoe).epsilon(1.0e-9).margin(1.0e-9*P1));
    for (int i = 0; i < mix.nSpecies(); ++i)
        CHECK(mix.X()[i] == Approx(reference.X()[i]).margin(1.0e-9));
}

} // namespace

/*
 * Full Newton steps in temperature can jump across the range in which the gas
 * dissociates.  From 8529 K the first request below repeated the four
 * temperatures 8479.56, 681.90, 9058.53 and 1397.11 K without end.
 */
TEST_CASE("Equilibrium density and energy update ends from a distant state",
          "[thermo][equilibrium]")
{
    SECTION("air_11") {
        Mixture mix(equilibrium("air_11")), reference(equilibrium("air_11"));
        recover(mix, reference, 8529.0, 3812.0, 5000.9, 20404.0);
        recover(mix, reference, 411.668074, 301.4324, 13793.779698, 6115.2003);
        recover(mix, reference, 834.618541, 2517.2531, 13952.634349, 16487.4578);
        recover(mix, reference, 338.354365, 190.5832, 13394.177332, 10580.0314);
        // Starts within a factor 1.2 of the wanted temperature and pressure
        recover(mix, reference, 6383.694418, 370.5094, 5471.007607, 423.1326);
        recover(mix, reference, 8770.900904, 198.3888, 10461.711139, 166.4331);
        recover(mix, reference, 14411.203374, 1307.6689, 12101.534317, 1478.6720);
    }

    SECTION("air_5") {
        Mixture mix(equilibrium("air_5")), reference(equilibrium("air_5"));
        recover(mix, reference, 4316.430084, 4335.3831, 8018.317358, 458988.5722);
        recover(mix, reference, 11870.654871, 816.2881, 6301.180560, 29257.8427);
        recover(mix, reference, 1039.130137, 249675.5875, 6775.277025, 316685.6074);
        recover(mix, reference, 6364.596100, 699.0827, 5478.966207, 638.4564);
        recover(mix, reference, 8248.337106, 23570.2308, 6895.549015, 23117.4209);
        recover(mix, reference, 6497.793583, 929.3448, 5536.620645, 1053.4980);
    }
}

/*
 * Cold gas has a negative energy, because the enthalpies refer to 298.15 K, and
 * air has an energy of zero near 416 K.
 */
TEST_CASE("Equilibrium density and energy update finds every state of a grid",
          "[thermo][equilibrium]")
{
    const double T_start[]  = {300.0, 2000.0, 5000.0, 9000.0, 14000.0};
    const double P_start[]  = {100.0, 1.0e4, 1.0e6};
    const double T_target[] = {250.0, 420.0, 3000.0, 6000.0, 11000.0};
    const double P_target[] = {300.0, 3.0e4, 3.0e5};

    const char* names[] = {"air_11", "air_5"};
    for (const char* name : names) {
        SECTION(name) {
            Mixture mix(equilibrium(name)), reference(equilibrium(name));
            for (double T0 : T_start)
                for (double P0 : P_start)
                    for (double T1 : T_target)
                        for (double P1 : P_target)
                            recover(mix, reference, T0, P0, T1, P1);
        }
    }
}

/*
 * The energy density of this state is -320 J/m^3, while the enthalpy and
 * pressure terms it is the difference of are near 2e4 J/m^3.  A tolerance of
 * 1e-12 relative to the energy is then below the rounding errors of these terms.
 */
TEST_CASE("Equilibrium density and energy update allows for rounding near zero energy",
          "[thermo][equilibrium]")
{
    Mixture mix(equilibrium("CO2_8")), reference(equilibrium("CO2_8"));
    recover(mix, reference, 736.810152, 309616.8325, 2908.761018, 3159.1438);

    SECTION("An energy of zero or next to it") {
        Mixture air(equilibrium("air_11"));
        const double starts[][2] =
            {{300.0, 101325.0}, {1000.0, 1000.0}, {6000.0, 20000.0}};
        const double densities[] = {1.0e-4, 1.0e-2, 1.0};
        const double energies[]  = {0.0, 1.0e-3, -1.0e-3, 1.0, -1.0};

        for (const auto& start : starts) {
            for (double rho : densities) {
                for (double e : energies) {
                    INFO("from " << start[0] << " K, density " << rho
                        << " kg/m^3, energy " << e << " J/kg");
                    air.setState(&start[1], &start[0], 1);
                    const double rhoe = rho*e;
                    REQUIRE_NOTHROW(air.setState(&rho, &rhoe, 0));
                    CHECK(air.density() == Approx(rho).epsilon(1.0e-10));
                    CHECK(air.mixtureEnergyMass() ==
                        Approx(e).margin(1.0e-9*air.P()/rho));
                    CHECK(air.T() == Approx(416.40).epsilon(1.0e-4));
                }
            }
        }
    }
}

TEST_CASE("Equilibrium density and energy update keeps the state if no temperature fits",
          "[thermo][equilibrium]")
{
    Mixture mix(equilibrium("air_11")), reference(equilibrium("air_11"));
    double T = 6000.0, P = 20000.0;
    mix.setState(&P, &T, 1);
    reference.setState(&P, &T, 1);

    const std::vector<double> before = snapshot(mix);
    const double cp_before = mix.mixtureEquilibriumCpMass();

    // Below the energy that the gas has at zero temperature
    const double rho  = mix.density();
    const double rhoe = -1.0e7*rho;
    std::string message;
    try {
        mix.setState(&rho, &rhoe, 0);
    } catch (Error& e) {
        message = e.what();
    }
    CHECK(message.find("Equil energy recovery") != std::string::npos);
    CHECK(message.find("The state before the call is kept") !=
        std::string::npos);

    // Nothing has changed, the derivatives of the composition included
    CHECK(snapshot(mix) == before);
    CHECK(mix.mixtureEquilibriumCpMass() == Approx(cp_before).epsilon(1.0e-10));
    CHECK(mix.mixtureEquilibriumCpMass() ==
        Approx(reference.mixtureEquilibriumCpMass()).epsilon(1.0e-10));

    // The next request gives what a mixture gives that was never refused
    double T1 = 4000.0, P1 = 50000.0;
    Mixture target(equilibrium("air_11"));
    target.setState(&P1, &T1, 1);
    const double rho1  = target.density();
    const double rhoe1 = rho1*target.mixtureEnergyMass();
    mix.setState(&rho1, &rhoe1, 0);
    reference.setState(&rho1, &rhoe1, 0);
    CHECK(mix.T() == Approx(reference.T()).epsilon(1.0e-12));
    CHECK(mix.P() == Approx(reference.P()).epsilon(1.0e-12));
    CHECK(mix.T() == Approx(T1).epsilon(1.0e-9));
}

TEST_CASE("Equilibrium density and energy update refuses input that is not a number",
          "[thermo][equilibrium]")
{
    Mixture mix(equilibrium("air_11"));
    double T = 6000.0, P = 20000.0;
    mix.setState(&P, &T, 1);

    const std::vector<double> before = snapshot(mix);
    const double rho  = mix.density();
    const double rhoe = rho*mix.mixtureEnergyMass();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();

    const double refused[][2] = {
        {nan, rhoe}, {inf, rhoe}, {-inf, rhoe}, {0.0, rhoe}, {-rho, rhoe},
        {rho, nan}, {rho, inf}, {rho, -inf}
    };

    for (const auto& input : refused) {
        INFO("density " << input[0] << ", energy density " << input[1]);
        std::string message;
        try {
            mix.setState(&input[0], &input[1], 0);
        } catch (Error& e) {
            message = e.what();
        }
        CHECK(message.find("Equil state input") != std::string::npos);
        CHECK(snapshot(mix) == before);
    }

    // The valid request still works
    mix.setState(&rho, &rhoe, 0);
    CHECK(mix.T() == Approx(T).epsilon(1.0e-9));
    CHECK(mix.P() == Approx(P).epsilon(1.0e-9));
}
