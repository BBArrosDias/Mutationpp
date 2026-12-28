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

// Equilibrium of a gas with a liquid or solid.  Three small control problems
// at 101,325 Pa whose answers were computed outside the library from the
// NASA-9 fits: nitrogen that carries graphite, nitrogen over liquid sodium,
// and nitrogen with CO, CO2 and graphite.  Only the gas carries pressure; the
// density counts all species in the volume.

#include "mutation++.h"
#include <catch.hpp>

#include <cmath>
#include <vector>

using namespace Mutation;
using namespace Catch;

namespace {

struct Control {
    const char* species;
    const char* elements [3];    // elements and
    double moles [3];            // their moles (0 ends the list)
    double T;
    double X [4];                // equilibrium mole fractions of all species
    double density;              // kg/m3, all species
    double energy;               // J/kg
    double frozen_cv;            // J/(kg K)
    double frozen_gamma;
    double frozen_sound_speed;   // m/s
};

const Control CONTROLS [] = {
    {"N2 C(gr)", {"N", "C", ""}, {2.0, 1.0, 0.0}, 1500.0, {0.5, 0.5, 0.0, 0.0},
     0.32517379249, 1228850.30186, 1259.84021919, 1.16489001157, 602.480505258},
    {"N2 Na Na(L)", {"N", "Na", ""}, {2.0, 1.0, 0.0}, 950.0,
     {0.5, 0.0531964487078, 0.446803551292, 0.0},
     0.591352101024, 855639.440451, 1002.16627857, 1.17997288465, 449.646531692},
    {"N2 CO CO2 C(gr)", {"N", "C", "O"}, {0.4, 0.5, 0.1}, 950.0,
     {0.285714285714, 0.0838719727886, 0.0294925850343, 0.600921156463},
     0.606516500773, -494554.701934, 1221.28942331, 1.14398982054, 437.167709184}
};

MixtureOptions options(const Control& c)
{
    MixtureOptions opts;
    opts.setSpeciesDescriptor(c.species);
    opts.setStateModel("Equil");
    opts.setThermodynamicDatabase("NASA-9");
    return opts;
}

void setElements(Mixture& mix, const Control& c)
{
    std::vector<double> xe(mix.nElements(), 0.0);
    for (int i = 0; i < 3 && c.moles[i] > 0.0; ++i) {
        REQUIRE(mix.elementIndex(c.elements[i]) >= 0);
        xe[mix.elementIndex(c.elements[i])] = c.moles[i];
    }
    mix.setDefaultComposition(xe.data());
}

} // namespace

TEST_CASE("Equilibrium with a liquid or solid: density and energy of the controls",
    "[thermo][equilibrium]")
{
    for (int k = 0; k < 3; ++k) {
        const Control& c = CONTROLS[k];
        INFO(c.species);
        Mixture mix(options(c));
        setElements(mix, c);
        double P = 101325.0, T = c.T;
        mix.setState(&P, &T, 1);
        const int ns = mix.nSpecies();

        for (int i = 0; i < ns; ++i) {
            INFO(mix.speciesName(i));
            CHECK(mix.X()[i] == Approx(c.X[i]).epsilon(1.0e-7));
        }
        CHECK(mix.P() == P);
        CHECK(mix.density() == Approx(c.density).epsilon(1.0e-8));
        CHECK(mix.mixtureEnergyMass() == Approx(c.energy).epsilon(1.0e-8));

        // The gas alone fills the volume at this pressure
        double gas = 0.0;
        for (int i = 0; i < mix.nGas(); ++i)
            gas += mix.X()[i];
        CHECK(mix.gasNumberDensity() == Approx(P/(KB*T)).epsilon(1.0e-12));
        CHECK(mix.numberDensity()*gas ==
            Approx(P/(KB*T)).epsilon(1.0e-12));
    }
}

TEST_CASE("Equilibrium with a liquid or solid: species energies and frozen properties",
    "[thermo][equilibrium]")
{
    for (int k = 0; k < 3; ++k) {
        const Control& c = CONTROLS[k];
        INFO(c.species);
        Mixture mix(options(c));
        setElements(mix, c);
        double P = 101325.0, T = c.T;
        mix.setState(&P, &T, 1);
        const int ns = mix.nSpecies(), ng = mix.nGas();
        REQUIRE(ng == ns - 1);

        std::vector<double> h(ns), e(ns), cp(ns), cv(ns);
        mix.getEnthalpiesMass(h.data());
        mix.getEnergiesMass(e.data());
        mix.getCpsMass(cp.data());
        mix.getCvsMass(cv.data());

        for (int i = 0; i < ng; ++i) {
            INFO(mix.speciesName(i));
            const double R = RU / mix.speciesMw(i);
            CHECK(e[i] == Approx(h[i] - R*T).epsilon(1.0e-12));
            CHECK(cv[i] == Approx(cp[i] - R).epsilon(1.0e-12));
        }
        CHECK(e[ng] == h[ng]);
        CHECK(cv[ng] == cp[ng]);

        // The mixture energy three ways
        double from_species = 0.0;
        for (int i = 0; i < ns; ++i)
            from_species += mix.Y()[i] * e[i];
        double energies [1];
        mix.mixtureEnergies(energies);
        const double energy = mix.mixtureHMass() - P/mix.density();
        CHECK(mix.mixtureEnergyMass() == Approx(energy).epsilon(1.0e-12));
        CHECK(from_species == Approx(energy).epsilon(1.0e-11));
        CHECK(energies[0] == Approx(energy).epsilon(1.0e-11));
        CHECK(energies[0] == Approx(c.energy).epsilon(1.0e-8));

        // Frozen properties at the equilibrium composition
        CHECK(mix.mixtureFrozenCvMass() ==
            Approx(c.frozen_cv).epsilon(1.0e-8));
        CHECK(mix.mixtureFrozenGamma() ==
            Approx(c.frozen_gamma).epsilon(1.0e-8));
        CHECK(mix.frozenSoundSpeed() ==
            Approx(c.frozen_sound_speed).epsilon(1.0e-8));
        CHECK(mix.frozenSoundSpeed() == Approx(std::sqrt(
            mix.mixtureFrozenGamma()*P/mix.density())).epsilon(1.0e-12));
    }
}
