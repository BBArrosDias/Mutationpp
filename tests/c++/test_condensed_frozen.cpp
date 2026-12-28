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

// A frozen gas that carries a solid.  Only the gas carries pressure.  The
// density, the number density and the mole and mass fractions count all
// species in the volume, so that their products are the amounts of each
// species.  The volume of the solid itself is neglected, and it has the
// temperature of the gas.

#include "mutation++.h"
#include <catch.hpp>

#include <cmath>
#include <vector>

using namespace Mutation;
using namespace Catch;

namespace {

// Moles per cubic metre of N, O, NO, N2 and O2: 0.30 in all
const double GAS_MOLES [] = {0.02, 0.08, 0.04, 0.10, 0.06};

MixtureOptions dustyAir(bool with_graphite)
{
    MixtureOptions opts("air_5");
    opts.setStateModel("ChemNonEq1T");
    opts.setThermodynamicDatabase("NASA-9");
    opts.setSpeciesDescriptor(
        with_graphite ? "N O NO N2 O2 C(gr)" : "N O NO N2 O2");
    return opts;
}

std::vector<double> partialDensities(const Mixture& mix, double graphite)
{
    std::vector<double> rho(mix.nSpecies());
    for (int i = 0; i < mix.nSpecies(); ++i)
        rho[i] = mix.speciesMw(i) * (i < 5 ? GAS_MOLES[i] : graphite);
    return rho;
}

} // namespace

TEST_CASE("Only the gas carries pressure in a frozen gas with a solid",
    "[thermo]")
{
    Mixture mix(dustyAir(true));
    Mixture gas(dustyAir(false));
    REQUIRE(mix.nGas() == 5);
    REQUIRE(mix.nSpecies() == 6);

    const double T = 3000.0;
    const double graphite [] = {0.0, 0.5, 5.0};

    std::vector<double> rho_gas = partialDensities(gas, 0.0);
    gas.setState(rho_gas.data(), &T, 1);
    const double gas_mass = 0.02*gas.speciesMw(0) + 0.08*gas.speciesMw(1) +
        0.04*gas.speciesMw(2) + 0.10*gas.speciesMw(3) + 0.06*gas.speciesMw(4);

    for (int k = 0; k < 3; ++k) {
        INFO("graphite " << graphite[k] << " mol/m3");
        const std::vector<double> rho = partialDensities(mix, graphite[k]);
        const double solid_mass = graphite[k] * mix.speciesMw(5);
        mix.setState(rho.data(), &T, 1);

        // 0.30 mol/m3 of gas at 3,000 K, whatever the graphite
        CHECK(mix.P() == Approx(0.30 * RU * T).epsilon(1.0e-13));
        CHECK(mix.P() == Approx(7483.024).epsilon(1.0e-6));
        CHECK(mix.P() == Approx(gas.P()).epsilon(1.0e-13));

        // Mass and particles of all species in the volume, and of the gas
        CHECK(mix.density() == Approx(gas_mass + solid_mass).epsilon(1.0e-13));
        CHECK(mix.gasDensity() == Approx(gas_mass).epsilon(1.0e-13));
        CHECK(mix.gasDensity() == Approx(gas.density()).epsilon(1.0e-13));
        CHECK(mix.numberDensity() ==
            Approx((0.30 + graphite[k]) * NA).epsilon(1.0e-13));
        CHECK(mix.gasNumberDensity() == Approx(0.30 * NA).epsilon(1.0e-13));
        CHECK(mix.gasNumberDensity() ==
            Approx(mix.numberDensity(T, mix.P())).epsilon(1.0e-13));

        // The partial densities of all species come back as given
        std::vector<double> out(6, -1.0);
        mix.densities(out.data());
        for (int i = 0; i < 6; ++i) {
            INFO(mix.speciesName(i));
            CHECK(out[i] == Approx(rho[i]).epsilon(1.0e-13).margin(1.0e-300));
            CHECK(mix.numberDensity() * mix.X()[i] / NA == Approx(
                i < 5 ? GAS_MOLES[i] : graphite[k]).epsilon(1.0e-13));
        }

        // The two relations between pressure and density
        CHECK(mix.density(T, mix.P(), mix.X()) ==
            Approx(mix.density()).epsilon(1.0e-13));
        CHECK(mix.pressure(T, mix.density(), mix.Y()) ==
            Approx(mix.P()).epsilon(1.0e-13));
    }
}

TEST_CASE("A solid in a frozen gas has energy equal to enthalpy", "[thermo]")
{
    Mixture mix(dustyAir(true));
    Mixture gas(dustyAir(false));

    const double temperatures [] = {1000.0, 3000.0, 5500.0};
    const double graphite [] = {0.0, 0.5, 5.0};

    for (int j = 0; j < 3; ++j) for (int k = 0; k < 3; ++k) {
        const double T = temperatures[j];
        INFO("T = " << T << ", graphite " << graphite[k] << " mol/m3");
        const std::vector<double> rho = partialDensities(mix, graphite[k]);
        mix.setState(rho.data(), &T, 1);

        std::vector<double> h(6), e(6), cp(6), cv(6);
        mix.getEnthalpiesMass(h.data());
        mix.getEnergiesMass(e.data());
        mix.getCpsMass(cp.data());
        mix.getCvsMass(cv.data());

        for (int i = 0; i < 5; ++i) {
            INFO(mix.speciesName(i));
            const double R = RU / mix.speciesMw(i);
            CHECK(e[i] == Approx(h[i] - R*T).epsilon(1.0e-12));
            CHECK(cv[i] == Approx(cp[i] - R).epsilon(1.0e-12));
        }
        CHECK(e[5] == h[5]);
        CHECK(cv[5] == cp[5]);

        // Mixture: enthalpy less pressure over density, and the same from the
        // species
        const double P = mix.P(), density = mix.density();
        double from_species = 0.0, cv_species = 0.0;
        for (int i = 0; i < 6; ++i) {
            from_species += mix.Y()[i] * e[i];
            cv_species += mix.Y()[i] * cv[i];
        }
        const double energy = mix.mixtureHMass() - P/density;
        CHECK(mix.mixtureEnergyMass() == Approx(energy).epsilon(1.0e-12));
        CHECK(from_species == Approx(energy).epsilon(1.0e-12));
        double energies [1];
        mix.mixtureEnergies(energies);
        CHECK(energies[0] == Approx(energy).epsilon(1.0e-12));

        // cp - cv is the gas constant of the gas moles in a kg of mixture
        const double cpm = mix.mixtureFrozenCpMass();
        const double cvm = mix.mixtureFrozenCvMass();
        CHECK(cvm == Approx(cv_species).epsilon(1.0e-12));
        CHECK(cpm - cvm == Approx(0.30 * RU / density).epsilon(1.0e-10));
        CHECK(mix.mixtureFrozenGamma() == Approx(cpm/cvm).epsilon(1.0e-12));
        CHECK(mix.frozenSoundSpeed() ==
            Approx(std::sqrt(cpm/cvm * P/density)).epsilon(1.0e-12));

        // The graphite adds its enthalpy to the energy in the volume and
        // nothing else: compare with the gas alone in a list without graphite
        const std::vector<double> rho_gas = partialDensities(gas, 0.0);
        gas.setState(rho_gas.data(), &T, 1);
        const double gas_energy = gas.density() * gas.mixtureEnergyMass();
        CHECK(density * mix.mixtureEnergyMass() == Approx(
            gas_energy + rho[5]*h[5]).epsilon(1.0e-11));
        if (k == 0) {
            CHECK(mix.mixtureFrozenGamma() ==
                Approx(gas.mixtureFrozenGamma()).epsilon(1.0e-12));
            CHECK(mix.frozenSoundSpeed() ==
                Approx(gas.frozenSoundSpeed()).epsilon(1.0e-12));
        } else {
            // Dust makes the mixture heavier and its heat capacities closer
            CHECK(mix.mixtureFrozenGamma() < gas.mixtureFrozenGamma());
            CHECK(mix.frozenSoundSpeed() < gas.frozenSoundSpeed());
        }
    }
}

TEST_CASE("A solid in a frozen gas adds its own entropy and no mixing",
    "[thermo]")
{
    Mixture mix(dustyAir(true));
    Mixture gas(dustyAir(false));

    const double temperatures [] = {1000.0, 3000.0, 5500.0};
    const double graphite [] = {0.0, 0.5, 5.0};

    for (int j = 0; j < 3; ++j) for (int k = 0; k < 3; ++k) {
        const double T = temperatures[j];
        INFO("T = " << T << ", graphite " << graphite[k] << " mol/m3");
        const std::vector<double> rho = partialDensities(mix, graphite[k]);
        const std::vector<double> rho_gas = partialDensities(gas, 0.0);
        mix.setState(rho.data(), &T, 1);
        gas.setState(rho_gas.data(), &T, 1);
        REQUIRE(mix.P() == Approx(gas.P()).epsilon(1.0e-13));

        // Entropy in a cubic metre: that of the same gas in a list without
        // graphite, and that of the graphite, which does not depend on the
        // pressure or on how much of it there is
        std::vector<double> s(6);
        mix.speciesSOverR(s.data());
        const double in_gas = gas.density() * gas.mixtureSMass();
        const double in_solid = graphite[k] * s[5] * RU;
        CHECK(mix.density() * mix.mixtureSMass() ==
            Approx(in_gas + in_solid).epsilon(1.0e-12));
        CHECK(mix.mixtureSMole() ==
            Approx(mix.mixtureSMass() * mix.mixtureMw()).epsilon(1.0e-13));

        // By hand from the species: mixing with the fractions inside the gas
        double by_hand = graphite[k] * s[5];
        for (int i = 0; i < 5; ++i)
            by_hand += GAS_MOLES[i] * (s[i] - std::log(GAS_MOLES[i] / 0.30));
        CHECK(mix.mixtureSMole() ==
            Approx(by_hand * RU / (0.30 + graphite[k])).epsilon(1.0e-12));
    }

    // 3,000 K with 0.5 mol/m3 of graphite, computed outside the library
    const double T = 3000.0;
    const std::vector<double> rho = partialDensities(mix, 0.5);
    mix.setState(rho.data(), &T, 1);
    CHECK(mix.mixtureSMass() == Approx(8298.868).epsilon(1.0e-6));
}

TEST_CASE("A frozen gas with a solid returns through each state input",
    "[thermo]")
{
    Mixture mix(dustyAir(true));

    const double temperatures [] = {1000.0, 3000.0, 5500.0};
    const double graphite [] = {0.0, 0.5, 5.0};

    for (int j = 0; j < 3; ++j) for (int k = 0; k < 3; ++k) {
        const double T = temperatures[j];
        INFO("T = " << T << ", graphite " << graphite[k] << " mol/m3");
        const std::vector<double> rho = partialDensities(mix, graphite[k]);
        mix.setState(rho.data(), &T, 1);

        const double P = mix.P(), density = mix.density();
        const std::vector<double> X(mix.X(), mix.X() + 6);
        const std::vector<double> Y(mix.Y(), mix.Y() + 6);
        double total = 0.0;
        for (int i = 0; i < 6; ++i)
            total += rho[i];
        REQUIRE(density == Approx(total).epsilon(1.0e-13));

        // Energy in the volume: the energy per kg of all species
        const double rhoe = total * mix.mixtureEnergyMass();

        // Leave the state, then come back from densities and energy
        const double other = 0.5*T + 200.0;
        mix.setState(rho.data(), &other, 1);
        mix.setState(rho.data(), &rhoe, 0);
        CHECK(mix.T() == Approx(T).epsilon(1.0e-9));
        CHECK(mix.P() == Approx(P).epsilon(1.0e-9));

        // From mass fractions, pressure and temperature
        mix.setState(rho.data(), &other, 1);
        double PT [] = {P, T};
        mix.setState(Y.data(), PT, 2);
        CHECK(mix.T() == T);
        CHECK(mix.P() == P);
        CHECK(mix.density() == Approx(density).epsilon(1.0e-12));
        for (int i = 0; i < 6; ++i)
            CHECK(mix.X()[i] == Approx(X[i]).epsilon(1.0e-12).margin(1e-300));
    }
}

TEST_CASE("Graphite alone in a frozen state has no pressure and is refused",
    "[thermo]")
{
    Mixture mix(dustyAir(true));

    // A valid state first
    const double T = 2000.0;
    std::vector<double> rho = partialDensities(mix, 0.5);
    mix.setState(rho.data(), &T, 1);
    const double P = mix.P();

    const std::vector<double> X(mix.X(), mix.X()+6);

    // No gas in the volume: no pressure, and the state is kept
    std::vector<double> solid(6, 0.0);
    solid[5] = 0.1;
    CHECK_THROWS(mix.setState(solid.data(), &T, 1));
    CHECK(mix.P() == P);
    CHECK(mix.T() == T);

    // Mass fractions of graphite alone with a pressure: there is no gas to
    // carry that pressure.  Refused as well, and the state is kept.
    const double PT [] = {101325.0, 1500.0};
    solid[5] = 1.0;
    CHECK_THROWS(mix.setState(solid.data(), PT, 2));
    CHECK(mix.P() == P);
    CHECK(mix.T() == T);
    for (int i = 0; i < 6; ++i)
        CHECK(mix.X()[i] == X[i]);

    // A millionth of the mass as nitrogen carries it: the nitrogen has the
    // density of nitrogen alone at this pressure, 28.0134 g/mol P/(R T), and
    // the density of all is a million times that.
    std::vector<double> Y(6, 0.0);
    Y[3] = 1.0e-6;
    Y[5] = 1.0 - 1.0e-6;
    REQUIRE_NOTHROW(mix.setState(Y.data(), PT, 2));
    CHECK(mix.P() == PT[0]);
    CHECK(mix.T() == PT[1]);
    const double nitrogen = 0.0280134*PT[0]/(RU*PT[1]);
    CHECK(mix.density() == Approx(nitrogen/1.0e-6).epsilon(1.0e-12));
    CHECK(mix.gasDensity() == Approx(nitrogen).epsilon(1.0e-12));
}
