/*
 * Copyright 2026 von Karman Institute for Fluid Dynamics (VKI)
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
#include <string>
#include <vector>

using namespace Mutation;
using namespace Catch;

/*
 * A mixture may hold liquid and solid species next to the gas.  They carry no
 * pressure, and the density of the library is the mass of the gas alone in a
 * unit volume.  The energy is counted per kg of all species; that of a liquid
 * or solid species is its enthalpy.
 */

namespace {

Mixture* newMixture(
    const char* const species, const char* const state_model,
    const char* const database = "NASA-9")
{
    MixtureOptions opts;
    opts.setSpeciesDescriptor(species);
    opts.setThermodynamicDatabase(database);
    opts.setStateModel(state_model);
    return new Mixture(opts);
}

/// Sets the equilibrium state for the given amounts of the elements.
void equilibrium(
    Mixture& mix, const double T, const double P, const char* const names[],
    const double amounts[], const int n)
{
    std::vector<double> xe(mix.nElements(), 0.0);
    for (int i = 0; i < n; ++i) {
        const int k = mix.elementIndex(names[i]);
        REQUIRE(k >= 0);
        xe[k] = amounts[i];
    }
    mix.setDefaultComposition(xe.data());
    mix.setState(&P, &T, 1);
}

/**
 * Compares the library with values counted here from the mole fractions of the
 * present state, for a mixture with one temperature.
 */
void checkGasAlone(Mixture& mix)
{
    const int ns = mix.nSpecies();
    const int ng = mix.nGas();
    const double T = mix.T(), P = mix.P();

    const std::vector<double> X(mix.X(), mix.X()+ns), Y(mix.Y(), mix.Y()+ns);
    double gas = 0.0, gas_mass = 0.0, all_mass = 0.0;
    for (int j = 0; j < ns; ++j) {
        all_mass += X[j]*mix.speciesMw(j);
        if (j < ng) {
            gas += X[j];
            gas_mass += X[j]*mix.speciesMw(j);
        }
    }
    REQUIRE(gas > 0.0);

    // Moles of gas in a cubic metre times the mass of a mole of gas
    const double rho = P/(RU*T)*gas_mass/gas;
    CHECK(mix.density() == Approx(rho).epsilon(1.e-12));
    CHECK(mix.density(T, P, X.data()) == Approx(rho).epsilon(1.e-12));
    CHECK(mix.pressure(T, mix.density(), Y.data()) == Approx(P).epsilon(1.e-12));
    CHECK(mix.numberDensity() == Approx(P/(KB*T)).epsilon(1.e-12));

    // The densities of the gas species add up to it
    std::vector<double> rhoi(ns, 0.0);
    mix.densities(rhoi.data());
    double sum = 0.0;
    for (int j = 0; j < ng; ++j) {
        INFO(mix.speciesName(j));
        CHECK(rhoi[j] == Approx(rho*X[j]*mix.speciesMw(j)/gas_mass)
            .epsilon(1.e-12).margin(1.e-300));
        sum += rhoi[j];
    }
    CHECK(sum == Approx(rho).epsilon(1.e-12));

    // Enthalpy and energy differ by R T / M for a gas species only, and the two
    // heat capacities by R / M
    std::vector<double> h(ns), e(ns), cp(ns), cv(ns), cpr(ns), cvr(ns);
    mix.getEnthalpiesMass(h.data());
    mix.getEnergiesMass(e.data());
    mix.getCpsMass(cp.data());
    mix.getCvsMass(cv.data());
    mix.speciesCpOverR(cpr.data());
    mix.speciesCvOverR(cvr.data(), NULL, NULL, NULL, NULL);

    double energy = 0.0, cvmix = 0.0, scale = 0.0;
    for (int j = 0; j < ns; ++j) {
        INFO(mix.speciesName(j));
        if (j < ng) {
            CHECK(h[j] - e[j] == Approx(RU*T/mix.speciesMw(j)).epsilon(1.e-9));
            CHECK(cp[j] - cv[j] == Approx(RU/mix.speciesMw(j)).epsilon(1.e-9));
            CHECK(cpr[j] - cvr[j] == Approx(1.0).epsilon(1.e-12));
        } else {
            CHECK(e[j] == h[j]);
            CHECK(cv[j] == cp[j]);
            CHECK(cvr[j] == cpr[j]);
        }
        energy += Y[j]*e[j];
        cvmix += Y[j]*cv[j];
        scale += Y[j]*std::abs(h[j]);
    }

    // Of the mixture: per kg of all species, the volume being that of the gas
    const double tol = 1.e-12*(scale + RU*T/all_mass);
    CHECK(mix.mixtureEnergyMass() == Approx(energy).margin(tol));
    CHECK(mix.mixtureEnergyMass() ==
        Approx(mix.mixtureHMass() - gas*RU*T/all_mass).margin(tol));
    CHECK(mix.mixtureEnergyMole() ==
        Approx(mix.mixtureEnergyMass()*all_mass).margin(tol*all_mass));
    CHECK(mix.mixtureFrozenCvMass() == Approx(cvmix).epsilon(1.e-12));
}

} // namespace


TEST_CASE("The density is that of the gas when graphite is present",
        "[thermodynamic][equilibrium]"
)
{
    Mixture& mix = *newMixture("N2 O2 CO CO2 C(gr)", "Equil");
    REQUIRE(mix.nGas() == 4);
    const int solid = mix.speciesIndex("C(gr)");
    REQUIRE(solid == 4);

    // More carbon than the oxygen can take: the rest is graphite
    const char* const names[] = {"C", "N", "O"};
    const double rich[] = {0.5, 0.4, 0.1};
    equilibrium(mix, 2000., ONEATM, names, rich, 3);
    CHECK(mix.X()[solid] == Approx(0.4/0.7).epsilon(1.e-3));
    checkGasAlone(mix);

    // By hand: the gas is 0.2 N2 and 0.1 CO with traces of CO2, so that a mole
    // of it weighs 28.012 g.  Graphite would add more than half as much again.
    CHECK(mix.density() ==
        Approx(ONEATM*28.012e-3/(8.314472*2000.)).epsilon(1.e-4));

    // The energy lies below the enthalpy by the pressure times the volume of
    // the gas, which is R T for each of the 0.3 moles of gas among the 0.7
    const double pv = mix.mixtureHMass() - mix.mixtureEnergyMass();
    CHECK(pv == Approx(0.3/0.7*8.314472*2000./mix.mixtureMw()).epsilon(1.e-3));

    // Without graphite in the state, the species in the list changes nothing:
    // the mixture is a gas of all its moles
    const double lean[] = {0.1, 0.4, 0.5};
    equilibrium(mix, 2000., ONEATM, names, lean, 3);
    REQUIRE(mix.X()[solid] == 0.0);
    checkGasAlone(mix);
    CHECK(mix.density() ==
        Approx(ONEATM*mix.mixtureMw()/(RU*2000.)).epsilon(1.e-12));
    CHECK(mix.mixtureHMass() - mix.mixtureEnergyMass() ==
        Approx(RU*2000./mix.mixtureMw()).epsilon(1.e-9));

    delete &mix;
}


TEST_CASE("The density is that of the gas above liquid sodium",
        "[thermodynamic][equilibrium]"
)
{
    Mixture& mix = *newMixture("N2 Na Na2 Na(cr) Na(L)", "Equil");
    REQUIRE(mix.nGas() == 3);
    const int liquid = mix.speciesIndex("Na(L)");

    const char* const names[] = {"N", "Na"};
    const double amounts[] = {0.5, 0.5};
    equilibrium(mix, 1000., ONEATM, names, amounts, 2);
    REQUIRE(mix.X()[liquid] > 0.5);
    checkGasAlone(mix);

    // The vapour holds little of the sodium, so that the gas is lighter than
    // the mixture: all species in the volume of the gas would be 0.726 kg/m^3
    CHECK(mix.density() == Approx(0.3337).epsilon(1.e-3));

    // Above the boiling point everything is gas
    equilibrium(mix, 1400., ONEATM, names, amounts, 2);
    REQUIRE(mix.X()[liquid] == 0.0);
    checkGasAlone(mix);
    CHECK(mix.density() ==
        Approx(ONEATM*mix.mixtureMw()/(RU*1400.)).epsilon(1.e-12));

    delete &mix;
}


TEST_CASE("Graphite dust in a frozen gas carries no pressure",
        "[thermodynamic]"
)
{
    Mixture& mix = *newMixture("N2 O2 CO CO2 C(gr)", "ChemNonEq1T");
    REQUIRE(mix.nGas() == 4);
    const int n2 = mix.speciesIndex("N2");
    const int co = mix.speciesIndex("CO");
    const int dust = mix.speciesIndex("C(gr)");

    // A cubic metre at 2000 K with 0.15 kg of nitrogen and 0.10 kg of dust.
    // By hand: 0.15/0.0280134 mol of gas, times 8.314472 J/(mol K), times T.
    std::vector<double> rho(mix.nSpecies(), 0.0);
    rho[n2] = 0.15;
    rho[dust] = 0.10;
    double T = 2000.;
    mix.setState(rho.data(), &T, 1);
    CHECK(mix.P() == Approx(89041.0).epsilon(2.e-6));
    CHECK(mix.density() == Approx(0.15).epsilon(1.e-13));
    checkGasAlone(mix);

    // With a second gas species
    rho[co] = 0.02;
    mix.setState(rho.data(), &T, 1);
    const double moles = 0.15/mix.speciesMw(n2) + 0.02/mix.speciesMw(co);
    const double P = mix.P();
    CHECK(P == Approx(moles*RU*T).epsilon(1.e-13));
    CHECK(mix.density() == Approx(0.17).epsilon(1.e-13));
    CHECK(mix.X()[dust] == Approx(
        0.10/mix.speciesMw(dust)/(moles + 0.10/mix.speciesMw(dust)))
        .epsilon(1.e-13));
    checkGasAlone(mix);

    std::vector<double> gas(mix.nSpecies(), -1.0);
    mix.densities(gas.data());
    for (int j = 0; j < mix.nGas(); ++j)
        CHECK(gas[j] == Approx(rho[j]).epsilon(1.e-13).margin(1.e-300));

    // The energy in the volume is the enthalpy of all species less the
    // pressure, and it gives back the temperature
    const double total = 0.27;
    double rhoe = total*mix.mixtureEnergyMass();
    CHECK(rhoe == Approx(total*mix.mixtureHMass() - P).epsilon(1.e-12));

    double other = 900.;
    mix.setState(rho.data(), &other, 1);
    mix.setState(rho.data(), &rhoe, 0);
    CHECK(mix.T() == Approx(2000.).epsilon(1.e-9));
    CHECK(mix.P() == Approx(P).epsilon(1.e-9));

    // More or less dust changes neither the pressure nor the density
    const double amounts[] = {0.0, 5.0};
    for (int k = 0; k < 2; ++k) {
        rho[dust] = amounts[k];
        mix.setState(rho.data(), &T, 1);
        CHECK(mix.P() == P);
        CHECK(mix.density() == Approx(0.17).epsilon(1.e-13));
        checkGasAlone(mix);
    }

    // Dust alone is no gas
    rho[n2] = rho[co] = 0.0;
    rho[dust] = 0.10;
    CHECK_THROWS(mix.setState(rho.data(), &T, 1));

    delete &mix;
}
