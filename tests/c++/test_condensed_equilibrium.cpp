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
#include <string>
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

namespace {

// Derivatives of the controls computed outside the library by centred
// differences of the independent solution: mole fractions over all species
// with temperature (1/K) and pressure (1/Pa), density with pressure at fixed
// temperature (kg/(m3 Pa)), equilibrium heat capacity at constant volume
// (J/(kg K)), ratio of the equilibrium heat capacities and sound speed (m/s)
struct Derivatives {
    double dXdT [4];
    double dXdP [4];
    double dRhodP;
    double cv;
    double gamma;
    double sound_speed;
};

const Derivatives DERIVATIVES [] = {
    {{0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0},
     3.20921581559e-06, 1259.84021897, 1.16489001135, 602.480505177},
    {{0.0, 0.000776833152076, -0.000776833152055, 0.0},
     {0.0, -5.80865265470e-07, 5.80865265609e-07, 0.0},
     6.45712079472e-06, 3311.45756972, 1.26818744723, 443.171955236},
    {{0.0, 0.000576538550810, -0.000288269275398, -0.000288269275339},
     {0.0, -2.49560857465e-07, 1.24780428733e-07, 1.24780428767e-07},
     6.17549265503e-06, 3526.28814381, 1.13744070281, 429.169230900}
};

} // namespace

TEST_CASE("Equilibrium with a liquid or solid: derivatives of the mole fractions",
    "[thermo][equilibrium]")
{
    for (int k = 0; k < 3; ++k) {
        const Control& c = CONTROLS[k];
        const Derivatives& d = DERIVATIVES[k];
        INFO(c.species);
        Mixture mix(options(c));
        setElements(mix, c);
        const int ns = mix.nSpecies();
        double P = 101325.0, T = c.T;

        mix.setState(&P, &T, 1);
        std::vector<double> dXdT(ns), dXdP(ns);
        mix.dXidT(dXdT.data());
        mix.dXidP(dXdP.data());

        // The fractions of all species keep summing to one
        double sumT = 0.0, sumP = 0.0;
        for (int i = 0; i < ns; ++i) {
            sumT += dXdT[i];
            sumP += dXdP[i];
        }
        CHECK(std::abs(sumT) < 1.0e-15);
        CHECK(std::abs(sumP) < 1.0e-18);

        for (int i = 0; i < ns; ++i) {
            INFO(mix.speciesName(i));
            CHECK(dXdT[i] == Approx(d.dXdT[i]).epsilon(1.0e-6).margin(1e-12));
            CHECK(dXdP[i] == Approx(d.dXdP[i]).epsilon(1.0e-6).margin(1e-15));
        }

        // Against centred differences of the library's own equilibrium
        const double hT = 0.01, hP = 1.0;
        std::vector<double> up(ns), down(ns);
        double Tp = T + hT, Tm = T - hT, Pp = P + hP, Pm = P - hP;
        mix.setState(&P, &Tp, 1);
        std::copy(mix.X(), mix.X() + ns, up.begin());
        mix.setState(&P, &Tm, 1);
        std::copy(mix.X(), mix.X() + ns, down.begin());
        for (int i = 0; i < ns; ++i) {
            INFO(mix.speciesName(i));
            CHECK(dXdT[i] == Approx((up[i]-down[i])/(2.0*hT))
                .epsilon(1.0e-5).margin(1.0e-10));
        }
        mix.setState(&Pp, &T, 1);
        std::copy(mix.X(), mix.X() + ns, up.begin());
        mix.setState(&Pm, &T, 1);
        std::copy(mix.X(), mix.X() + ns, down.begin());
        for (int i = 0; i < ns; ++i) {
            INFO(mix.speciesName(i));
            CHECK(dXdP[i] == Approx((up[i]-down[i])/(2.0*hP))
                .epsilon(1.0e-5).margin(1.0e-13));
        }
    }
}

TEST_CASE("Equilibrium with a liquid or solid: density derivative, heat capacity and sound speed",
    "[thermo][equilibrium]")
{
    for (int k = 0; k < 3; ++k) {
        const Control& c = CONTROLS[k];
        const Derivatives& d = DERIVATIVES[k];
        INFO(c.species);
        Mixture mix(options(c));
        setElements(mix, c);
        double P = 101325.0, T = c.T;
        mix.setState(&P, &T, 1);

        const double dRhodP = mix.dRhodP();
        const double cp = mix.mixtureEquilibriumCpMass();
        const double cv = mix.mixtureEquilibriumCvMass();
        const double gamma = mix.mixtureEquilibriumGamma();
        const double sound_speed = mix.equilibriumSoundSpeed();

        CHECK(dRhodP == Approx(d.dRhodP).epsilon(1.0e-7));
        CHECK(cv == Approx(d.cv).epsilon(1.0e-7));
        CHECK(gamma == Approx(d.gamma).epsilon(1.0e-7));
        CHECK(sound_speed == Approx(d.sound_speed).epsilon(1.0e-7));

        // Relations between them
        CHECK(gamma == Approx(cp/cv).epsilon(1.0e-12));
        CHECK(sound_speed ==
            Approx(std::sqrt(gamma/dRhodP)).epsilon(1.0e-12));

        // The density and the energy by centred differences of the library
        const double hT = 0.01, hP = 1.0;
        double Tp = T + hT, Tm = T - hT, Pp = P + hP, Pm = P - hP;
        mix.setState(&Pp, &T, 1);
        const double rho_Pp = mix.density(), e_Pp = mix.mixtureEnergyMass();
        mix.setState(&Pm, &T, 1);
        const double rho_Pm = mix.density(), e_Pm = mix.mixtureEnergyMass();
        mix.setState(&P, &Tp, 1);
        const double rho_Tp = mix.density(), e_Tp = mix.mixtureEnergyMass();
        mix.setState(&P, &Tm, 1);
        const double rho_Tm = mix.density(), e_Tm = mix.mixtureEnergyMass();

        const double drdp = (rho_Pp - rho_Pm)/(2.0*hP);
        const double drdt = (rho_Tp - rho_Tm)/(2.0*hT);
        const double dedp = (e_Pp - e_Pm)/(2.0*hP);
        const double dedt = (e_Tp - e_Tm)/(2.0*hT);
        CHECK(dRhodP == Approx(drdp).epsilon(1.0e-6));
        // Energy with temperature at fixed density
        CHECK(cv == Approx(dedt - dedp*drdt/drdp).epsilon(1.0e-5));
    }
}

TEST_CASE("Equilibrium with a solid: derivatives when the number of moles changes",
    "[thermo][equilibrium]")
{
    // Nitrogen that dissociates, N2 = 2 N, and carries graphite.  The moles
    // of gas grow with temperature while those of graphite stay, so that the
    // fraction of graphite over all species falls.  (Graphite at this
    // temperature is arithmetic only.)
    MixtureOptions opts;
    opts.setSpeciesDescriptor("N N2 C(gr)");
    opts.setStateModel("Equil");
    opts.setThermodynamicDatabase("NASA-9");
    Mixture mix(opts);
    std::vector<double> xe(mix.nElements(), 0.0);
    xe[mix.elementIndex("N")] = 2.0;
    xe[mix.elementIndex("C")] = 1.0;
    mix.setDefaultComposition(xe.data());

    double P = 101325.0, T = 5500.0;
    mix.setState(&P, &T, 1);
    REQUIRE(mix.X()[0] > 0.02);
    REQUIRE(mix.X()[2] > 0.3);

    std::vector<double> dXdT(3), dXdP(3);
    mix.dXidT(dXdT.data());
    mix.dXidP(dXdP.data());
    const double dRhodP = mix.dRhodP();
    const double cv = mix.mixtureEquilibriumCvMass();
    const double gamma = mix.mixtureEquilibriumGamma();
    const double sound_speed = mix.equilibriumSoundSpeed();
    const double cp = mix.mixtureEquilibriumCpMass();

    CHECK(std::abs(dXdT[0] + dXdT[1] + dXdT[2]) < 1.0e-15);
    CHECK(std::abs(dXdP[0] + dXdP[1] + dXdP[2]) < 1.0e-18);
    CHECK(dXdT[0] > 0.0);     // more atoms
    CHECK(dXdT[2] < 0.0);     // the same graphite among more moles
    CHECK(dXdP[2] > 0.0);

    const double hT = 0.05, hP = 5.0;
    double Tp = T + hT, Tm = T - hT, Pp = P + hP, Pm = P - hP;
    std::vector<double> up(3), down(3);

    mix.setState(&P, &Tp, 1);
    std::copy(mix.X(), mix.X() + 3, up.begin());
    const double rho_Tp = mix.density(), e_Tp = mix.mixtureEnergyMass();
    mix.setState(&P, &Tm, 1);
    std::copy(mix.X(), mix.X() + 3, down.begin());
    const double rho_Tm = mix.density(), e_Tm = mix.mixtureEnergyMass();
    for (int i = 0; i < 3; ++i) {
        INFO(mix.speciesName(i));
        CHECK(dXdT[i] == Approx((up[i]-down[i])/(2.0*hT)).epsilon(1.0e-5));
    }

    mix.setState(&Pp, &T, 1);
    std::copy(mix.X(), mix.X() + 3, up.begin());
    const double rho_Pp = mix.density(), e_Pp = mix.mixtureEnergyMass();
    mix.setState(&Pm, &T, 1);
    std::copy(mix.X(), mix.X() + 3, down.begin());
    const double rho_Pm = mix.density(), e_Pm = mix.mixtureEnergyMass();
    for (int i = 0; i < 3; ++i) {
        INFO(mix.speciesName(i));
        CHECK(dXdP[i] == Approx((up[i]-down[i])/(2.0*hP)).epsilon(1.0e-5));
    }

    const double drdp = (rho_Pp - rho_Pm)/(2.0*hP);
    const double drdt = (rho_Tp - rho_Tm)/(2.0*hT);
    const double dedp = (e_Pp - e_Pm)/(2.0*hP);
    const double dedt = (e_Tp - e_Tm)/(2.0*hT);
    CHECK(dRhodP == Approx(drdp).epsilon(1.0e-6));
    CHECK(cv == Approx(dedt - dedp*drdt/drdp).epsilon(1.0e-5));
    CHECK(gamma == Approx(cp/cv).epsilon(1.0e-12));
    CHECK(sound_speed == Approx(std::sqrt(gamma/dRhodP)).epsilon(1.0e-12));
}

/**
 * Only the gas carries pressure, and the unit volume is that of the gas.  A
 * species list without gas species has neither: before, the equilibrium
 * model gave such a state a density of zero and an energy that is not finite.
 * It now refuses the list.  The composition functions still answer with the
 * model of frozen chemistry.
 */
TEST_CASE("The equilibrium model refuses a species list without gas species",
    "[thermo][equilibrium]")
{
    for (const char* list : {"C(gr)", "Na(cr) Na(L)"}) {
        MixtureOptions opts;
        opts.setSpeciesDescriptor(list);
        opts.setThermodynamicDatabase("NASA-9");

        for (const char* model : {"Equil", "EquilTP"}) {
            INFO(list << " with " << model);
            opts.setStateModel(model);
            try {
                Mixture mix(opts);
                FAIL("a list without gas species was accepted");
            } catch (const Error& e) {
                CHECK(std::string(e.what()).find("no gas species") !=
                    std::string::npos);
            }
        }

        INFO(list << " with ChemNonEq1T");
        opts.setStateModel("ChemNonEq1T");
        Mixture mix(opts);
        REQUIRE(mix.nGas() == 0);

        // Below and above the melting point of sodium, 371 K
        for (double T : {300.0, 400.0}) {
            std::vector<double> x(mix.nSpecies(), -1.0);
            const double xe = 1.0;
            REQUIRE(mix.equilibriumComposition(
                T, ONEATM, &xe, x.data()).first >= 0);
            if (mix.nSpecies() == 1) {
                CHECK(x[0] == 1.0);
            } else {
                const int liquid = mix.speciesIndex("Na(L)");
                const int solid  = mix.speciesIndex("Na(cr)");
                REQUIRE(liquid >= 0);
                REQUIRE(solid >= 0);
                const double melted = T > 371.0 ? 1.0 : 0.0;
                CHECK(x[liquid] == Approx(melted).margin(1.0e-12));
                CHECK(x[solid]  == Approx(1.0 - melted).margin(1.0e-12));
            }
        }
    }

    // One gas species beside the solid is enough, with or without atoms for
    // the solid
    MixtureOptions opts;
    opts.setSpeciesDescriptor("N2 C(gr)");
    opts.setThermodynamicDatabase("NASA-9");
    opts.setStateModel("Equil");
    Mixture mix(opts);
    REQUIRE(mix.nGas() == 1);

    std::vector<double> xe(mix.nElements(), 0.0);
    xe[mix.elementIndex("N")] = 1.0;
    double PT [] = {ONEATM, 1000.0};
    mix.setState(xe.data(), PT, 2);
    CHECK(mix.X()[mix.speciesIndex("N2")] == Approx(1.0).epsilon(1.0e-12));
    const double nitrogen =
        ONEATM*mix.speciesMw(mix.speciesIndex("N2"))/(RU*1000.0);
    CHECK(mix.density() == Approx(nitrogen).epsilon(1.0e-12));

    xe[mix.elementIndex("C")] = 2.0;
    mix.setState(xe.data(), PT, 2);
    CHECK(mix.X()[mix.speciesIndex("C(gr)")] == Approx(0.8).epsilon(1.0e-12));
    CHECK(mix.density() > 0.0);
    CHECK(std::isfinite(mix.mixtureEnergyMass()));
}
