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
#include <limits>
#include <string>
#include <utility>
#include <vector>

using namespace Mutation;
using namespace Catch;

/*
 * The equilibrium state model takes a density and an energy density.  These
 * are the mass and the energy of all species in a unit volume, liquid and
 * solid species included; only the gas carries pressure.  If the species list
 * holds liquid or solid species, the state is the equilibrium at given
 * temperature and density at the temperature that has this energy.  A liquid
 * or solid may then be present next to its vapour, which no temperature and
 * pressure give.
 */

namespace {

typedef std::vector<std::pair<std::string, double> > Parts;

const char* const SODIUM = "Na Na2 Na(cr) Na(L)";
const char* const GRAPHITE_AIR_SMALL = "N2 O2 CO CO2 C(gr)";
const char* const GRAPHITE_AIR_GAS = "N2 O2 NO N O CO CO2 C C2 C3 CN";
const char* const SIC_AIR =
    "N2 O2 NO N O CO CO2 C C2 C3 CN Si Si2 Si3 SiO SiO2 SiC SiC2 Si2C SiN "
    "Si2N C(gr) SiC(b) SiO2(a-qz) SiO2(b-qz) SiO2(b-crt) SiO2(L) Si(cr) Si(L)";
const char* const TITANIUM_AIR =
    "N2 O2 N O NO Ti TiO TiO2 Ti(a) Ti(b) Ti(L) TiO(a) TiO(b) TiO(c) TiO(L) "
    "TiO2(cr) TiO2(L) Ti2O3(I) Ti2O3(L) Ti3O5(a) Ti3O5(b) Ti3O5(L) Ti4O7(cr) "
    "Ti4O7(L) Ti2O3(I') TiN(cr) TiN(L)";

MixtureOptions equilibrium(const std::string& species)
{
    MixtureOptions opts;
    opts.setSpeciesDescriptor(species);
    opts.setThermodynamicDatabase("NASA-9");
    opts.setStateModel("Equil");
    return opts;
}

// Gives the mixture its amounts of the elements and returns them.
std::vector<double> setElements(Mixture& mix, const Parts& parts)
{
    std::vector<double> xe(mix.nElements(), 0.0);
    for (const auto& part : parts) {
        const int k = mix.elementIndex(part.first);
        REQUIRE(k >= 0);
        xe[k] = part.second;
    }
    mix.setDefaultComposition(xe.data());
    return xe;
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

// The solution that the equilibrium solver holds, from which the derivatives
// of the composition are taken
std::vector<double> solverSolution(Mixture& mix)
{
    std::vector<double> s(mix.nElements() + mix.nPhases());
    mix.elementPotentials(s.data());
    mix.phaseMoles(s.data() + mix.nElements());
    return s;
}

// A state with all species in a unit volume of gas
struct State {
    double T;
    double rho;     // mass of all species [kg/m^3]
    double rhoe;    // energy of all species [J/m^3]
    double P;       // pressure of the gas [Pa]
    double scale;   // size of the terms that the energy is the difference of
    std::vector<double> X;
};

// The density and the energy of all species for mole fractions X at T and P,
// counted here: a mole of species weighs mw and holds the share gas of gas,
// which fills the volume gas*R*T/P and carries the pressure.  A liquid or
// solid species takes no volume and its energy is its enthalpy.
State stateOf(
    const Mixture& mix, const std::vector<double>& X, const double T,
    const double P)
{
    const int ns = mix.nSpecies();
    std::vector<double> h(ns);
    mix.speciesHOverRT(T, h.data());

    double gas = 0.0, mw = 0.0, enthalpy = 0.0, size = 0.0;
    for (int j = 0; j < ns; ++j) {
        if (j < mix.nGas())
            gas += X[j];
        mw += X[j]*mix.speciesMw(j);
        enthalpy += X[j]*h[j];
        size += std::abs(X[j]*h[j]);
    }
    REQUIRE(gas > 0.0);

    State s;
    s.T = T;
    s.P = P;
    s.X = X;
    s.rho = P*mw/(gas*RU*T);
    s.rhoe = s.rho*(enthalpy - gas)*RU*T/mw;
    s.scale = s.rho*size*RU*T/mw + P;
    return s;
}

// The equilibrium at given temperature and density, from the routine for it.
// The mixture is left as it was.
State atDensity(
    const Mixture& mix, const std::vector<double>& xe, const double T,
    const double rho)
{
    std::vector<double> X(mix.nSpecies());
    double P = 0.0;
    REQUIRE(mix.equilibriumCompositionAtDensity(
        T, rho, xe.data(), X.data(), P).first >= 0);
    State s = stateOf(mix, X, T, P);
    CHECK(s.rho == Approx(rho).epsilon(1.0e-9));
    s.rho = rho;
    return s;
}

// Asks the mixture for a state by its density and energy and compares.
void recover(Mixture& mix, const State& s, const double eps = 1.0e-9)
{
    INFO("state at " << s.T << " K, " << s.rho << " kg/m^3, " << s.P
        << " Pa, from " << mix.T() << " K, " << mix.P() << " Pa");

    REQUIRE_NOTHROW(mix.setState(&s.rho, &s.rhoe, 0));

    CHECK(mix.T() == Approx(s.T).epsilon(eps));
    // A vapour pressure changes many times faster than the temperature
    CHECK(mix.P() == Approx(s.P).epsilon(100.0*eps));
    CHECK(mix.Tr() == mix.T());
    CHECK(mix.Tv() == mix.T());
    CHECK(mix.Tel() == mix.T());
    CHECK(mix.Te() == mix.T());
    for (int j = 0; j < mix.nSpecies(); ++j)
        CHECK(mix.X()[j] == Approx(s.X[j]).margin(100.0*eps));

    // What the library reports for this state: the density and the energy
    // of all species, as they were given
    CHECK(mix.density() == Approx(s.rho).epsilon(100.0*eps));
    CHECK(mix.density()*mix.mixtureEnergyMass() ==
        Approx(s.rhoe).epsilon(100.0*eps).margin(100.0*eps*s.scale));
    CHECK(s.rho*mix.mixtureEnergyMass() ==
        Approx(s.rhoe).epsilon(eps).margin(eps*s.scale));
}

// Sets a state by temperature and pressure.
void start(Mixture& mix, double T, double P)
{
    mix.setState(&P, &T, 1);
}

} // namespace

/*
 * Sodium alone in 1 kg/m^3.  At 1000 K it is 94.5% liquid by moles under a
 * vapour of Na and Na2 at 19,766 Pa; at that temperature and pressure the
 * routine at given pressure returns vapour only, with 0.059 kg/m^3.
 */
TEST_CASE("Equilibrium density and energy update finds a liquid next to its vapour",
          "[thermo][equilibrium]")
{
    Mixture mix(equilibrium(SODIUM));
    const std::vector<double> xe = setElements(mix, {{"Na", 1.0}});
    const int iNa = mix.speciesIndex("Na");
    const int iNa2 = mix.speciesIndex("Na2");
    const int solid = mix.speciesIndex("Na(cr)");
    const int liquid = mix.speciesIndex("Na(L)");
    REQUIRE(mix.nGas() == 2);

    const double rho = 1.0;
    const double starts[][2] = {{300.0, ONEATM}, {1600.0, ONEATM}, {3000.0, 100.0}};

    for (const double T : {300.0, 600.0, 1000.0, 1200.0, 1500.0}) {
        const State s = atDensity(mix, xe, T, rho);
        for (const auto& from : starts) {
            start(mix, from[0], from[1]);
            recover(mix, s);
        }

        // The state by hand
        std::vector<double> g(mix.nSpecies());
        mix.speciesGOverRT(T, ONEATM, g.data());
        if (T < 1400.0) {
            // Vapour pressure from the Gibbs energies of the species
            const int condensed = (T < 371.0 ? solid : liquid);
            const double pNa = ONEATM*std::exp(g[condensed] - g[iNa]);
            const double pNa2 = ONEATM*std::exp(2.0*g[condensed] - g[iNa2]);
            CHECK(mix.P() == Approx(pNa + pNa2).epsilon(1.0e-7));
            CHECK(mix.X()[condensed] > 0.6);
            CHECK(mix.X()[solid + liquid - condensed] == 0.0);
        } else {
            // No liquid is left: a gas of all its moles
            CHECK(mix.X()[solid] == 0.0);
            CHECK(mix.X()[liquid] == 0.0);
            CHECK(mix.P() == Approx(rho*RU*T/mix.mixtureMw()).epsilon(1.0e-9));
            CHECK(mix.density() == Approx(rho).epsilon(1.0e-9));
        }
    }

    // Values at 1000 K: 19,766.48 Pa and 0.94511 of the moles liquid, which
    // is 0.941059 of the mass and leaves 0.0589 kg/m^3 of vapour
    const State s = atDensity(mix, xe, 1000.0, rho);
    start(mix, 300.0, ONEATM);
    recover(mix, s);
    CHECK(mix.P() == Approx(19766.48).epsilon(1.0e-6));
    CHECK(mix.X()[liquid] == Approx(0.94511).epsilon(1.0e-5));
    CHECK(mix.density() == Approx(1.0).epsilon(1.0e-9));
    CHECK(mix.gasDensity() == Approx(1.0 - 0.941059).epsilon(1.0e-4));
}

/*
 * States that temperature and pressure do give, with all species counted in
 * the density and the energy as a flow solver holds them.  Before, this input
 * took the liquid and solid moles for gas and returned another state.
 */
TEST_CASE("Equilibrium density and energy update returns a state with liquid or solid under another gas",
          "[thermo][equilibrium]")
{
    SECTION("liquid sodium under nitrogen") {
        Mixture mix(equilibrium("N2 Na Na2 Na(cr) Na(L)"));
        setElements(mix, {{"N", 0.5}, {"Na", 0.5}});
        const int liquid = mix.speciesIndex("Na(L)");

        start(mix, 1000.0, ONEATM);
        REQUIRE(mix.X()[liquid] > 0.5);
        const State s = stateOf(
            mix, std::vector<double>(mix.X(), mix.X() + mix.nSpecies()),
            1000.0, ONEATM);
        // All species in the volume of the gas, which alone is 0.3337 kg/m^3
        CHECK(s.rho == Approx(0.7258).epsilon(1.0e-4));
        CHECK(mix.density() == Approx(s.rho).epsilon(1.0e-12));
        CHECK(mix.gasDensity() == Approx(0.3337).epsilon(1.0e-4));
        CHECK(s.rhoe == Approx(s.rho*mix.mixtureEnergyMass()).epsilon(1.0e-12));

        // From a state without liquid, from a colder one and from itself
        for (const double T : {1400.0, 500.0, 1000.0}) {
            start(mix, T, ONEATM);
            recover(mix, s);
        }
    }

    SECTION("graphite in air") {
        Mixture mix(equilibrium(GRAPHITE_AIR_SMALL));
        setElements(mix, {{"C", 0.5}, {"N", 0.4}, {"O", 0.1}});
        const int solid = mix.speciesIndex("C(gr)");

        // 1900 K and one atmosphere: 0.3 moles of gas among 0.7, so that a
        // mole of all species weighs 18.87 g and the gas fills 0.3 R T/P
        start(mix, 1900.0, ONEATM);
        REQUIRE(mix.X()[solid] == Approx(0.4/0.7).epsilon(1.0e-3));
        const State s = stateOf(
            mix, std::vector<double>(mix.X(), mix.X() + mix.nSpecies()),
            1900.0, ONEATM);
        CHECK(s.rho ==
            Approx(ONEATM*18.87e-3*0.7/(0.3*8.314472*1900.0)).epsilon(1.0e-3));

        for (const double T : {3000.0, 600.0, 1900.0}) {
            start(mix, T, ONEATM);
            recover(mix, s);
        }

        // The two fits of graphite meet at 2000 K with a step down of
        // 7.6e-5 J/mol, so that two temperatures 2e-6 K apart have the energy
        // of this state.  Either is the answer.
        start(mix, 2000.0, ONEATM);
        const State junction = stateOf(
            mix, std::vector<double>(mix.X(), mix.X() + mix.nSpecies()),
            2000.0, ONEATM);
        for (const double T : {1000.0, 3000.0}) {
            start(mix, T, ONEATM);
            recover(mix, junction, 1.0e-8);
        }
    }
}

/*
 * Three small problems at 101,325 Pa whose density and energy were computed
 * outside the library from the NASA-9 fits: nitrogen that carries graphite at
 * 1,500 K, nitrogen over liquid sodium at 950 K, and nitrogen with CO, CO2
 * and graphite at 950 K.
 */
TEST_CASE("Equilibrium density and energy update returns three states computed outside the library",
          "[thermo][equilibrium]")
{
    struct Control {
        const char* species;
        Parts elements;
        double T;
        double rho;     // kg/m^3, all species
        double rhoe;    // J/m^3, all species
    };
    const Control controls[] = {
        {"N2 C(gr)", {{"N", 2.0}, {"C", 1.0}}, 1500.0,
         0.32517379249, 399589.91306},
        {"N2 Na Na(L)", {{"N", 2.0}, {"Na", 1.0}}, 950.0,
         0.59135210102, 505984.18083},
        {"N2 CO CO2 C(gr)", {{"N", 0.4}, {"C", 0.5}, {"O", 0.1}}, 950.0,
         0.60651650077, -299955.58726}
    };

    for (const Control& c : controls) {
        Mixture mix(equilibrium(c.species));
        setElements(mix, c.elements);
        for (const double T_start : {400.0, 2500.0}) {
            INFO(c.species << " from " << T_start << " K");
            start(mix, T_start, 5000.0);
            REQUIRE_NOTHROW(mix.setState(&c.rho, &c.rhoe, 0));
            CHECK(mix.T() == Approx(c.T).epsilon(1.0e-8));
            CHECK(mix.P() == Approx(ONEATM).epsilon(1.0e-7));
            CHECK(mix.density() == Approx(c.rho).epsilon(1.0e-9));
            CHECK(mix.density()*mix.mixtureEnergyMass() ==
                Approx(c.rhoe).epsilon(1.0e-9));
            CHECK(mix.X()[mix.nSpecies()-1] > 0.4);
        }
    }
}

/*
 * With little carbon no graphite forms.  The species list with graphite then
 * has the state of the list without it, which is found by the path for gases.
 */
TEST_CASE("Equilibrium density and energy update agrees with the gas path when no liquid or solid forms",
          "[thermo][equilibrium]")
{
    Mixture gas(equilibrium(GRAPHITE_AIR_GAS));
    Mixture mix(equilibrium(std::string(GRAPHITE_AIR_GAS) + " C(gr)"));
    const Parts lean = {{"C", 0.1}, {"N", 0.4}, {"O", 0.5}};
    setElements(gas, lean);
    setElements(mix, lean);
    REQUIRE(gas.nGas() == gas.nSpecies());
    REQUIRE(mix.nGas() == gas.nSpecies());

    const double targets[][2] = {
        {2500.0, 2.0e4}, {900.0, 3.0e5}, {4200.0, 800.0}, {350.0, ONEATM}};
    const double starts[][2] = {{600.0, ONEATM}, {3500.0, 1.0e4}};

    for (const auto& target : targets) {
        for (const auto& from : starts) {
            INFO("to " << target[0] << " K, " << target[1] << " Pa from "
                << from[0] << " K, " << from[1] << " Pa");
            start(gas, target[0], target[1]);
            const double rho  = gas.density();
            const double rhoe = rho*gas.mixtureEnergyMass();

            start(gas, from[0], from[1]);
            start(mix, from[0], from[1]);
            gas.setState(&rho, &rhoe, 0);
            REQUIRE_NOTHROW(mix.setState(&rho, &rhoe, 0));

            CHECK(gas.T() == Approx(target[0]).epsilon(1.0e-9));
            CHECK(mix.T() == Approx(gas.T()).epsilon(1.0e-9));
            CHECK(mix.P() == Approx(gas.P()).epsilon(1.0e-9));
            CHECK(mix.density() == Approx(rho).epsilon(1.0e-9));
            for (int j = 0; j < gas.nSpecies(); ++j)
                CHECK(mix.X()[j] == Approx(gas.X()[j]).margin(1.0e-9));
            CHECK(mix.X()[gas.nSpecies()] == 0.0);
        }
    }
}

/*
 * Solid sodium becomes liquid at 371.01 K, and the energy rises there by the
 * heat of fusion, 2,598 J/mol or 113 kJ/kg, without a change of temperature.
 * The model has one composition for each temperature, so that an energy
 * inside this step has no state.
 */
TEST_CASE("Equilibrium density and energy update refuses an energy inside the step at the melting point",
          "[thermo][equilibrium]")
{
    Mixture mix(equilibrium(SODIUM));
    const std::vector<double> xe = setElements(mix, {{"Na", 1.0}});

    const double rho = 1.0;
    const State solid = atDensity(mix, xe, 371.0, rho);
    const State liquid = atDensity(mix, xe, 371.02, rho);
    REQUIRE(solid.X[mix.speciesIndex("Na(cr)")] > 0.99);
    REQUIRE(liquid.X[mix.speciesIndex("Na(L)")] > 0.99);
    CHECK((liquid.rhoe - solid.rhoe)/rho ==
        Approx(2598.0/22.98977e-3).epsilon(2.0e-3));

    const double inside = 0.5*(solid.rhoe + liquid.rhoe);

    // The first state is one that only the density and energy input reaches,
    // the second has no gas at all
    for (const bool with_vapour : {true, false}) {
        INFO((with_vapour ? "from liquid next to its vapour" : "from the solid"));
        start(mix, 300.0, ONEATM);
        if (with_vapour)
            recover(mix, atDensity(mix, xe, 1000.0, rho));

        const std::vector<double> before = snapshot(mix);
        const std::vector<double> solver_before = solverSolution(mix);

        std::string message;
        try {
            mix.setState(&rho, &inside, 0);
        } catch (Error& e) {
            message = e.what();
        }
        CHECK(message.find("Equil energy recovery") != std::string::npos);
        CHECK(message.find("The state before the call is kept") !=
            std::string::npos);
        CHECK(message.find("change of phase") != std::string::npos);

        // Nothing has changed, the solution of the solver included
        CHECK(snapshot(mix) == before);
        const std::vector<double> solver_after = solverSolution(mix);
        REQUIRE(solver_after.size() == solver_before.size());
        for (std::size_t i = 0; i < solver_after.size(); ++i)
            CHECK(solver_after[i] ==
                Approx(solver_before[i]).epsilon(1.0e-9).margin(1.0e-12));

        // The energies at the two ends of the step have their states
        recover(mix, solid);
        recover(mix, liquid);
    }
}

/*
 * The data of one species are fits over ranges of temperature, which meet
 * with a small step.  The two fits of solid titanium meet at 900 K with a step
 * up of 1.6e-4 J/mol, 9.5e-9 of the enthalpy.  An energy inside it has no
 * temperature either, and is given the state at 900 K.
 */
TEST_CASE("Equilibrium density and energy update accepts an energy inside the step where two fits meet",
          "[thermo][equilibrium]")
{
    Mixture mix(equilibrium("N2 Ti Ti(a) Ti(b) Ti(L)"));
    const std::vector<double> xe = setElements(mix, {{"N", 0.5}, {"Ti", 0.5}});

    const double rho = 1.0;
    const double junction = 900.0;
    const State below =
        atDensity(mix, xe, std::nextafter(junction, 0.0), rho);
    const State at = atDensity(mix, xe, junction, rho);
    REQUIRE(at.X[mix.speciesIndex("Ti(a)")] > 0.6);

    // A step up, far above what one rounding error of the temperature moves
    // the energy by, and far below a change of phase
    const double step = at.rhoe - below.rhoe;
    CHECK(step > 1.0e-10*at.scale);
    CHECK(step < 1.0e-8*at.scale);

    for (const double share : {0.25, 0.5, 0.75}) {
        INFO("share " << share << " of the step");
        State inside = at;
        inside.rhoe = below.rhoe + share*step;
        start(mix, 700.0, 1000.0);
        REQUIRE_NOTHROW(mix.setState(&inside.rho, &inside.rhoe, 0));
        CHECK(std::abs(mix.T() - junction) < 1.0e-9);
        CHECK(mix.P() == Approx(at.P).epsilon(1.0e-9));
        CHECK(std::abs(rho*mix.mixtureEnergyMass() - inside.rhoe) <
            1.0e-8*at.scale);
    }
}

/*
 * The data of graphite end at 6000 K, and without it this species list has no
 * place for the carbon that the oxygen cannot take: there is no equilibrium
 * above 6000 K.  The search must not give up when a step leads there.
 */
TEST_CASE("Equilibrium density and energy update stays inside the range of the data",
          "[thermo][equilibrium]")
{
    Mixture mix(equilibrium(GRAPHITE_AIR_SMALL));
    const std::vector<double> xe =
        setElements(mix, {{"C", 0.5}, {"N", 0.4}, {"O", 0.1}});

    const double rho = 0.1;
    std::vector<double> X(mix.nSpecies());
    double P;
    REQUIRE(mix.equilibriumCompositionAtDensity(
        6500.0, rho, xe.data(), X.data(), P).first < 0);

    // From 4500 K the first step of the search leads to 6750 K
    const State hot = atDensity(mix, xe, 5800.0, rho);
    for (const double T : {4500.0, 5900.0, 1000.0}) {
        start(mix, T, ONEATM);
        recover(mix, hot);
    }

    // An energy above that of 6000 K has no state
    const double beyond = atDensity(mix, xe, 5990.0, rho).rhoe + 0.1*hot.scale;
    start(mix, 4500.0, ONEATM);
    const std::vector<double> before = snapshot(mix);
    CHECK_THROWS_AS(mix.setState(&rho, &beyond, 0), Error);
    CHECK(snapshot(mix) == before);
    recover(mix, hot);
}

/*
 * With many liquid and solid species the routine at given temperature and
 * density has temperatures at which it finds no equilibrium, next to ones at
 * which it does.  In each of these four cases one lies on the way: at the
 * temperature of the first state in the first of each list, and inside the
 * interval that the search narrows in the second.
 */
TEST_CASE("Equilibrium density and energy update passes temperatures without an equilibrium",
          "[thermo][equilibrium]")
{
    struct Request { double T, rho, T_start, P_start; };

    SECTION("silicon carbide in air") {
        Mixture mix(equilibrium(SIC_AIR));
        const std::vector<double> xe = setElements(
            mix, {{"Si", 0.25}, {"C", 0.25}, {"N", 0.4}, {"O", 0.1}});
        const Request requests[] = {
            {2456.4744776390867, 1.6860841221722646e-05,
             2133.0302073778707, 1311.9521369629463},
            {2393.0765576619856, 25.964714758866464,
             2234.2992954122765, 12537.513740913037}};
        for (const Request& r : requests) {
            const State s = atDensity(mix, xe, r.T, r.rho);
            start(mix, r.T_start, r.P_start);
            recover(mix, s);
        }
    }

    SECTION("titanium in air") {
        Mixture mix(equilibrium(TITANIUM_AIR));
        const std::vector<double> xe = setElements(
            mix, {{"Ti", 0.2}, {"N", 0.6}, {"O", 0.2}});
        const Request requests[] = {
            {2000.9491824829056, 0.88018280823498551,
             2612.2648118261513, 6317.5945881778534},
            {2939.0243496301973, 18.491852457807546,
             4072.1443020362667, 33826.603232740323}};
        for (const Request& r : requests) {
            const State s = atDensity(mix, xe, r.T, r.rho);
            start(mix, r.T_start, r.P_start);
            recover(mix, s);
        }
    }
}

TEST_CASE("Equilibrium density and energy update refuses input that is not a number with liquid or solid species",
          "[thermo][equilibrium]")
{
    Mixture mix(equilibrium(SODIUM));
    const std::vector<double> xe = setElements(mix, {{"Na", 1.0}});
    const State s = atDensity(mix, xe, 1000.0, 1.0);
    start(mix, 300.0, ONEATM);
    recover(mix, s);

    const std::vector<double> before = snapshot(mix);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();

    const double refused[][2] = {
        {nan, s.rhoe}, {inf, s.rhoe}, {-inf, s.rhoe}, {0.0, s.rhoe},
        {-s.rho, s.rhoe}, {s.rho, nan}, {s.rho, inf}, {s.rho, -inf}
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

    // The mixture still answers
    recover(mix, s);
}
