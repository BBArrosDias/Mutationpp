/*
 * Copyright 2017-2020 von Karman Institute for Fluid Dynamics (VKI)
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
#include "Configuration.h"
#include "Nasa7Polynomial.h"
#include "TestMacros.h"
#include <catch.hpp>
#include <Eigen/Dense>

#include <set>
#include <sstream>

using namespace Mutation;
using namespace Mutation::Thermodynamics;
using namespace Catch;
using namespace Eigen;

/**
 * Checks that species list descriptors are correctly parsed.
 */
TEST_CASE("SpeciesListDescriptor tests", "[thermodynamics][loading]")
{
    // Hard coded list of available species
    std::vector<Species> available;
    available.push_back(Species("N"));             // 0: N
    available.push_back(Species(available[0], 0)); // 1: N(0)
    available.push_back(Species(available[0], 1)); // 2: N(1)
    available.push_back(Species(available[0], 2)); // 3: N(2)
    available.push_back(Species("O"));             // 4: O
    available.push_back(Species("O2"));            // 5: O2
    available.push_back(Species("NO"));            // 6: NO
    available.push_back(Species("N2"));            // 7: N2
    available.push_back(Species("Ar"));            // 8: Ar
    available.push_back(                           // 9: C(gr)
        Species("C(gr)", SOLID, Species::StoichList()("C", 1)));
    available.push_back(Species("e-"));            // 10: e-

    SECTION("Check matches and ordering without implicit rules") {
        SpeciesListDescriptor ld("C(gr) N O e- \"N2\" NO O2");
        CHECK(ld.matches(available[0])); // N
        CHECK_FALSE(ld.matches(available[1])); // N(0)
        CHECK_FALSE(ld.matches(available[2])); // N(1)
        CHECK_FALSE(ld.matches(available[3])); // N(2)
        CHECK(ld.matches(available[4])); // O
        CHECK(ld.matches(available[5])); // O2
        CHECK(ld.matches(available[6])); // NO
        CHECK(ld.matches(available[7])); // N2
        CHECK_FALSE(ld.matches(available[8])); // Ar
        CHECK(ld.matches(available[9])); // C(gr)
        CHECK(ld.matches(available[10])); // e-

        std::list<Species> input;
        std::vector<Species>::const_iterator it;
        for (it = available.begin(); it != available.end(); ++it)
            if (ld.matches(*it)) input.push_back(*it);

        std::vector<Species> output;
        std::vector<std::string> missing;
        ld.order(input, output, missing);

        // Correct ordering: e- N O N2 NO O2 C(gr)
        CHECK(output.size() == 7);
        CHECK(output[0].name() == "e-");
        CHECK(output[1].name() == "N");
        CHECK(output[2].name() == "O");
        CHECK(output[3].name() == "N2");
        CHECK(output[4].name() == "NO");
        CHECK(output[5].name() == "O2");
        CHECK(output[6].name() == "C(gr)");
        CHECK(missing.size() == 0);
    }

    SECTION("Check implicit rules") {
        SpeciesListDescriptor ld("N(*) {solids with C} \"O\"");
        CHECK_FALSE(ld.matches(available[0])); // N
        CHECK(ld.matches(available[1])); // N(0)
        CHECK(ld.matches(available[2])); // N(1)
        CHECK(ld.matches(available[3])); // N(2)
        CHECK(ld.matches(available[4])); // O
        CHECK_FALSE(ld.matches(available[5])); // O2
        CHECK_FALSE(ld.matches(available[6])); // NO
        CHECK_FALSE(ld.matches(available[7])); // N2
        CHECK_FALSE(ld.matches(available[8])); // Ar
        CHECK(ld.matches(available[9])); // C(gr)
        CHECK_FALSE(ld.matches(available[10])); // e-

        std::list<Species> input;
        std::vector<Species>::const_iterator it;
        for (it = available.begin(); it != available.end(); ++it)
            if (ld.matches(*it)) input.push_back(*it);

        std::vector<Species> output;
        std::vector<std::string> missing;
        ld.order(input, output, missing);

        // Correct ordering: N(0) N(1) N(2) O C(gr)
        CHECK(output.size() == 5);
        CHECK(output[0].name() == "N(0)");
        CHECK(output[1].name() == "N(1)");
        CHECK(output[2].name() == "N(2)");
        CHECK(output[3].name() == "O");
        CHECK(output[4].name() == "C(gr)");
        CHECK(missing.size() == 0);
    }

    SECTION("A rule selects whole species and not their levels") {
        SpeciesListDescriptor rule("{gases with N, O}");
        for (int i : {0, 4, 5, 6, 7}) // N O O2 NO N2
            CHECK(rule.matches(available[i]));
        for (int i : {1, 2, 3, 8, 9, 10}) // N(0) N(1) N(2) Ar C(gr) e-
            CHECK_FALSE(rule.matches(available[i]));

        // Levels asked for by name stay, and their species does not come back
        SpeciesListDescriptor expanded("N(*) {gases with N, O}");
        CHECK_FALSE(expanded.matches(available[0]));
        for (int i : {1, 2, 3, 4, 5, 6, 7})
            CHECK(expanded.matches(available[i]));

        SpeciesListDescriptor single("N(1) {gases with O}");
        for (int i : {2, 4, 5}) // N(1) O O2
            CHECK(single.matches(available[i]));
        for (int i : {0, 1, 3, 6, 7}) // N N(0) N(2) NO N2
            CHECK_FALSE(single.matches(available[i]));
    }

    SECTION("A malformed rule is refused with its text") {
        struct { const char *list, *rule; } const cases[] = {
            {"{}", "{}"}, {"{gases}", "{gases}"}, {"{with N}", "{with N}"},
            {"{gases with}", "{gases with}"}, {"{gases N, O}", "{gases N, O}"},
            {"{gases with N with O}", "{gases with N with O}"},
            {"N2 {solids} O2", "{solids}"}};
        for (const auto& c : cases) {
            INFO(c.list);
            try {
                SpeciesListDescriptor descriptor((std::string(c.list)));
                FAIL("the rule was accepted");
            } catch (const InvalidInputError& e) {
                const std::string text = e.what();
                CHECK(text.find(c.rule) != std::string::npos);
                CHECK(text.find("{gases with N, O}") != std::string::npos);
            }
        }
    }
}

// Flags for checkThermoDBLoad()
int DEFAULTS   = 1;
int AIR5       = 2;
int MULTIPHASE = 4;

/**
 * Performs generic tests on a ThermoDB* type to see if it can properly load
 * species thermodynamic data.  It is assumed that the species N O NO N2 O2 are
 * present in the database.  For multiphase checks, C(gr) C CO CO2 should also
 * be present.
 *
 * @param db The ThermoDB* object
 * @param check_multiphase true if multiphase should be checked
 */
void checkThermoDBLoad(ThermoDB* db, int flags)
{
    const double mw_N = 0.0140067;
    const double mw_O = 0.0159994;
    const double mw_C = 0.012011;

    if (flags & DEFAULTS) {
        SECTION("defaults") {
            CHECK(db->standardPressure() == ONEATM);
            CHECK(db->standardTemperature() == 298.15);
            CHECK(db->elements().size() == 0);
            CHECK(db->species().size() == 0);
        }
    }

    if (flags & AIR5) {
        SECTION("5-species air") {
            db->load(std::string("N O N2 NO O2"));
            CHECK(db->standardPressure() == ONEATM);
            CHECK(db->standardTemperature() == 298.15);

            CHECK(db->elements().size() == 2);
            CHECK(db->elements()[0].name() == "N");
            CHECK(db->elements()[1].name() == "O");

            CHECK(db->species().size() == 5);
            CHECK(db->species()[0].name() == "N");
            CHECK(db->species()[1].name() == "O");
            CHECK(db->species()[2].name() == "N2");
            CHECK(db->species()[3].name() == "NO");
            CHECK(db->species()[4].name() == "O2");

            CHECK(db->species()[0].charge() == 0);
            CHECK(db->species()[0].molecularWeight() == Approx(mw_N));
            CHECK(db->species()[0].nAtoms() == 1);
            CHECK(db->species()[0].phase() == GAS);

            CHECK(db->species()[3].charge() == 0);
            CHECK(db->species()[3].molecularWeight() == Approx(mw_N + mw_O));
            CHECK(db->species()[3].nAtoms() == 2);
            CHECK(db->species()[3].phase() == GAS);
        }
    }

    if (flags & MULTIPHASE) {
        SECTION("Multiphase CO2") {
            db->load(std::string("C(gr) C O CO CO2"));
            CHECK(db->standardPressure() == ONEATM);
            CHECK(db->standardTemperature() == 298.15);

            CHECK(db->elements().size() == 2);
            CHECK(db->elements()[0].name() == "C");
            CHECK(db->elements()[1].name() == "O");

            CHECK(db->species().size() == 5);
            CHECK(db->species()[0].name() == "C");
            CHECK(db->species()[1].name() == "O");
            CHECK(db->species()[2].name() == "CO");
            CHECK(db->species()[3].name() == "CO2");
            CHECK(db->species()[4].name() == "C(gr)"); // solid phase last

            CHECK(db->species()[0].charge() == 0);
            CHECK(db->species()[0].molecularWeight() == Approx(mw_C));
            CHECK(db->species()[0].nAtoms() == 1);
            CHECK(db->species()[0].phase() == GAS);

            CHECK(db->species()[4].charge() == 0);
            CHECK(db->species()[4].molecularWeight() == Approx(mw_C));
            CHECK(db->species()[4].nAtoms() == 1);
            CHECK(db->species()[4].phase() == SOLID);
        }
    }
}

/**
 * Checks that data is loaded correctly from the NASA-7 thermodynamic database.
 */
TEST_CASE("Loading NASA-7 thermodynamic database", "[thermodynamics][loading]")
{
    ThermoDB* db = Utilities::Config::Factory<ThermoDB>::create("NASA-7", 0);
    checkThermoDBLoad(db, DEFAULTS | AIR5 | MULTIPHASE);
}

/**
 * Checks that data is loaded correctly from the NASA-9 thermodynamic database.
 */
TEST_CASE("Loading NASA-9 thermodynamic database", "[thermodynamics][loading]")
{
    ThermoDB* db = Utilities::Config::Factory<ThermoDB>::create("NASA-9", 0);
    checkThermoDBLoad(db, DEFAULTS | AIR5 | MULTIPHASE);
}

/**
 * Checks that data is loaded correctly from the new NASA-9 thermodynamic
 * database.
 */
TEST_CASE("Loading NASA-9-New thermodynamic database",
        "[thermodynamics][loading]"
)
{
    ThermoDB* db = Utilities::Config::Factory<ThermoDB>::create("NASA-9-New", 0);
    checkThermoDBLoad(db, DEFAULTS | AIR5);
}

/**
 * Checks that data is loaded correctly from the RRHO thermodynamic database.
 */
TEST_CASE("Loading RRHO thermodynamic database", "[thermodynamics][loading]")
{
    ThermoDB* db = Utilities::Config::Factory<ThermoDB>::create("RRHO", 0);
    checkThermoDBLoad(db, DEFAULTS | AIR5);
}

/**
 * Checks that a species without RRHO data is reported as missing, as a species
 * that is not in the database at all, and that the database can be destroyed.
 */
TEST_CASE("RRHO databases report species without data as missing",
        "[thermodynamics][loading]"
)
{
    for (const char* name : {"RRHO", "RRHO-Direct", "RRHO-Hermite"}) {
        INFO("Database: " << name);
        // species.xml lists H2O2 and C2H6O without RRHO data and XY9 not at all
        for (const char* list : {"N2 H2O2", "N2 C2H6O", "N2 XY9"}) {
            std::unique_ptr<ThermoDB> db(
                Utilities::Config::Factory<ThermoDB>::create(name, 0));
            CHECK_FALSE(db->load(std::string(list)));
        }

        MixtureOptions options;
        options.setSpeciesDescriptor("N2 H2O2");
        options.setThermodynamicDatabase(name);
        options.setStateModel("ChemNonEq1T");
        CHECK_THROWS_AS(Mixture(options), InvalidInputError);

        // A rule selects the species that have data
        std::unique_ptr<ThermoDB> db(
            Utilities::Config::Factory<ThermoDB>::create(name, 0));
        REQUIRE(db->load(std::string("{gases with H, O}")));
        const size_t n = db->species().size();
        CHECK(n >= 5);
        std::vector<double> cp(n);
        db->cp(1000.0, 1000.0, 1000.0, 1000.0, 1000.0, cp.data(), NULL, NULL, NULL, NULL);
        for (size_t i = 0; i < n; ++i) {
            CHECK(db->species()[i].name() != "H2O2");
            CHECK(cp[i] >= 2.5);
            CHECK(cp[i] < 20.0);
        }
    }
}

/**
 * Checks that a rule gives the mixture of the species it selects. The RRHO
 * databases offer each species and also each of its electronic levels. A rule
 * took both, so that every atom and molecule was in the mixture twice.
 */
TEST_CASE("A rule does not add the electronic levels of its species",
        "[thermodynamics][loading]"
)
{
    for (const char* name : {"RRHO", "RRHO-Direct", "RRHO-Hermite"}) {
        INFO("Database: " << name);
        std::unique_ptr<ThermoDB> db(
            Utilities::Config::Factory<ThermoDB>::create(name, 0));
        REQUIRE(db->load(std::string("{gases with C, H, N, O, Ar, e-}")));
        CHECK(db->species().size() > 20);
        std::set<std::string> names;
        for (const Species& species : db->species()) {
            INFO(species.name());
            CHECK(species.name() == species.groundStateName());
            CHECK(names.insert(species.name()).second);
        }
        for (const char* species : {"e-", "N", "N+", "N2", "NO", "O2", "CO2", "Ar"})
            CHECK(names.count(species) == 1);

        // Nitrogen at 6000 K, where part of it is dissociated
        double value[3][4];
        const char* const lists[] = {"N N2", "{gases with N}", "N(*) N2(*)"};
        for (int i = 0; i < 3; ++i) {
            MixtureOptions options;
            options.setSpeciesDescriptor(lists[i]);
            options.setThermodynamicDatabase(name);
            options.setStateModel("Equil");
            Mixture mix(options);
            mix.equilibrate(6000.0, ONEATM);
            if (i < 2) {
                REQUIRE(mix.nSpecies() == 2);
                REQUIRE(mix.speciesIndex("N") >= 0);
                REQUIRE(mix.speciesIndex("N2") >= 0);
            }
            // Mole fraction of N, together with its levels if they are there
            value[i][0] = 0.0;
            for (int k = 0; k < mix.nSpecies(); ++k)
                if (mix.species(k).nAtoms() == 1) value[i][0] += mix.X()[k];
            value[i][1] = mix.density();
            value[i][2] = mix.mixtureHMass();
            value[i][3] = mix.mixtureEquilibriumCpMass();
        }
        for (int k = 0; k < 4; ++k) {
            INFO("value " << k);
            CHECK(value[1][k] == Approx(value[0][k]).epsilon(1.0e-12));
            // The levels alone are the same gas, up to the interpolation of
            // the table of the electronic energies
            CHECK(value[2][k] == Approx(value[0][k]).epsilon(1.0e-4));
        }
        CHECK(value[0][0] == Approx(0.2161).epsilon(1.0e-3));
    }
}

/**
 * Checks that the whole upper temperature of a NASA-9 range is read. It has
 * three decimals. With two, liquid bromine could not be loaded, and four solids
 * ended below the temperature at which the data of their liquids start.
 */
TEST_CASE("NASA-9 ranges end at the temperature given in the database",
        "[thermodynamics][loading]"
)
{
    std::unique_ptr<ThermoDB> db(
        Utilities::Config::Factory<ThermoDB>::create("NASA-9", 0));
    REQUIRE(db->load(std::string(
        "Br2 Br2(cr) Br2(L) Cd(cr) Cd(L) In(cr) In(L) Sn(cr) Sn(L) CuS(cr)")));
    const size_t n = db->species().size();
    REQUIRE(n == 10);
    auto index = [&](const std::string& name) {
        size_t i = 0;
        while (i < n && db->species()[i].name() != name) ++i;
        REQUIRE(i < n);
        return i;
    };
    auto valid = [&](const std::string& name, double t) {
        return db->speciesThermoValidAtT(index(name), t);
    };

    // Liquid bromine has a fit from 265.9 to 332.503 K and a constant heat
    // capacity from there to 6000 K. Independent evaluation of the fit at
    // 300 K from data/thermo/nasa9.dat (40267651) with 50 digits.
    std::vector<double> cp(n), h(n), s(n);
    db->cp(300.0, 300.0, 300.0, 300.0, 300.0, cp.data(), NULL, NULL, NULL, NULL);
    db->enthalpy(300.0, 300.0, 300.0, 300.0, 300.0, h.data(), NULL, NULL, NULL, NULL, NULL);
    db->entropy(300.0, 300.0, 300.0, 300.0, 300.0, ONEATM, s.data(), NULL, NULL, NULL, NULL);
    const size_t br = index("Br2(L)");
    CHECK(std::abs(cp[br]-9.095357630444) < 2.0e-11);
    CHECK(std::abs(h[br]-0.0561095832579) < 2.0e-11);
    CHECK(std::abs(s[br]-18.36283342008) < 2.0e-11);
    db->cp(1000.0, 1000.0, 1000.0, 1000.0, 1000.0, cp.data(), NULL, NULL, NULL, NULL);
    CHECK(cp[br] == 9.056697268);
    CHECK(valid("Br2(cr)", 265.9));
    CHECK_FALSE(valid("Br2(L)", 265.9));
    CHECK(valid("Br2(L)", 265.901));
    CHECK(valid("Br2(L)", 332.503));
    CHECK(valid("Br2(L)", 6000.0));

    // At the melting point the data of the solid end and those of the liquid
    // start. Either the one or the other is valid at any temperature near it.
    struct Metal { const char* solid; const char* liquid; double melting; };
    for (const Metal& metal : {Metal {"Cd(cr)", "Cd(L)", 594.258},
            Metal {"In(cr)", "In(L)", 429.784}, Metal {"Sn(cr)", "Sn(L)", 505.118}}) {
        for (double dt : {-0.009, -0.005, -0.001, 0.0}) {
            INFO(metal.solid << " at " << metal.melting + dt << " K");
            CHECK(valid(metal.solid, metal.melting + dt));
            CHECK_FALSE(valid(metal.liquid, metal.melting + dt));
        }
        for (double dt : {0.001, 0.01, 1.0}) {
            INFO(metal.liquid << " at " << metal.melting + dt << " K");
            CHECK_FALSE(valid(metal.solid, metal.melting + dt));
            CHECK(valid(metal.liquid, metal.melting + dt));
        }
    }
    CHECK(valid("CuS(cr)", 717.824));
    CHECK_FALSE(valid("CuS(cr)", 717.825));
}

namespace {

/**
 * A NASA-7 entry made of its first line and the 14 coefficient fields of 15
 * columns each, seven of the upper range and then seven of the lower range.
 */
Nasa7Polynomial readNasa7Entry(
    const std::string& first, const std::vector<std::string>& fields)
{
    REQUIRE(fields.size() == 14);
    std::string entry = first + "\n";
    const char* const zero = " 0.00000000E+00";
    for (int line = 0; line < 3; ++line) {
        for (int i = 5*line; i < 5*line + 5; ++i) {
            const std::string field = (i < 14 ? fields[i] : zero);
            REQUIRE(field.size() == 15);
            entry += field;
        }
        entry += "    " + std::to_string(line+2) + "\n";
    }
    std::istringstream stream(entry);
    Nasa7Polynomial polynomial;
    stream >> polynomial;
    return polynomial;
}

/// The first line of an entry with the three temperatures in their columns.
std::string nasa7FirstLine(
    const std::string& low, const std::string& high, const std::string& common)
{
    REQUIRE(low.size() == 10);
    REQUIRE(high.size() == 10);
    REQUIRE(common.size() == 8);
    return "TEST              t 1/00X   1    0    0    0G" + low + high +
        common + "      1";
}

/// Fields with one value in the first place of the upper and lower range.
std::vector<std::string> nasa7Fields(
    const std::string& upper, const std::string& lower)
{
    std::vector<std::string> fields(14, " 0.00000000E+00");
    fields[0] = upper;
    fields[7] = lower;
    return fields;
}

double nasa7Cp(const Nasa7Polynomial& polynomial, const double T)
{
    double params[8], cp;
    Nasa7Polynomial::computeParams(T, params, Nasa7Polynomial::CP);
    polynomial.cp(params, cp);
    return cp;
}

} // anonymous namespace

TEST_CASE("NASA-7 coefficients are read as Fortran writes them",
        "[thermodynamics][loading][nasa7]"
)
{
    // The same number in the forms that a Fortran formatted read accepts
    const char* const forms[] = {
        " 2.50000000E+00", " 0.25000000E+01", " 0.25000000D+01",
        " 0.25000000d+01", " 0.25000000E 01", " 0.250000000+01",
        " 25.0000000E-01", " 25.0000000D-01", " 25.00000000-01",
        "            2.5", " 2.5           "
    };
    const std::string first =
        nasa7FirstLine("   200.000", "  6000.000", " 1000.  ");
    for (const char* const form : forms) {
        INFO("field \"" << form << "\"");
        const Nasa7Polynomial upper =
            readNasa7Entry(first, nasa7Fields(form, " 3.50000000E+00"));
        CHECK(nasa7Cp(upper, 2000.0) == 2.5);
        CHECK(nasa7Cp(upper, 500.0) == 3.5);
        const Nasa7Polynomial lower =
            readNasa7Entry(first, nasa7Fields(" 3.50000000E+00", form));
        CHECK(nasa7Cp(lower, 2000.0) == 3.5);
        CHECK(nasa7Cp(lower, 500.0) == 2.5);
    }
    const Nasa7Polynomial negative = readNasa7Entry(
        first, nasa7Fields("-0.25000000D-01", "-0.25000000E 01"));
    CHECK(nasa7Cp(negative, 2000.0) == -0.025);
    CHECK(nasa7Cp(negative, 500.0) == -2.5);

    // Three entries of data/thermo/nasa7.dat (40267651) that use these forms:
    // D, a blank after E, and no letter. Independent evaluation of their
    // coefficients with 50 digits.
    std::unique_ptr<ThermoDB> db(
        Utilities::Config::Factory<ThermoDB>::create("NASA-7", 0));
    REQUIRE(db->load(SpeciesListDescriptor(
        "\"C3H5 SYMMETRIC\" CHCLF \"SB(l) REF ELEMENT\"")));
    const size_t n = db->species().size();
    REQUIRE(n == 3);
    struct Value { const char* name; double T, cp, h, s; };
    const Value values[] = {
        {"C3H5 SYMMETRIC", 600.0, 12.5996749504, 37.97701419515, 38.13907883778},
        {"C3H5 SYMMETRIC", 2000.0, 19.860883024, 23.46644766347, 58.04830144051},
        {"CHCLF", 500.0, 7.29714745625, -17.41140349521, 37.23222642639},
        {"CHCLF", 2000.0, 9.5351225856, 2.26159881712, 49.12270219907},
        {"SB(l) REF ELEMENT", 1500.0, 3.774153183176, 4.429640856488, 13.63930232551}
    };
    std::vector<double> cp(n), h(n), s(n);
    for (const Value& value : values) {
        size_t i = 0;
        while (i < n && db->species()[i].name() != value.name) ++i;
        REQUIRE(i < n);
        const double T = value.T;
        INFO(value.name << " at " << T << " K");
        db->cp(T, T, T, T, T, cp.data(), NULL, NULL, NULL, NULL);
        db->enthalpy(T, T, T, T, T, h.data(), NULL, NULL, NULL, NULL, NULL);
        db->entropy(T, T, T, T, T, ONEATM, s.data(), NULL, NULL, NULL, NULL);
        CHECK(std::abs(cp[i]-value.cp) < 2.0e-11);
        CHECK(std::abs(h[i]-value.h) < 2.0e-11);
        CHECK(std::abs(s[i]-value.s) < 2.0e-11);
    }

    // The two polynomials of a gas meet at its common temperature
    for (size_t i = 0; i < n; ++i) {
        if (db->species()[i].phase() != GAS) continue;
        INFO(db->species()[i].name());
        db->cp(999.999, 999.999, 999.999, 999.999, 999.999, cp.data(), NULL, NULL, NULL, NULL);
        const double below = cp[i];
        db->cp(1000.0, 1000.0, 1000.0, 1000.0, 1000.0, cp.data(), NULL, NULL, NULL, NULL);
        CHECK(std::abs(below - cp[i]) < 1.0e-4*cp[i]);
    }
}

TEST_CASE("NASA-7 temperature limits are read from their columns",
        "[thermodynamics][loading][nasa7]"
)
{
    // Low, high and common temperature in columns 46-55, 56-65 and 66-75
    const std::vector<std::string> fields =
        nasa7Fields(" 2.50000000E+00", " 3.50000000E+00");
    const Nasa7Polynomial gas = readNasa7Entry(
        nasa7FirstLine("   200.000", "  6000.000", " 1000.  "), fields);
    CHECK(gas.minT() == 200.0);
    CHECK(gas.maxT() == 6000.0);
    CHECK(gas.tRange(999.0) == 0);
    CHECK(gas.tRange(1000.0) == 1);

    // A low temperature from 1000 K on keeps its first digit
    const Nasa7Polynomial liquid = readNasa7Entry(
        nasa7FirstLine("  3680.000", "  6000.000", " 3680.  "), fields);
    CHECK(liquid.minT() == 3680.0);
    CHECK(liquid.maxT() == 6000.0);
    CHECK(liquid.tRange(3680.0) == 1);
    const Nasa7Polynomial wide = readNasa7Entry(
        nasa7FirstLine(" 12345.678", " 20000.000", "15000.00"), fields);
    CHECK(wide.minT() == 12345.678);
    CHECK(wide.maxT() == 20000.0);
    CHECK(wide.tRange(14999.0) == 0);
    CHECK(wide.tRange(15000.0) == 1);

    // The common temperature has columns 66-73. The two columns after it
    // are read as well, as before: some entries write it one place later.
    const Nasa7Polynomial late = readNasa7Entry(
        "TEST              t 1/00X   1    0    0    0G   265.900   332.503"
        "  300.503     1", fields);
    CHECK(late.tRange(300.502) == 0);
    CHECK(late.tRange(300.503) == 1);

    // Text after the common temperature does not belong to it
    const Nasa7Polynomial fifth = readNasa7Entry(
        "TEST              t 1/00X   1    0    0    0G   200.000  6000.000"
        " 1000.  CL  1 1", fields);
    CHECK(fifth.tRange(999.0) == 0);
    CHECK(fifth.tRange(1000.0) == 1);
    const Nasa7Polynomial digit = readNasa7Entry(
        "TEST              t 1/00X   1    0    0    0G   200.000  6000.000"
        " 1000.  3     1", fields);
    CHECK(digit.tRange(999.9) == 0);
    CHECK(digit.tRange(1000.0) == 1);

    // A tab stands for blanks up to the next multiple of eight columns, as
    // in the line of liquid sulfur
    const Nasa7Polynomial tabs = readNasa7Entry(
        "S(L) REF ELEMENT  J 9/77S  1.\t 00   00   0L\t388.360  5000.000"
        " 1000.        1", fields);
    CHECK(tabs.minT() == 388.36);
    CHECK(tabs.maxT() == 5000.0);
    CHECK(tabs.tRange(999.0) == 0);
    CHECK(tabs.tRange(1000.0) == 1);
    CHECK(Nasa7Polynomial::expandTabs("\tA") == "        A");
    CHECK(Nasa7Polynomial::expandTabs("1234567\tA") == "1234567 A");
    CHECK(Nasa7Polynomial::expandTabs("12345678\tA") == "12345678        A");
    CHECK(Nasa7Polynomial::expandTabs("no tabs") == "no tabs");

    // Entries of data/thermo/nasa7.dat whose data start at 1000 K or above
    std::unique_ptr<ThermoDB> db(
        Utilities::Config::Factory<ThermoDB>::create("NASA-7", 0));
    REQUIRE(db->load(SpeciesListDescriptor(
        "W(L) AL2O3(L) \"S(L) REF ELEMENT\"")));
    const size_t n = db->species().size();
    REQUIRE(n == 3);
    auto index = [&](const std::string& name) {
        size_t i = 0;
        while (i < n && db->species()[i].name() != name) ++i;
        REQUIRE(i < n);
        return i;
    };
    auto valid = [&](const std::string& name, double t) {
        return db->speciesThermoValidAtT(index(name), t);
    };
    for (double t : {681.0, 2000.0, 3679.0, 6001.0})
        CHECK_FALSE(valid("W(L)", t));
    for (double t : {3681.0, 5000.0, 6000.0})
        CHECK(valid("W(L)", t));
    for (double t : {328.0, 1500.0, 2326.0})
        CHECK_FALSE(valid("AL2O3(L)", t));
    CHECK(valid("AL2O3(L)", 2328.0));

    // Liquid sulfur, whose line has the tabs: 388.36 to 5000 K, with a
    // constant heat capacity above. Independent evaluation with 50 digits.
    const size_t sulfur = index("S(L) REF ELEMENT");
    CHECK(db->species()[sulfur].phase() == LIQUID);
    for (double t : {300.0, 388.3, 5001.0, 8000.0})
        CHECK_FALSE(valid("S(L) REF ELEMENT", t));
    for (double t : {388.4, 1000.0, 5000.0})
        CHECK(valid("S(L) REF ELEMENT", t));
    struct Value { double T, cp, h, s; };
    std::vector<double> cp(n), h(n), s(n);
    for (const Value& value : {
            Value {500.0, 4.5723975, 1.9917782125, 6.362089649765},
            Value {1000.0, 3.7920187579, 3.003112157047, 9.177042456497},
            Value {5000.0, 3.7965208875, 3.655689874167, 15.32774957555},
            Value {8000.0, 3.7965208875, 3.708501504167, 17.11212817119}}) {
        const double T = value.T;
        INFO("S(L) at " << T << " K");
        db->cp(T, T, T, T, T, cp.data(), NULL, NULL, NULL, NULL);
        db->enthalpy(T, T, T, T, T, h.data(), NULL, NULL, NULL, NULL, NULL);
        db->entropy(T, T, T, T, T, ONEATM, s.data(), NULL, NULL, NULL, NULL);
        CHECK(std::abs(cp[sulfur]-value.cp) < 2.0e-11);
        CHECK(std::abs(h[sulfur]-value.h) < 2.0e-11);
        CHECK(std::abs(s[sulfur]-value.s) < 2.0e-11);
    }
}

TEST_CASE("NASA-7 entries with one polynomial use it in their whole range",
        "[thermodynamics][loading][nasa7]"
)
{
    const char* const zero = " 0.00000000E+00";
    const char* const one = " 3.50000000E+00";
    // The common temperature of such an entry equals its low or its high
    // temperature or lies between them
    for (const char* const common : {"  200.  ", "  923.  ", "  922.  ", "  500.  ", " 1000.  "}) {
        INFO("common temperature \"" << common << "\"");
        const std::string first =
            nasa7FirstLine("   200.000", "   923.000", common);
        const Nasa7Polynomial lower =
            readNasa7Entry(first, nasa7Fields(zero, one));
        const Nasa7Polynomial upper =
            readNasa7Entry(first, nasa7Fields(one, zero));
        for (double T : {200.0, 300.0, 500.0, 922.5, 923.0}) {
            CHECK(lower.tRange(T) == 0);
            CHECK(nasa7Cp(lower, T) == 3.5);
            CHECK(upper.tRange(T) == 1);
            CHECK(nasa7Cp(upper, T) == 3.5);
        }
        // The heat capacity stays constant above the end of the data
        CHECK(lower.tRange(924.0) == 2);
        CHECK(nasa7Cp(lower, 2000.0) == 3.5);
        CHECK(nasa7Cp(upper, 2000.0) == 3.5);
    }

    // Two polynomials keep their common temperature
    const Nasa7Polynomial two = readNasa7Entry(
        nasa7FirstLine("   200.000", "   923.000", "  500.  "),
        nasa7Fields(" 2.50000000E+00", one));
    CHECK(nasa7Cp(two, 499.0) == 3.5);
    CHECK(nasa7Cp(two, 500.0) == 2.5);

    // Solids of data/thermo/nasa7.dat (40267651) with their polynomial in the
    // place of the lower one and a common temperature equal to the low one
    // (Mg, K) or just below the high one (Na: 371 and 371.01 K). Independent
    // evaluation with 50 digits.
    std::unique_ptr<ThermoDB> db(
        Utilities::Config::Factory<ThermoDB>::create("NASA-7", 0));
    REQUIRE(db->load(SpeciesListDescriptor("\"Mg(cr)REF ELEMENT\" "
        "\"K(cr) REF ELEMENT\" \"Na(cr) REF ELEME\"")));
    const size_t n = db->species().size();
    REQUIRE(n == 3);
    struct Value { const char* name; double T, cp, h, s; };
    const Value values[] = {
        {"Mg(cr)REF ELEMENT", 500.0, 3.277709448125, 1.269246832417, 5.531985683794},
        {"K(cr) REF ELEMENT", 300.0, 3.570130511, 0.02198451691667, 7.801224127729},
        {"Na(cr) REF ELEME", 371.005, 3.789280777619, 0.7003056218822, 6.948036052513}
    };
    std::vector<double> cp(n), h(n), s(n);
    for (const Value& value : values) {
        size_t i = 0;
        while (i < n && db->species()[i].name() != value.name) ++i;
        REQUIRE(i < n);
        const double T = value.T;
        INFO(value.name << " at " << T << " K");
        CHECK(db->speciesThermoValidAtT(i, T));
        db->cp(T, T, T, T, T, cp.data(), NULL, NULL, NULL, NULL);
        db->enthalpy(T, T, T, T, T, h.data(), NULL, NULL, NULL, NULL, NULL);
        db->entropy(T, T, T, T, T, ONEATM, s.data(), NULL, NULL, NULL, NULL);
        CHECK(std::abs(cp[i]-value.cp) < 2.0e-11);
        CHECK(std::abs(h[i]-value.h) < 2.0e-11);
        CHECK(std::abs(s[i]-value.s) < 2.0e-11);
    }
}

TEST_CASE("NASA-7 species have a heat capacity wherever they are valid",
        "[thermodynamics][loading][nasa7]"
)
{
    std::string elements;
    for (const Element& element : Element::database())
        elements += (elements.empty() ? "" : ", ") + element.name();
    std::unique_ptr<ThermoDB> db(
        Utilities::Config::Factory<ThermoDB>::create("NASA-7", 0));
    REQUIRE(db->load(SpeciesListDescriptor("{all with " + elements + "}")));
    const size_t n = db->species().size();
    REQUIRE(n == 2155);

    // A heat capacity of exactly zero is a polynomial that is not there
    std::vector<double> cp(n);
    std::vector<bool> valid(n, false), zero(n, false);
    for (double T = 100.0; T < 6001.0; T *= 1.01) {
        db->cp(T, T, T, T, T, cp.data(), NULL, NULL, NULL, NULL);
        for (size_t i = 0; i < n; ++i) {
            if (!db->speciesThermoValidAtT(i, T)) continue;
            valid[i] = true;
            if (cp[i] == 0.0) zero[i] = true;
        }
    }
    std::string never, empty;
    for (size_t i = 0; i < n; ++i) {
        if (!valid[i]) never += db->species()[i].name() + "; ";
        if (zero[i]) empty += db->species()[i].name() + "; ";
    }
    INFO("never valid: " << never);
    INFO("zero heat capacity: " << empty);
    CHECK(never.empty());
    CHECK(empty.empty());
}

