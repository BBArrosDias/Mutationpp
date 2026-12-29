/*
 * Copyright 2018-2020 von Karman Institute for Fluid Dynamics (VKI)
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

using namespace Mutation;
using namespace Mutation::Kinetics;
using namespace Mutation::Utilities::IO;
using namespace Catch;

/**
 * @brief Checks that the Arrhenius rate law works as expected.
 */
void checkArrheniusRate(
    double A, double n, double theta, int order, bool use_Ea = false)
{
    std::stringstream xml;
    xml <<  "<arrhenius A=\"" << A << "\" n = \"" << n << "\" ";
    if (use_Ea)
        xml << "Ea=\"" << theta * RU;
    else
        xml << "T=\"" << theta;
    xml << "\" />";

    Arrhenius rate(XmlElement(xml.str()), 1);

    CHECK(rate.A() == Approx(A));
    CHECK(rate.n() == Approx(n));
    CHECK(rate.T() == Approx(theta));

    for (int i = 0; i < 10; ++i) {
        double T = i * 1000.0 + 1000.0;
        double k = A * std::pow(T, n) * std::exp(-theta / T);

        CHECK( rate.getLnRate(std::log(T), 1.0/T) == Approx(std::log(k)) );

        CHECK(
            rate.derivative(k, std::log(T), 1.0/T) ==
            Approx(k * (n + theta / T) / T)
        );
    }
}

/**
 * Tests if the Arrhenius rate law works correctly.
 */
TEST_CASE("Arrhenius rate laws work correctly", "[kinetics]")
{
    // Check that the rate is calculated correctly
    for (int order = 1; order < 4; ++order) {
        checkArrheniusRate(5.0e15,  0.0, order, 75500.0);
        checkArrheniusRate(5.0e15,  0.0, order, 75500.0, true);
        checkArrheniusRate(5.0e15,  1.0, order, 75500.0);
        checkArrheniusRate(5.0e15,  1.0, order, 75500.0, true);
        checkArrheniusRate(5.0e15, -1.0, order, 75500.0);
        checkArrheniusRate(5.0e15, -1.0, order, 75500.0, true);
    }

    // Check that loading fails properly
    CHECK_THROWS( Arrhenius(XmlElement("<arrhenius />"), 1) );
    CHECK_THROWS( Arrhenius(XmlElement("<arrhenius A=\"1\"/>"), 1) );
    CHECK_THROWS( Arrhenius(XmlElement("<arrhenius A=\"1\" n=\"1\"/>"), 1) );
    CHECK_THROWS( Arrhenius(XmlElement("<arrhenius T=\"1\" n=\"1\"/>"), 1) );
    CHECK_THROWS( Arrhenius(XmlElement("<arrhenius Ea=\"1\" n=\"1\"/>"), 1) );
    CHECK_NOTHROW( Arrhenius(XmlElement("<arrhenius A=\"1\" T=\"1\"/>"), 1) );
    CHECK_NOTHROW( Arrhenius(XmlElement("<arrhenius A=\"1\" Ea=\"1\"/>"), 1) );
}

/**
 * Creates a mixture with a mechanism given as text.
 */
static std::unique_ptr<Mixture> createMixture(
    const std::string& mechanism, const std::string& state_model,
    const std::string& species)
{
    // The temporary file is written to the current folder
    struct Directory {
        std::string previous = GlobalOptions::workingDirectory();
        Directory() { GlobalOptions::workingDirectory(""); }
        ~Directory() { GlobalOptions::workingDirectory(previous); }
    } directory;
    TemporaryFile file(".xml");
    file << mechanism;
    file.close();

    MixtureOptions options;
    options.setStateModel(state_model);
    options.setThermodynamicDatabase("RRHO");
    options.setSpeciesDescriptor(species);
    options.setDefaultComposition("N2: 0.79, O2: 0.21");
    options.setMechanism(file.filename());
    return std::unique_ptr<Mixture>(new Mixture(options));
}

/**
 * Loads a mechanism given as text and returns its forward rate coefficients
 * at 6000 K.
 */
static std::vector<double> rateCoefficients(const std::string& mechanism)
{
    std::unique_ptr<Mixture> mix =
        createMixture(mechanism, "ChemNonEq1T", "N O NO N2 O2");
    mix->equilibrate(6000.0, ONEATM);
    std::vector<double> kf(mix->nReactions());
    mix->forwardRateCoefficients(kf.data());
    return kf;
}

/**
 * Tests that the units of a mechanism hold for its own reactions only. They
 * must reach neither the next mechanism nor a rate law created afterwards.
 */
TEST_CASE("Arrhenius units hold for their own mechanism only", "[kinetics]")
{
    // One rate, 5.7e3 T^0.42 exp(-357000/(Ru T)) m^3/(mol s), written in the
    // standard units and with A in cm^3/(mol s) and Ea in kcal/mol
    const std::string standard =
        "<arrhenius A=\"5.7e+3\" n=\"0.42\" Ea=\"357000.0\" />";
    const std::string other =
        "<arrhenius A=\"5.7e+9\" n=\"0.42\" Ea=\"85.32504780114723\" />";
    const std::string units =
        "<arrhenius_units A=\"mol,cm,s,K\" E=\"kcal,mol,K\" />";
    const std::string first = "<reaction formula=\"N2+O=NO+N\">";
    const std::string second = "<reaction formula=\"NO+O=O2+N\">";

    const std::string plain_file =
        "<mechanism>" + first + standard + "</reaction></mechanism>";
    const std::string units_file =
        "<mechanism>" + units + first + other + "</reaction></mechanism>";
    // A unit specifier holds for the reactions listed after it
    const std::string mixed_file =
        "<mechanism>" + first + standard + "</reaction>" + units +
        second + other + "</reaction></mechanism>";
    const std::string faulty_file =
        "<mechanism>" + units + first +
        "<arrhenius A=\"-1.0\" Ea=\"1.0\" /></reaction></mechanism>";

    const double expected =
        5.7e3 * std::pow(6000.0, 0.42) * std::exp(-357000.0/(RU*6000.0));
    // A rate law that is created without a mechanism uses the standard units
    auto checkStandardRateLaw = [] () {
        const Arrhenius rate(
            XmlElement("<arrhenius A=\"2.0\" n=\"1.0\" Ea=\"83144.6\" />"), 2);
        CHECK(rate.A() == Approx(2.0).epsilon(1.0e-12));
        CHECK(rate.T() == Approx(83144.6/RU).epsilon(1.0e-12));
    };

    const double alone = rateCoefficients(plain_file)[0];
    CHECK(alone == Approx(expected).epsilon(1.0e-12));
    checkStandardRateLaw();

    SECTION("after a mechanism with other units") {
        CHECK(rateCoefficients(units_file)[0] == Approx(expected).epsilon(1.0e-12));
        checkStandardRateLaw();
        CHECK(rateCoefficients(plain_file)[0] == alone);

        const std::vector<double> mixed = rateCoefficients(mixed_file);
        REQUIRE(mixed.size() == 2);
        CHECK(mixed[0] == alone);
        CHECK(mixed[1] == Approx(expected).epsilon(1.0e-12));
        checkStandardRateLaw();
        CHECK(rateCoefficients(plain_file)[0] == alone);
    }

    SECTION("after units that a program has set itself") {
        Arrhenius::setUnits(XmlElement(units));
        CHECK(rateCoefficients(plain_file)[0] == alone);
        checkStandardRateLaw();
    }

    SECTION("after a mechanism that cannot be read") {
        CHECK_THROWS(rateCoefficients(faulty_file));
        checkStandardRateLaw();
        CHECK(rateCoefficients(plain_file)[0] == alone);
    }
}

/**
 * Tests that a unit specifier with too few units is rejected with a message
 * and that the units stay as they were.
 */
TEST_CASE("Incomplete Arrhenius unit lists are rejected", "[kinetics]")
{
    // The units return to the standard ones when this test ends
    struct Reset {
        Reset() { Arrhenius::resetUnits(); }
        ~Reset() { Arrhenius::resetUnits(); }
    } reset;

    auto units = [] (const std::string& attributes) {
        return XmlElement("<arrhenius_units " + attributes + " />");
    };
    // 2e6 cm^3/(mol s) is 2 m^3/(mol s) and 23.9 kcal/mol is 100 kJ/mol
    auto checkRateLaw = [] (
        const std::string& a, const std::string& ea, const std::string& t)
    {
        const std::string head = "<arrhenius A=\"" + a + "\" ";
        const Arrhenius energy(XmlElement(head + "Ea=\"" + ea + "\" />"), 2);
        CHECK(energy.A() == Approx(2.0).epsilon(1.0e-12));
        CHECK(energy.T() == Approx(1.0e5/RU).epsilon(1.0e-12));
        const Arrhenius temperature(XmlElement(head + "T=\"" + t + "\" />"), 2);
        CHECK(temperature.T() == Approx(9000.0).epsilon(1.0e-12));
    };
    const std::string kcal = "23.900573613766728";

    SECTION("complete lists and lists that are not given are accepted") {
        CHECK_NOTHROW(Arrhenius::setUnits(
            units("A=\"mol,cm,s,K\" E=\"kcal,mol,K\"")));
        checkRateLaw("2.0e6", kcal, "9000.0");
        // Only one of the two lists: the other one keeps the standard units
        CHECK_NOTHROW(Arrhenius::setUnits(units("A=\"mol,cm,s,K\"")));
        checkRateLaw("2.0e6", "1.0e5", "9000.0");
        CHECK_NOTHROW(Arrhenius::setUnits(units("E=\"kcal,mol,K\"")));
        checkRateLaw("2.0", kcal, "9000.0");
        CHECK_NOTHROW(Arrhenius::setUnits(units("")));
        checkRateLaw("2.0", "1.0e5", "9000.0");
    }

    SECTION("lists with too few units are rejected") {
        const char* const short_lists[] = {
            "A=\"mol,cm,s\" E=\"kcal,mol,K\"", "A=\"mol,cm\"", "A=\"mol\"",
            "A=\"mol,cm,s,K\" E=\"kcal,mol\"", "E=\"kcal,mol\"", "E=\"kcal\""
        };
        for (const char* const list : short_lists) {
            INFO(list);
            // After a rejected list the standard units still hold
            Arrhenius::resetUnits();
            CHECK_THROWS(Arrhenius::setUnits(units(list)));
            checkRateLaw("2.0", "1.0e5", "9000.0");

            // and so do units which were set before it
            Arrhenius::resetUnits();
            Arrhenius::setUnits(units("A=\"mol,cm,s,K\" E=\"kcal,mol,K\""));
            CHECK_THROWS(Arrhenius::setUnits(units(list)));
            checkRateLaw("2.0e6", kcal, "9000.0");
        }
    }

    SECTION("the message names the list") {
        CHECK_THROWS_WITH(
            Arrhenius::setUnits(units("A=\"mol,cm,s\"")),
            Contains("Attribute A of arrhenius_units needs four units"));
        CHECK_THROWS_WITH(
            Arrhenius::setUnits(units("E=\"kcal,mol\"")),
            Contains("Attribute E of arrhenius_units needs three units"));
    }

    SECTION("a mechanism file with a short list is not loaded") {
        const std::string head = "<mechanism><arrhenius_units ";
        const std::string tail =
            " /><reaction formula=\"N2+O=NO+N\">"
            "<arrhenius A=\"5.7e+9\" n=\"0.42\" T=\"42938.0\" />"
            "</reaction></mechanism>";
        CHECK_THROWS(rateCoefficients(
            head + "A=\"mol,cm,s\" E=\"kcal,mol,K\"" + tail));
        CHECK_THROWS(rateCoefficients(
            head + "A=\"mol,cm,s,K\" E=\"kcal,mol\"" + tail));
        const std::vector<double> kf = rateCoefficients(
            head + "A=\"mol,cm,s,K\" E=\"kcal,mol,K\"" + tail);
        REQUIRE(kf.size() == 1);
        CHECK(kf[0] == Approx(5.7e3 * std::pow(6000.0, 0.42) *
            std::exp(-42938.0/6000.0)).epsilon(1.0e-12));
    }
}

/**
 * A reaction by electron impact has an electron on both sides.  The electrons
 * give its energy and take it back, so both of its directions follow the
 * electron temperature Te.  A gas whose composition is in equilibrium at Te
 * then has no net reaction of this kind, whatever the temperature T of the
 * heavy species is.
 */
TEST_CASE("Reactions by electron impact follow the electron temperature",
    "[kinetics]")
{
    // The same reactions written in both directions.  The last one has no
    // electron and follows T.
    const std::string species = "e- N+ O- N O NO N2";
    struct Case { std::string formula; ReactionType type; };
    const std::vector<std::vector<Case>> mechanisms = {
        {{"N+e-=N++e-+e-", IONIZATION_E}, {"N2+e-=N+N+e-", DISSOCIATION_E},
         {"O+e-+e-=O-+e-", ELECTRONIC_ATTACHMENT_E}, {"N2+O=NO+N", EXCHANGE}},
        {{"N++e-+e-=N+e-", ION_RECOMBINATION_E}, {"N+N+e-=N2+e-", RECOMBINATION_E},
         {"O-+e-=O+e-+e-", ELECTRONIC_DETACHMENT_E}, {"NO+N=N2+O", EXCHANGE}}
    };

    MixtureOptions options;
    options.setStateModel("Equil");
    options.setThermodynamicDatabase("RRHO");
    options.setSpeciesDescriptor(species);
    options.setDefaultComposition("N: 0.79, O: 0.21");
    Mixture equil(options);
    const int ns = equil.nSpecies();

    for (const std::vector<Case>& cases : mechanisms) {
        std::string text = "<mechanism>";
        for (const Case& c : cases)
            text += "<reaction formula=\"" + c.formula + "\"><arrhenius "
                "A=\"1.0e6\" n=\"-0.5\" T=\"30000.0\" /></reaction>";
        std::unique_ptr<Mixture> mix =
            createMixture(text + "</mechanism>", "ChemNonEqTTv", species);
        const int nr = mix->nReactions();
        REQUIRE(nr == cases.size());
        std::vector<double> rho(ns), g(ns), kf(nr), kb(nr), ropf(nr), ropb(nr);

        for (double Te : {6000.0, 9000.0, 14000.0}) {
            equil.equilibrate(Te, 1.0e4);
            equil.densities(rho.data());
            for (double T : {3000.0, 9000.0, 20000.0}) {
                double temperatures[2] = {T, Te};
                mix->setState(rho.data(), temperatures, 1);
                mix->forwardRateCoefficients(kf.data());
                mix->backwardRateCoefficients(kb.data());
                mix->forwardRatesOfProgress(ropf.data());
                mix->backwardRatesOfProgress(ropb.data());

                for (int r = 0; r < nr; ++r) {
                    INFO(cases[r].formula << ", T " << T << ", Te " << Te);
                    const Reaction& reaction = mix->reactions()[r];
                    REQUIRE(reaction.type() == cases[r].type);
                    const bool heavy = (cases[r].type == EXCHANGE);
                    const double Tr = (heavy ? T : Te);

                    // The equilibrium constant follows from Gibbs energies
                    double ln_kc = 0.0;
                    mix->speciesSTGOverRT(Tr, g.data());
                    for (int i = 0; i < ns; ++i)
                        ln_kc += (reaction.product(i) - reaction.reactant(i)) *
                            (std::log(ONEATM/(RU*Tr)) - g[i]);
                    const double k =
                        1.0e6*std::pow(Tr, -0.5)*std::exp(-30000.0/Tr);
                    CHECK(kf[r] == Approx(k).epsilon(1.0e-10));
                    CHECK(kb[r] == Approx(k*std::exp(-ln_kc)).epsilon(1.0e-10));

                    const double net = std::abs(ropf[r] - ropb[r])/ropf[r];
                    if (heavy && T != Te)
                        CHECK(net > 0.01);
                    else
                        CHECK(net < 1.0e-9);
                }
            }
        }
    }
}
