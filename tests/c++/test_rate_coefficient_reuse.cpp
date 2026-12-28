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

// The rate coefficients are kept between calls while the temperatures of the
// state stay the same numbers.  These tests compare a mixture that has gone
// through a sequence of states with a mixture built for the one state: the
// results must be the same numbers, not merely close.

#include "mutation++.h"
#include <catch.hpp>

#include <cmath>
#include <limits>
#include <string>
#include <vector>

using namespace Mutation;

namespace {

struct TestState {
    std::vector<double> rho;
    std::vector<double> T;
};

struct Sources {
    std::vector<double> kf, kb, rop, w, omega;
};

// Densities of a neutral gas, different for each value of k
std::vector<double> densities(const Mixture& mix, int k)
{
    const int ns = mix.nSpecies();
    std::vector<double> rho(ns);
    for (int i = 0; i < ns; ++i)
        rho[i] = 1.0e-3 * (1.0 + ((7*i + 3*k) % 11)) / (1.0 + i);

    if (mix.hasElectrons()) {
        double q = 0.0;
        for (int i = 1; i < ns; ++i)
            q += mix.speciesCharge(i) / QE * rho[i] / mix.speciesMw(i);
        REQUIRE(q > 0.0);
        rho[0] = q * mix.speciesMw(0);
    }
    return rho;
}

Sources evaluate(Mixture& mix, const TestState& s)
{
    Sources r;
    r.kf.resize(mix.nReactions());
    r.kb.resize(mix.nReactions());
    r.rop.resize(mix.nReactions());
    r.w.resize(mix.nSpecies());
    r.omega.assign(mix.nEnergyEqns(), 0.0);

    mix.setState(s.rho.data(), s.T.data(), 1);
    mix.netProductionRates(r.w.data());
    if (mix.nEnergyEqns() > 1)
        mix.energyTransferSource(r.omega.data());
    mix.forwardRateCoefficients(r.kf.data());
    mix.backwardRateCoefficients(r.kb.data());
    mix.netRatesOfProgress(r.rop.data());
    return r;
}

Sources evaluateFresh(
    const std::string& name, const std::string& model, const TestState& s)
{
    MixtureOptions opts(name);
    opts.setStateModel(model);
    Mixture mix(opts);
    return evaluate(mix, s);
}

bool sameNumbers(const std::vector<double>& a, const std::vector<double>& b)
{
    if (a.size() != b.size()) return false;
    for (std::size_t i = 0; i < a.size(); ++i)
        if (!(a[i] == b[i])) return false;
    return true;
}

void checkSame(const Sources& a, const Sources& b)
{
    CHECK(sameNumbers(a.kf, b.kf));
    CHECK(sameNumbers(a.kb, b.kb));
    CHECK(sameNumbers(a.rop, b.rop));
    CHECK(sameNumbers(a.w, b.w));
    CHECK(sameNumbers(a.omega, b.omega));
}

int countDifferent(const std::vector<double>& a, const std::vector<double>& b)
{
    int n = 0;
    for (std::size_t i = 0; i < a.size(); ++i)
        if (a[i] != b[i]) ++n;
    return n;
}

} // namespace

TEST_CASE("Rate coefficients after many states equal a new mixture's",
    "[kinetics]")
{
    const char* cases [][2] = {
        {"air_5", "ChemNonEq1T"}, {"air_11", "ChemNonEq1T"},
        {"air_5", "ChemNonEqTTv"}, {"air_11", "ChemNonEqTTv"}
    };

    for (int c = 0; c < 4; ++c) {
        const std::string name = cases[c][0], model = cases[c][1];
        INFO(name << " " << model);

        MixtureOptions opts(name);
        opts.setStateModel(model);
        Mixture mix(opts);
        const int nt = mix.nEnergyEqns();

        // T and Tv of the sequence.  Rows 1 and 2 repeat the temperatures of
        // row 0 with another composition, row 4 changes T by the smallest
        // step of the number format, rows 5 and 6 change one temperature
        // alone, row 7 exchanges the two, row 8 returns to row 0.
        const double T0 = 9000.0, Tv0 = 6000.0;
        const double temps [][2] = {
            {T0, Tv0}, {T0, Tv0}, {T0, Tv0}, {4500.0, 3000.0},
            {std::nextafter(4500.0, 5000.0), 3000.0},
            {std::nextafter(4500.0, 5000.0), 3500.0},
            {12000.0, 3500.0}, {3500.0, 12000.0}, {T0, Tv0}
        };

        for (int k = 0; k < 9; ++k) {
            TestState s;
            s.rho = densities(mix, k == 8 ? 0 : k);
            s.T.assign(temps[k], temps[k] + nt);
            INFO("row " << k);

            const Sources used = evaluate(mix, s);
            checkSame(used, evaluateFresh(name, model, s));

            // The same state once more
            checkSame(evaluate(mix, s), used);

            for (std::size_t i = 0; i < used.kf.size(); ++i) {
                CHECK(std::isfinite(used.kf[i]));
                CHECK(std::isfinite(used.kb[i]));
            }
        }
    }
}

TEST_CASE("A change of one temperature alone reaches the rate coefficients",
    "[kinetics]")
{
    MixtureOptions opts("air_11");
    opts.setStateModel("ChemNonEqTTv");
    Mixture mix(opts);

    TestState a;
    a.rho = densities(mix, 0);
    a.T.push_back(9000.0);
    a.T.push_back(6000.0);
    const Sources ra = evaluate(mix, a);

    SECTION("vibrational and electron temperature") {
        TestState b = a;
        b.T[1] = 6001.0;
        const Sources rb = evaluate(mix, b);
        checkSame(rb, evaluateFresh("air_11", "ChemNonEqTTv", b));

        // Dissociation by heavy particles runs at sqrt(T Tv) and the reactions
        // with electrons at Te = Tv
        CHECK(countDifferent(ra.kf, rb.kf) > 0);
        CHECK(countDifferent(ra.kb, rb.kb) > 0);
    }

    SECTION("translational temperature by the smallest step") {
        TestState b = a;
        b.T[0] = std::nextafter(9000.0, 10000.0);
        const Sources rb = evaluate(mix, b);
        checkSame(rb, evaluateFresh("air_11", "ChemNonEqTTv", b));
        CHECK(countDifferent(ra.kf, rb.kf) > 0);
    }

    SECTION("backward coefficients asked first after the change") {
        TestState b = a;
        b.T[0] = 7000.0;
        b.T[1] = 8000.0;
        mix.setState(b.rho.data(), b.T.data(), 1);
        std::vector<double> kb(mix.nReactions()), kf(mix.nReactions());
        mix.backwardRateCoefficients(kb.data());
        mix.forwardRateCoefficients(kf.data());

        const Sources fresh = evaluateFresh("air_11", "ChemNonEqTTv", b);
        CHECK(sameNumbers(kb, fresh.kb));
        CHECK(sameNumbers(kf, fresh.kf));
    }

    SECTION("back to the first state") {
        TestState b = a;
        b.T[0] = 15000.0;
        b.T[1] = 2000.0;
        evaluate(mix, b);
        checkSame(evaluate(mix, a), ra);
    }
}

TEST_CASE("Two mixtures keep their own rate coefficients", "[kinetics]")
{
    MixtureOptions opts("air_11");
    opts.setStateModel("ChemNonEqTTv");
    Mixture one(opts), two(opts);

    TestState a, b;
    a.rho = densities(one, 1);
    a.T.push_back(8000.0);
    a.T.push_back(5000.0);
    b.rho = densities(two, 2);
    b.T.push_back(5000.0);
    b.T.push_back(8000.0);

    const Sources fa = evaluateFresh("air_11", "ChemNonEqTTv", a);
    const Sources fb = evaluateFresh("air_11", "ChemNonEqTTv", b);
    REQUIRE(countDifferent(fa.kf, fb.kf) > 0);

    // In turn, three times
    for (int i = 0; i < 3; ++i) {
        checkSame(evaluate(one, a), fa);
        checkSame(evaluate(two, b), fb);
    }

    // Exchanged
    checkSame(evaluate(one, b), fb);
    checkSame(evaluate(two, a), fa);
}

TEST_CASE("One rate manager called with two mixtures follows each", "[kinetics]")
{
    // The same species, reactions and temperature with two sets of
    // thermodynamic data, which give other equilibrium constants and with
    // them other backward rate coefficients.  A mixture owns its rate manager
    // and never calls it for another mixture, but the manager allows it.
    MixtureOptions opts("air_11");
    opts.setStateModel("ChemNonEq1T");
    Mixture rrho(opts);
    opts.setThermodynamicDatabase("NASA-9");
    Mixture nasa(opts);
    REQUIRE(rrho.nReactions() == nasa.nReactions());
    const int nr = rrho.nReactions();

    const double T = 9000.0;
    const std::vector<double> rho = densities(rrho, 1);
    rrho.setState(rho.data(), &T, 1);
    nasa.setState(rho.data(), &T, 1);

    // What each mixture gives to a manager of its own
    Kinetics::RateManager own_rrho(rrho.nSpecies(), rrho.reactions());
    Kinetics::RateManager own_nasa(nasa.nSpecies(), nasa.reactions());
    own_rrho.update(rrho);
    own_nasa.update(nasa);
    const std::vector<double> kf_rrho(own_rrho.lnkf(), own_rrho.lnkf() + nr);
    const std::vector<double> kb_rrho(own_rrho.lnkb(), own_rrho.lnkb() + nr);
    const std::vector<double> kf_nasa(own_nasa.lnkf(), own_nasa.lnkf() + nr);
    const std::vector<double> kb_nasa(own_nasa.lnkb(), own_nasa.lnkb() + nr);
    REQUIRE(countDifferent(kb_rrho, kb_nasa) > 0);

    // One manager for both, in turn and twice in a row
    Kinetics::RateManager shared(rrho.nSpecies(), rrho.reactions());
    const Mixture* const order [] = {
        &rrho, &nasa, &nasa, &rrho, &rrho, &nasa, &rrho};
    for (int i = 0; i < 7; ++i) {
        INFO("call " << i);
        const bool is_rrho = (order[i] == &rrho);
        shared.update(*order[i]);
        const std::vector<double> kf(shared.lnkf(), shared.lnkf() + nr);
        const std::vector<double> kb(shared.lnkb(), shared.lnkb() + nr);
        CHECK(countDifferent(kf, is_rrho ? kf_rrho : kf_nasa) == 0);
        CHECK(countDifferent(kb, is_rrho ? kb_rrho : kb_nasa) == 0);
    }
}
