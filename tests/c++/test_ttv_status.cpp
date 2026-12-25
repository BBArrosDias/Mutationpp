#include "Configuration.h"
#include "mutation++.h"
#include <catch.hpp>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

using namespace Mutation;

namespace {

typedef std::vector<double> Values;
typedef Mixture::StateUpdate Update;

struct Fixtures {
    std::string old = GlobalOptions::workingDirectory();
    Fixtures() { GlobalOptions::workingDirectory(TEST_DATA_FOLDER); }
    ~Fixtures() { GlobalOptions::workingDirectory(old); }
};

// Collects what the library prints.
struct Output {
    std::ostringstream text;
    std::streambuf* old = std::cout.rdbuf(text.rdbuf());
    ~Output() { std::cout.rdbuf(old); }
};

MixtureOptions options(const std::string& species)
{
    MixtureOptions opts;
    opts.setSpeciesDescriptor(species);
    opts.setThermodynamicDatabase("RRHO");
    opts.setStateModel("ChemNonEqTTv");
    return opts;
}

// Everything which defines the state, compared bit for bit
Values snapshot(const Mixture& mix)
{
    const int ns = mix.nSpecies();
    Values s(mix.X(), mix.X() + ns);
    s.insert(s.end(), mix.Y(), mix.Y() + ns);
    s.insert(s.end(),
        {mix.T(), mix.Tr(), mix.Tv(), mix.Tel(), mix.Te(), mix.P()});
    return s;
}

struct Energies {
    double total, vibronic; // J/m^3
    double scale, slope;    // size of the terms, vibronic heat capacity
};

Energies energies(Mixture& mix, const Values& rho)
{
    const int ns = mix.nSpecies();
    Values e(2*ns), cv(2*ns);
    mix.getEnergiesMass(e.data());
    mix.getCvsMass(cv.data());
    Energies sum = {0., 0., mix.P(), 0.};
    for (int i = 0; i < ns; ++i) {
        sum.total += rho[i]*e[i];
        sum.vibronic += rho[i]*e[i+ns];
        sum.scale += rho[i]*std::abs(e[i]);
        sum.slope += rho[i]*cv[i+ns];
    }
    return sum;
}

Values equilibriumDensities(Mixture& mix, double T, double P)
{
    mix.equilibrate(T, P);
    Values rho(mix.nSpecies());
    mix.densities(rho.data());
    return rho;
}

const double NaN = std::numeric_limits<double>::quiet_NaN();
const double Inf = std::numeric_limits<double>::infinity();

} // namespace

TEST_CASE("Two-temperature status rejects invalid input and keeps the state",
          "[state][status]")
{
    Fixtures directory;
    Mixture mix("air11_RRHO_ChemNonEqTTv");
    const Values rho = equilibriumDensities(mix, 9000., 101325.);
    const Values T = {9000., 6000.};
    mix.setState(rho.data(), T.data(), 1);
    const Energies e = energies(mix, rho);
    const Values before = snapshot(mix);
    const Values y(mix.Y(), mix.Y() + mix.nSpecies());

    Output output;
    auto rejected = [&](const Values& amounts, const Values& values, int vars) {
        CHECK_THROWS_AS(
            mix.setStateWithStatus(amounts.data(), values.data(), vars), Error);
        CHECK((snapshot(mix) == before));
    };

    const Values good[] = {{e.total, e.vibronic}, T, {mix.P(), T[0], T[1]}};
    for (int vars = 0; vars < 3; ++vars) {
        const Values& amounts = (vars == 2 ? y : rho);
        for (double bad : {NaN, Inf, -Inf, -1.e-20})
            for (int i : {0, 3, mix.nSpecies() - 1}) {
                INFO("set " << vars << ", species " << i << " = " << bad);
                Values changed = amounts;
                changed[i] = bad;
                rejected(changed, good[vars], vars);
            }
        rejected(Values(rho.size(), 0.), good[vars], vars);
        for (std::size_t k = 0; k < good[vars].size(); ++k)
            for (double bad : {NaN, Inf, -Inf, 0., -300.}) {
                if (vars == 0 && std::isfinite(bad))
                    continue; // finite energies are tested below
                INFO("set " << vars << ", value " << k << " = " << bad);
                Values changed = good[vars];
                changed[k] = bad;
                rejected(amounts, changed, vars);
            }
        // The next valid update is not affected by the rejected ones.
        CHECK(mix.setStateWithStatus(amounts.data(), good[vars].data(), vars) ==
              Update::Accepted);
        CHECK(std::abs(mix.T() - T[0]) < 1.e-6);
        CHECK(std::abs(mix.Tv() - T[1]) < 1.e-6);
        mix.setState(rho.data(), T.data(), 1);
        REQUIRE((snapshot(mix) == before));
    }
    rejected(rho, {1.e308, 1.e308}, 1); // pressure overflows
    rejected(rho, T, 99);
    rejected(rho, T, -1);
    CHECK(output.text.str().empty());
}

TEST_CASE("Two-temperature status rejects energies without matching temperatures",
          "[state][status]")
{
    Fixtures directory;
    for (const char* name : {"air11_RRHO_ChemNonEqTTv", "air5_RRHO_ChemNonEqTTv"}) {
        Mixture mix(name);
        const Values rho = equilibriumDensities(mix, 5000., 1000.);
        const double cold[2] = {50., 50.}, hot[2] = {7000., 5000.};
        mix.setState(rho.data(), cold, 1);
        const Energies low = energies(mix, rho);
        mix.setState(rho.data(), hot, 1);
        const Energies high = energies(mix, rho);

        const double cases[][2] = {
            {low.total - high.vibronic, 0.},             // T below zero
            {low.total, high.vibronic},                  // all in the vibronic mode
            {high.total, -1.e-9*high.scale},             // slightly negative
            {high.total, -high.vibronic},
            {1.e300, high.vibronic},                     // squares overflow
            {high.total, 1.e300},
            {1.5e308, 1.5e308}};                         // norm overflows
        for (double start : {60., 300., 9000., 60000.})
            for (const auto& energy : cases) {
                INFO(name << " from " << start << " K, " << energy[0] << ' '
                     << energy[1] << " J/m^3");
                const double T[2] = {start, start};
                mix.setState(rho.data(), T, 1);
                const Values before = snapshot(mix);
                Output output;
                CHECK_THROWS_AS(mix.setStateWithStatus(rho.data(), energy, 0), Error);
                CHECK((snapshot(mix) == before));
                CHECK(output.text.str().empty());
            }
    }
}

TEST_CASE("Two-temperature status publishes the same state as setState",
          "[state][status]")
{
    Fixtures directory;
    for (const char* name : {"air11_RRHO_ChemNonEqTTv", "air5_RRHO_ChemNonEqTTv"}) {
        Mixture plain(name), status(name);
        const Values rho = equilibriumDensities(plain, 6000., 5000.);
        for (double T : {250., 1000., 5000., 15000.})
            for (double Tv : {250., 1000., 5000., 15000.}) {
                INFO(name << ' ' << T << ' ' << Tv);
                const double exact[2] = {T, Tv}, start[2] = {1.1*T, .95*Tv};
                plain.setState(rho.data(), exact, 1);
                const Energies e = energies(plain, rho);
                const Values y(plain.Y(), plain.Y() + plain.nSpecies());
                const double sets[3][3] =
                    {{e.total, e.vibronic, 0.}, {T, Tv, 0.}, {plain.P(), T, Tv}};
                for (int vars = 0; vars < 3; ++vars) {
                    const Values& amounts = (vars == 2 ? y : rho);
                    plain.setState(rho.data(), start, 1);
                    status.setState(rho.data(), start, 1);
                    plain.setState(amounts.data(), sets[vars], vars);
                    CHECK(status.setStateWithStatus(
                        amounts.data(), sets[vars], vars) == Update::Accepted);
                    CHECK((snapshot(plain) == snapshot(status)));
                }
            }
    }
}

TEST_CASE("Two-temperature updates find valid states from any previous state",
          "[state][status]")
{
    const double temperatures[] = {50., 200., 1000., 8000., 50000.};
    // Helium has no vibronic energy when cold, which leaves Tv undetermined.
    for (const char* species : {"N2 O2 NO N O", "Ar Ar+ e-", "He", "H2 H"}) {
        Mixture mix(options(species)), plain(options(species));
        const int ns = mix.nSpecies();
        Values rho(ns);
        for (int i = 0; i < ns; ++i)
            rho[i] = (mix.speciesName(i) == "e-" || mix.speciesName(i) == "Ar+" ?
                1.e-4 : 1.e-2)*mix.speciesMw(i);
        for (double T : temperatures)
            for (double Tv : temperatures)
                for (double start : {0., 50., 300., 60000.}) {
                    INFO(species << " T " << T << " Tv " << Tv << " from " << start);
                    const double exact[2] = {T, Tv}, first[2] = {start, start};
                    mix.setState(rho.data(), exact, 1);
                    plain.setState(rho.data(), exact, 1);
                    const Energies e = energies(mix, rho);
                    const double energy[2] = {e.total, e.vibronic};
                    if (start > 0.) {
                        mix.setState(rho.data(), first, 1);
                        plain.setState(rho.data(), first, 1);
                    } else {
                        // Leave whatever setState makes of a negative energy.
                        Output output;
                        const double bad[2] = {e.total, -e.scale};
                        for (int k = 0; k < 3; ++k) {
                            mix.setState(rho.data(), bad, 0);
                            plain.setState(rho.data(), bad, 0);
                        }
                    }

                    Output output;
                    REQUIRE_NOTHROW(mix.setStateWithStatus(rho.data(), energy, 0));
                    REQUIRE_NOTHROW(plain.setState(rho.data(), energy, 0));
                    CHECK((snapshot(plain) == snapshot(mix)));
                    CHECK(output.text.str().empty());
                    const Energies r = energies(mix, rho);
                    const double tol = 1.e-11*(e.scale + r.scale);
                    CHECK(std::abs(r.total - e.total) < tol);
                    CHECK(std::abs(r.vibronic - e.vibronic) < tol);
                    CHECK(std::abs(mix.T()/T - 1.) < 1.e-8);
                    REQUIRE(mix.Tv() >= 10.);
                    if (tol < 1.e-3*e.slope*Tv)
                        CHECK(std::abs(mix.Tv() - Tv) < 1.e-8*Tv + 2.*tol/e.slope);
                }
    }
}

TEST_CASE("A bad two-temperature update does not affect later ones",
          "[state][status]")
{
    // The bad cell is not reported by setState. The next cell must be right.
    Fixtures directory;
    Mixture mix("air11_RRHO_ChemNonEqTTv");
    const Values rho = equilibriumDensities(mix, 6000., 5000.);
    const double states[][2] = {{250., 250.}, {9000., 4000.}, {20000., 12000.}};
    for (const auto& T : states) {
        mix.setState(rho.data(), T, 1);
        const Energies e = energies(mix, rho);
        const double good[2] = {e.total, e.vibronic};
        const double cases[][2] = {
            {e.total, -1.e-9*e.scale}, {e.total, -e.scale},
            {e.vibronic - 10.*e.scale, e.vibronic}, {NaN, e.vibronic},
            {e.total, Inf}, {1.5e308, 1.5e308}};
        for (const auto& bad : cases) {
            INFO("T " << T[0] << ", bad energies " << bad[0] << ' ' << bad[1]);
            {
                Output output;
                for (int k = 0; k < 2; ++k)
                    REQUIRE_NOTHROW(mix.setState(rho.data(), bad, 0));
            }
            Output output;
            REQUIRE_NOTHROW(mix.setState(rho.data(), good, 0));
            CHECK(std::abs(mix.T()/T[0] - 1.) < 1.e-8);
            CHECK(std::abs(mix.Tv()/T[1] - 1.) < 1.e-6);
            CHECK(output.text.str().empty());
        }
    }
}

TEST_CASE("Two-temperature status leaves a Newton cycle", "[state][status]")
{
    // Newton alternates between 5000 K and 47000 K without leaving the bracket.
    Mixture mix(options("CO2 CO O2 O C"));
    const Values rho =
        {2.478097e-7, 3.613593e-6, 3.475578e-7, 3.065885e-9, 0.}; // kg/m^3
    const double exact[2] = {4308.2226, 21362.133}, start[2] = {8962.3, 3830.2};
    mix.setState(rho.data(), exact, 1);
    const Energies e = energies(mix, rho);
    const double energy[2] = {e.total, e.vibronic};
    mix.setState(rho.data(), start, 1);
    REQUIRE_NOTHROW(mix.setStateWithStatus(rho.data(), energy, 0));
    CHECK(std::abs(mix.T() - exact[0]) < 1.e-6);
    CHECK(std::abs(mix.Tv() - exact[1]) < 1.e-6);
}

TEST_CASE("Two-temperature status accepts states with zero total energy",
          "[state][status]")
{
    // The formation energy of the atoms cancels the energy of the cold
    // molecules. The relative tolerance is then smaller than round-off.
    for (const char* species : {"N2 N", "CO2 O"}) {
        Mixture mix(options(species));
        for (double T = 100.; T < 400.; T *= 1.03) {
            INFO(species << " at " << T << " K");
            const double exact[2] = {T, T}, start[2] = {1.05*T, .95*T};
            Values rho(2, 1.e-3), e(4);
            mix.setState(rho.data(), exact, 1);
            mix.getEnergiesMass(e.data());
            const double y = e[0]/(e[0] - e[1]);
            rho = {1.e-3*(1. - y), 1.e-3*y};
            const Energies target = energies(mix, rho);
            REQUIRE(std::abs(target.total) < 1.e-12*target.scale);
            const double energy[2] = {target.total, target.vibronic};
            mix.setState(rho.data(), start, 1);
            REQUIRE_NOTHROW(mix.setStateWithStatus(rho.data(), energy, 0));
            CHECK(std::abs(mix.T()/T - 1.) < 1.e-9);
        }
    }
}
