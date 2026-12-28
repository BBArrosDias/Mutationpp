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

// Reactions in a frozen gas that carries a solid.  A reaction with a third
// body, as O2 + M = 2 O, takes its collision partners M from the gas.  The
// solid in the volume is no partner, and the rates do not depend on it.

#include "mutation++.h"
#include "Configuration.h"
#include <catch.hpp>

#include <algorithm>
#include <cmath>
#include <string>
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

TEST_CASE("A solid in the gas is no third body of a reaction", "[kinetics]")
{
    Mixture mix(dustyAir(true));
    Mixture gas(dustyAir(false));
    const int nr = mix.nReactions();
    REQUIRE(nr == 5);
    REQUIRE(gas.nReactions() == nr);

    const double temperatures [] = {1000.0, 3000.0, 5500.0};
    const double graphite [] = {0.0, 0.5, 5.0};

    for (int j = 0; j < 3; ++j) {
        const double T = temperatures[j];
        const std::vector<double> rho_gas = partialDensities(gas, 0.0);
        gas.setState(rho_gas.data(), &T, 1);
        std::vector<double> ef(nr), eb(nr), en(nr), ew(5);
        gas.forwardRatesOfProgress(ef.data());
        gas.backwardRatesOfProgress(eb.data());
        gas.netRatesOfProgress(en.data());
        gas.netProductionRates(ew.data());

        for (int k = 0; k < 3; ++k) {
            INFO("T = " << T << ", graphite " << graphite[k] << " mol/m3");
            const std::vector<double> rho = partialDensities(mix, graphite[k]);
            mix.setState(rho.data(), &T, 1);
            std::vector<double> f(nr), b(nr), n(nr), w(6);
            mix.forwardRatesOfProgress(f.data());
            mix.backwardRatesOfProgress(b.data());
            mix.netRatesOfProgress(n.data());
            mix.netProductionRates(w.data());

            for (int r = 0; r < nr; ++r) {
                INFO("reaction " << r);
                CHECK(f[r] == Approx(ef[r]).epsilon(1.0e-12));
                CHECK(b[r] == Approx(eb[r]).epsilon(1.0e-12));
                CHECK(n[r] == Approx(en[r]).epsilon(1.0e-10)
                    .margin(1.0e-12*std::abs(ef[r])));
            }
            for (int i = 0; i < 5; ++i) {
                INFO(mix.speciesName(i));
                double scale = 0.0;
                for (int r = 0; r < nr; ++r)
                    scale = std::max(scale, std::abs(ef[r]));
                CHECK(w[i] == Approx(ew[i]).epsilon(1.0e-10)
                    .margin(1.0e-12*scale*mix.speciesMw(i)));
            }
            CHECK(w[5] == 0.0);
        }
    }

    // By hand at 3,000 K, mol/(m3 s).  O2 + M = 2 O with the partners
    // 0.02 + 0.08 + 0.2 (0.04 + 0.10 + 0.06) = 0.14 mol/m3:
    // 1e16 T^-1.5 exp(-59360/T) m3/(mol s) times 0.06 times 0.14.
    // N2 + O = NO + N: 5.7e6 T^0.42 exp(-42938/T) m3/(mol s) times 0.10
    // times 0.08, without a third body.
    const double T = 3000.0;
    for (int k = 0; k < 3; ++k) {
        INFO("graphite " << graphite[k] << " mol/m3");
        const std::vector<double> rho = partialDensities(mix, graphite[k]);
        mix.setState(rho.data(), &T, 1);
        std::vector<double> f(nr);
        mix.forwardRatesOfProgress(f.data());
        const double kO2 = 1.0e16 * std::pow(T, -1.5) * std::exp(-59360.0/T);
        CHECK(f[1] == Approx(kO2 * 0.06 * 0.14).epsilon(1.0e-9));
        CHECK(f[1] == Approx(1.304239219).epsilon(1.0e-8));
        CHECK(f[3] == Approx(0.8006516721).epsilon(1.0e-8));
    }
}

TEST_CASE("The source Jacobian has no third-body term for a solid",
    "[kinetics]")
{
    Mixture mix(dustyAir(true));
    Mixture gas(dustyAir(false));

    const double temperatures [] = {3000.0, 5500.0};
    const double graphite [] = {0.0, 0.5, 5.0};

    for (int j = 0; j < 2; ++j) for (int k = 0; k < 3; ++k) {
        const double T = temperatures[j];
        INFO("T = " << T << ", graphite " << graphite[k] << " mol/m3");
        const std::vector<double> rho = partialDensities(mix, graphite[k]);
        mix.setState(rho.data(), &T, 1);
        std::vector<double> jac(36);
        mix.jacobianRho(jac.data());

        // The block of the gas species is that of the same gas in a list
        // without graphite
        const std::vector<double> rho_gas = partialDensities(gas, 0.0);
        gas.setState(rho_gas.data(), &T, 1);
        std::vector<double> expected(25);
        gas.jacobianRho(expected.data());
        double scale = 0.0;
        for (int i = 0; i < 25; ++i)
            scale = std::max(scale, std::abs(expected[i]));
        REQUIRE(scale > 0.0);
        for (int i = 0; i < 5; ++i) for (int l = 0; l < 5; ++l) {
            INFO("d source " << i << " / d density " << l);
            CHECK(jac[i*6+l] == Approx(expected[i*5+l]).epsilon(1.0e-10)
                .margin(1.0e-12*scale));
        }

        // Nothing depends on the graphite and nothing produces it
        for (int i = 0; i < 6; ++i) {
            CHECK(jac[i*6+5] == 0.0);
            CHECK(jac[5*6+i] == 0.0);
        }

        // Against centred differences of the production rates at fixed T
        for (int l = 0; l < 6; ++l) {
            if (rho[l] == 0.0) continue;
            const double h = 1.0e-5 * rho[l];
            std::vector<double> up(rho), down(rho), wu(6), wd(6);
            up[l] += h; down[l] -= h;
            mix.setState(up.data(), &T, 1);
            mix.netProductionRates(wu.data());
            mix.setState(down.data(), &T, 1);
            mix.netProductionRates(wd.data());
            for (int i = 0; i < 6; ++i) {
                INFO("d source " << i << " / d density " << l);
                CHECK(jac[i*6+l] == Approx((wu[i]-wd[i])/(2.0*h))
                    .epsilon(1.0e-6).margin(1.0e-8*scale));
            }
        }
    }
}

TEST_CASE("An efficiency written for a solid in a mechanism is not used",
    "[kinetics]")
{
    // The mechanism of the fixture is the one of air_5 with graphite written
    // among the collision partners of its three reactions with a third
    // body, with the efficiencies 3, 3 and 0.5.
    struct Directory {
        std::string previous = GlobalOptions::workingDirectory();
        Directory() { GlobalOptions::workingDirectory(TEST_DATA_FOLDER); }
        ~Directory() { GlobalOptions::workingDirectory(previous); }
    } directory;
    MixtureOptions opts = dustyAir(true);
    opts.setMechanism("air5_graphite_partner_mech");
    Mixture named(opts);
    Mixture plain(dustyAir(true));
    const int nr = named.nReactions();
    REQUIRE(nr == 5);
    REQUIRE(plain.nReactions() == nr);

    const double temperatures [] = {1000.0, 3000.0, 5500.0};
    const double graphite [] = {0.0, 0.5, 5.0};

    for (int j = 0; j < 3; ++j) for (int k = 0; k < 3; ++k) {
        const double T = temperatures[j];
        INFO("T = " << T << ", graphite " << graphite[k] << " mol/m3");
        const std::vector<double> rho = partialDensities(named, graphite[k]);
        named.setState(rho.data(), &T, 1);
        plain.setState(rho.data(), &T, 1);

        // The rates are those of the mechanism without the entries
        std::vector<double> f(nr), b(nr), n(nr), w(6);
        std::vector<double> ef(nr), eb(nr), en(nr), ew(6);
        named.forwardRatesOfProgress(f.data());
        named.backwardRatesOfProgress(b.data());
        named.netRatesOfProgress(n.data());
        named.netProductionRates(w.data());
        plain.forwardRatesOfProgress(ef.data());
        plain.backwardRatesOfProgress(eb.data());
        plain.netRatesOfProgress(en.data());
        plain.netProductionRates(ew.data());
        double scale = 0.0;
        for (int r = 0; r < nr; ++r)
            scale = std::max(scale, std::abs(ef[r]));
        REQUIRE(scale > 0.0);
        for (int r = 0; r < nr; ++r) {
            INFO("reaction " << r);
            CHECK(f[r] == Approx(ef[r]).epsilon(1.0e-12));
            CHECK(b[r] == Approx(eb[r]).epsilon(1.0e-12));
            CHECK(n[r] == Approx(en[r]).epsilon(1.0e-10)
                .margin(1.0e-12*scale));
        }
        for (int i = 0; i < 5; ++i) {
            INFO(named.speciesName(i));
            CHECK(w[i] == Approx(ew[i]).epsilon(1.0e-10)
                .margin(1.0e-12*scale*named.speciesMw(i)));
        }
        CHECK(w[5] == 0.0);

        // and so is the Jacobian, where nothing depends on the graphite
        std::vector<double> jac(36), expected(36);
        named.jacobianRho(jac.data());
        plain.jacobianRho(expected.data());
        double jscale = 0.0;
        for (int i = 0; i < 36; ++i)
            jscale = std::max(jscale, std::abs(expected[i]));
        REQUIRE(jscale > 0.0);
        for (int i = 0; i < 6; ++i) for (int l = 0; l < 6; ++l) {
            INFO("d source " << i << " / d density " << l);
            CHECK(jac[i*6+l] == Approx(expected[i*6+l]).epsilon(1.0e-10)
                .margin(1.0e-12*jscale));
        }
        for (int i = 0; i < 6; ++i) {
            CHECK(jac[i*6+5] == 0.0);
            CHECK(jac[5*6+i] == 0.0);
        }
    }

    // By hand at 3,000 K, mol/(m3 s), as in the first test: the partners of
    // O2 + M = 2 O are 0.14 mol/m3 of gas for any amount of graphite.  With
    // the efficiency 3 counted, 0.5 mol/m3 of graphite would give
    // 0.14 + 1.5 = 1.64 mol/m3 of partners.
    const double T = 3000.0;
    for (int k = 0; k < 3; ++k) {
        INFO("graphite " << graphite[k] << " mol/m3");
        const std::vector<double> rho = partialDensities(named, graphite[k]);
        named.setState(rho.data(), &T, 1);
        std::vector<double> f(nr);
        named.forwardRatesOfProgress(f.data());
        const double kO2 = 1.0e16 * std::pow(T, -1.5) * std::exp(-59360.0/T);
        CHECK(f[1] == Approx(kO2 * 0.06 * 0.14).epsilon(1.0e-9));
        CHECK(f[1] == Approx(1.304239219).epsilon(1.0e-8));
    }
}
