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

// Reactions among gas species next to a solid.  The number density is that of
// the gas while the mole fractions count the solid too, so the concentrations
// of the gas species must not depend on the amount of solid.

#include "mutation++.h"
#include <catch.hpp>

#include <cmath>
#include <string>
#include <vector>

using namespace Mutation;
using namespace Catch;

namespace {

struct Rates {
    std::vector<double> f, b, net, w;
};

// Air with 0.2, 0.1, 0.05, 0.3 and 0.15 mol/m3 of N, O, NO, N2 and O2 and the
// given moles of graphite per cubic metre, when the list holds graphite
Rates ratesAt(Mixture& mix, double T, double graphite)
{
    const double gas [] = {0.2, 0.1, 0.05, 0.3, 0.15};
    const int ns = mix.nSpecies();
    std::vector<double> rho(ns);
    for (int i = 0; i < ns; ++i)
        rho[i] = mix.speciesMw(i) * (i < mix.nGas() ? gas[i] : graphite);
    mix.setState(rho.data(), &T, 1);

    Rates r;
    r.f.resize(mix.nReactions());
    r.b.resize(mix.nReactions());
    r.net.resize(mix.nReactions());
    r.w.resize(ns);
    mix.forwardRatesOfProgress(r.f.data());
    mix.backwardRatesOfProgress(r.b.data());
    mix.netRatesOfProgress(r.net.data());
    mix.netProductionRates(r.w.data());
    return r;
}

void checkClose(
    const std::vector<double>& a, const std::vector<double>& b, std::size_t n)
{
    REQUIRE(a.size() >= n);
    REQUIRE(b.size() >= n);
    for (std::size_t i = 0; i < n; ++i) {
        INFO("entry " << i);
        CHECK(std::isfinite(a[i]));
        CHECK(a[i] == Approx(b[i]).epsilon(1.0e-11));
    }
}

} // namespace

TEST_CASE("Gas reaction rates do not depend on the amount of solid",
    "[kinetics][thermo]")
{
    MixtureOptions gas_opts("air_5");
    gas_opts.setStateModel("ChemNonEq1T");
    gas_opts.setThermodynamicDatabase("NASA-9");
    gas_opts.setSpeciesDescriptor("N O NO N2 O2");
    Mixture gas(gas_opts);

    MixtureOptions dust_opts(gas_opts);
    dust_opts.setSpeciesDescriptor("N O NO N2 O2 C(gr)");
    Mixture dust(dust_opts);

    REQUIRE(dust.nGas() == 5);
    REQUIRE(dust.nSpecies() == 6);
    REQUIRE(dust.nReactions() == gas.nReactions());
    const std::size_t nr = gas.nReactions();

    const double temperatures [] = {1500.0, 3000.0, 6000.0};
    for (int k = 0; k < 3; ++k) {
        const double T = temperatures[k];
        INFO("T = " << T);
        const Rates ref = ratesAt(gas, T, 0.0);

        const double amounts [] = {0.0, 1.0, 9.0, 1.0e3};
        for (int j = 0; j < 4; ++j) {
            INFO("graphite " << amounts[j] << " mol/m3");
            const Rates r = ratesAt(dust, T, amounts[j]);

            // The gas has not changed: 0.8 mol/m3 in all
            CHECK(dust.P() == Approx(0.8 * RU * T).epsilon(1.0e-12));

            checkClose(r.f, ref.f, nr);
            checkClose(r.b, ref.b, nr);
            checkClose(r.net, ref.net, nr);
            checkClose(r.w, ref.w, 5);
            CHECK(r.w[5] == 0.0);

            // Something reacts, so the comparison is not of zeros
            double largest = 0.0;
            for (std::size_t i = 0; i < nr; ++i)
                largest = std::max(largest, r.f[i]);
            CHECK(largest > 1.0e-3);
        }
    }
}

TEST_CASE("Concentrations next to a solid follow the law of mass action",
    "[kinetics][thermo]")
{
    MixtureOptions opts("air_5");
    opts.setStateModel("ChemNonEq1T");
    opts.setThermodynamicDatabase("NASA-9");
    opts.setSpeciesDescriptor("N O NO N2 O2 C(gr)");
    Mixture mix(opts);

    // 0.2 mol/m3 of each gas species and 1 mol/m3 of graphite at 3,000 K
    const double T = 3000.0;
    std::vector<double> rho(6);
    for (int i = 0; i < 6; ++i)
        rho[i] = mix.speciesMw(i) * (i < 5 ? 0.2 : 1.0);
    mix.setState(rho.data(), &T, 1);

    const int nr = mix.nReactions();
    std::vector<double> kf(nr), rf(nr);
    mix.forwardRateCoefficients(kf.data());
    mix.forwardRatesOfProgress(rf.data());

    // A reaction of two gas species without a third body runs at
    // kf times 0.2 times 0.2, and one with a third body of efficiency one
    // for all five gas species at kf times 0.2 times 1.0
    int exchanges = 0, dissociations = 0;
    for (int i = 0; i < nr; ++i) {
        const Kinetics::Reaction& reaction = mix.reactions()[i];
        INFO(reaction.formula());
        if (!reaction.isThirdbody() && reaction.nReactants() == 2) {
            CHECK(rf[i] == Approx(kf[i] * 0.04).epsilon(1.0e-12));
            ++exchanges;
        } else if (reaction.isThirdbody() && reaction.nReactants() == 1) {
            // Graphite is not a collision partner
            double partners = 1.0;
            for (std::size_t j = 0; j < reaction.efficiencies().size(); ++j) {
                REQUIRE(reaction.efficiencies()[j].first < 5);
                partners += (reaction.efficiencies()[j].second - 1.0) * 0.2;
            }
            CHECK(rf[i] == Approx(kf[i] * 0.2 * partners).epsilon(1.0e-12));
            ++dissociations;
        }
    }
    CHECK(exchanges >= 2);
    CHECK(dissociations >= 3);
}

TEST_CASE("Jacobian of the production rates next to a solid",
    "[kinetics][thermo]")
{
    MixtureOptions opts("air_5");
    opts.setStateModel("ChemNonEq1T");
    opts.setThermodynamicDatabase("NASA-9");
    opts.setSpeciesDescriptor("N O NO N2 O2 C(gr)");
    Mixture mix(opts);
    const int ns = 6;

    const double temperatures [] = {2000.0, 3000.0, 6000.0};
    const double graphite [] = {0.0, 1.0, 9.0};

    for (int k = 0; k < 3; ++k) {
        const double T = temperatures[k];

        // The Jacobian of the gas without graphite in the volume
        std::vector<double> reference(ns*ns);

        for (int g = 0; g < 3; ++g) {
            INFO("T = " << T << ", graphite " << graphite[g] << " mol/m3");
            const double moles [] = {0.2, 0.1, 0.05, 0.3, 0.15, graphite[g]};
            std::vector<double> rho(ns), jac(ns*ns), wp(ns), wm(ns);
            for (int i = 0; i < ns; ++i)
                rho[i] = mix.speciesMw(i) * moles[i];

            mix.setState(rho.data(), &T, 1);
            mix.jacobianRho(jac.data());
            if (g == 0)
                reference = jac;

            // The same gas has the same Jacobian, whatever the graphite
            for (int i = 0; i < ns*ns; ++i) {
                INFO("entry " << i);
                CHECK(jac[i] == Approx(reference[i]).epsilon(1.0e-11));
            }

            // Centred differences in each partial density.  The rates are
            // polynomials of at most third degree in a density, and the step
            // of 1e-4 of the density leaves a relative error near 1e-8.
            for (int j = 0; j < ns; ++j) {
                const double step =
                    (rho[j] > 0.0 ? 1.0e-4 * rho[j] : 1.0e-6);
                std::vector<double> r = rho;
                r[j] = rho[j] + step;
                mix.setState(r.data(), &T, 1);
                mix.netProductionRates(wp.data());
                r[j] = (rho[j] > 0.0 ? rho[j] - step : 0.0);
                mix.setState(r.data(), &T, 1);
                mix.netProductionRates(wm.data());
                const double width = r[j];

                double scale = 0.0;
                for (int i = 0; i < ns; ++i)
                    scale = std::max(scale, std::abs(jac[i*ns + j]));

                for (int i = 0; i < ns; ++i) {
                    INFO("row " << i << ", column " << j);
                    const double difference =
                        (wp[i] - wm[i]) / (rho[j] + step - width);
                    if (j == 5) {
                        // More graphite changes no rate
                        CHECK(jac[i*ns + j] == 0.0);
                        CHECK(difference == Approx(0.0).margin(1.0e-6));
                    } else {
                        CHECK(jac[i*ns + j] ==
                            Approx(difference).margin(1.0e-6 * scale));
                    }
                }
            }
        }
    }
}
