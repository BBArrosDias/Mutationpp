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

#include "mutation++.h"
#include "Configuration.h"
#include "TestMacros.h"
#include <catch.hpp>
#include <Eigen/Dense>
#include <memory>

using namespace Mutation;
using namespace Mutation::Transfer;
using namespace Catch;
using namespace Eigen;


TEST_CASE("Energy transfer source terms are zero in equilibrium",
    "[transfer]"
)
{
    const std::string transfer_terms [] = {
        "OmegaCE", "OmegaCElec", "OmegaCV", "OmegaET", "OmegaI", "OmegaVT"
    };

    const double tol = std::numeric_limits<double>::epsilon()*1000;

    MIXTURE_LOOP
    (
        // Loop over the different transfer terms
        for (int i = 0; i < 6; ++i) {
            SECTION(transfer_terms[i]) {
                TransferModel* p_omega =
                     Utilities::Config::Factory<TransferModel>::create(
                         transfer_terms[i], mix);

                EQUILIBRATE_LOOP
                (
                    double rhoe = mix.mixtureEnergyMass()*mix.density();
                    CHECK(p_omega->source() / rhoe == Approx(0.0).margin(tol));
                )

                delete p_omega;
            }
        }

        SECTION("Total") {
            VectorXd omega(mix.nEnergyEqns()-1);

            EQUILIBRATE_LOOP
            (
                mix.energyTransferSource(omega.data());
                double rhoe = mix.mixtureEnergyMass()*mix.density();
                for (int i = 0; i < mix.nEnergyEqns()-1; ++i)
                    CHECK(omega[i]/rhoe == Approx(0.0).margin(tol));
            )
        }
    )
}

/*
 * The term is the production rate of the first species times 3/2 R/M of that
 * species times the electron temperature.  The first species is the electron
 * in air with ions and atomic nitrogen in neutral air, 25,000 times heavier.
 * Each term is made directly, as the test above makes them, and must use the
 * mass of its own mixture whichever mixture was served first in the process.
 */
TEST_CASE("The chemistry-electron energy term uses its own mixture after another mixture's", "[transfer]")
{
    MixtureOptions ionized_options("air_11");
    ionized_options.setStateModel("ChemNonEqTTv");
    Mixture ionized(ionized_options);

    MixtureOptions neutral_options("air_5");
    neutral_options.setStateModel("ChemNonEqTTv");
    Mixture neutral(neutral_options);

    // Amounts in mol/m^3, far from equilibrium at these temperatures
    const double T[] = {9000., 7000.};  // K, translation and vibration
    for (Mixture* p_mix : {&ionized, &neutral}) {
        VectorXd rho = VectorXd::Zero(p_mix->nSpecies());
        auto amount = [&](const char* name, double moles) {
            const int i = p_mix->speciesIndex(name);
            rho[i] = moles*p_mix->speciesMw(i);
        };
        amount("N2", 0.5); amount("O2", 0.1); amount("NO", 0.03);
        amount("N", 0.2);  amount("O", 0.15);
        if (p_mix->hasElectrons()) {
            amount("NO+", 0.01); amount("e-", 0.01);
        }
        p_mix->setState(rho.data(), T, 1);
    }

    auto check = [](Mixture& mix) {
        INFO("first species " << mix.speciesName(0));
        std::unique_ptr<TransferModel> term(
            Utilities::Config::Factory<TransferModel>::create("OmegaCE", mix));
        VectorXd wdot(mix.nSpecies());
        mix.netProductionRates(wdot.data());
        REQUIRE(wdot[0] != 0.0);
        const double expected = wdot[0]*1.5*RU/mix.speciesMw(0)*mix.Te();
        CHECK(term->source() == Approx(expected).epsilon(1.0e-12));
    };

    check(ionized);
    check(neutral);
    check(neutral);
    check(ionized);
}
