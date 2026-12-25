/*
 * Wall methods of a mixture that has no wall, and iteration limits that the
 * surface balance cannot use.  Both are errors that the caller can catch.
 */

#include "mutation++.h"
#include "Configuration.h"
#include "TestMacros.h"
#include <catch.hpp>
#include <cmath>
#include <vector>

using namespace Mutation;

TEST_CASE("Wall methods of a mixture without a wall report an error", "[gsi]")
{
    // air_5 has no gsi_mechanism, so it has no surface.
    Mixture mix("air_5");
    const int ns = mix.nSpecies();
    std::vector<double> rho(ns, 0.), out(ns, -7.);
    rho[mix.speciesIndex("N2")] = 0.0077; // kg/m^3
    rho[mix.speciesIndex("O2")] = 0.0023;
    double T = 3000., value = -7.; // K
    const double dx = 1.e-3; // m
    mix.setState(rho.data(), &T, 1);
    const double viscosity = mix.viscosity();

    CHECK_THROWS_AS(mix.setSurfaceState(rho.data(), &T, 1), LogicError);
    CHECK_THROWS_AS(mix.getSurfaceState(out.data(), &value, 1), LogicError);
    CHECK_THROWS_AS(mix.surfaceReactionRates(out.data()), LogicError);
    CHECK_THROWS_AS(mix.surfaceReactionRatesPerReaction(out.data()), LogicError);
    CHECK_THROWS_AS(mix.nSurfaceReactions(), LogicError);
    CHECK_THROWS_AS(mix.setDiffusionModel(mix.X(), dx), LogicError);
    CHECK_THROWS_AS(mix.setGasFourierHeatFluxModel(&T, dx), LogicError);
    CHECK_THROWS_AS(mix.setGasRadHeatFlux(&value), LogicError);
    CHECK_THROWS_AS(mix.solveSurfaceBalance(), LogicError);
    CHECK_THROWS_AS(mix.setIterationsSurfaceBalance(5), LogicError);
    CHECK_THROWS_AS(mix.setWriteConvergenceSurfaceBalance(false), LogicError);
    CHECK_THROWS_AS(mix.setConvergenceToleranceSurfaceBalance(1.e-8), LogicError);
    CHECK_THROWS_AS(mix.getMassBlowingRate(value), LogicError);
    CHECK_THROWS_AS(mix.getRadiativeHeatFlux(value), LogicError);
    CHECK_THROWS_AS(mix.getSurfaceEmissivity(value), LogicError);

    // Nothing was written and the gas is as it was.
    CHECK(value == -7.);
    for (int i = 0; i < ns; ++i)
        CHECK(out[i] == -7.);
    CHECK(mix.T() == 3000.);
    CHECK(mix.viscosity() == viscosity);
}

TEST_CASE("The surface balance refuses an iteration limit below 1", "[gsi]")
{
    TestDataFolder folder;
    const double edgeT = 5000., P = 1000., dx = 1.e-3, guess = 1000.; // K, Pa, m, K

    // Air at 5000 K heats an inert wall that radiates.  The wall temperature
    // is not converged after a few iterations, so it shows which limit was in
    // force.
    auto wallTemperature = [&](Mixture& mix) {
        const int ns = mix.nSpecies();
        std::vector<double> edge(ns), gas(ns), wall(ns);
        mix.equilibriumComposition(edgeT, P, edge.data());
        const double density = mix.density(guess, P, edge.data());
        mix.convert<Thermodynamics::X_TO_Y>(edge.data(), gas.data());
        for (int i = 0; i < ns; ++i)
            gas[i] *= density;
        mix.setDiffusionModel(edge.data(), dx);
        mix.setGasFourierHeatFluxModel(&edgeT, dx);
        mix.setSurfaceState(gas.data(), &guess, 1);
        CHECK_FALSE(mix.solveSurfaceBalance());
        double T;
        mix.getSurfaceState(wall.data(), &T, 1);
        return T;
    };

    Mixture plain("seb_inert_NASA9_ChemNonEq1T");
    Mixture refused("seb_inert_NASA9_ChemNonEq1T");
    Mixture longer("seb_inert_NASA9_ChemNonEq1T");
    CHECK_THROWS_AS(refused.setIterationsSurfaceBalance(0), InvalidInputError);
    CHECK_THROWS_AS(refused.setIterationsSurfaceBalance(-1), InvalidInputError);
    longer.setIterationsSurfaceBalance(6);

    // A refused limit leaves the default of 5 in place.
    const double reference = wallTemperature(plain);
    CHECK(std::isfinite(reference));
    CHECK(reference > guess);
    CHECK(wallTemperature(refused) == reference);
    CHECK(wallTemperature(longer) != reference);
}
