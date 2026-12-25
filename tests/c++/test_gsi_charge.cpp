#include "Configuration.h"
#include "mutation++.h"
#include <catch.hpp>
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <string>

using namespace Mutation;
using Eigen::Map;
using Eigen::VectorXd;

namespace {

struct Fixtures {
    std::string old = GlobalOptions::workingDirectory();
    Fixtures() { GlobalOptions::workingDirectory(TEST_DATA_FOLDER); }
    ~Fixtures() { GlobalOptions::workingDirectory(old); }
};

struct WallCase { double edgeT, pressure, wallT, dx; }; // K, Pa, K, m

// Mole fractions and temperature of the wall in ionized air.
struct Wall {
    Mixture mix;
    const bool energy;
    const int ns, nt;
    VectorXd edge, rho, T, x;
    double pressure, dx, edgeT;

    Wall(const MixtureOptions& opts, bool energy, const WallCase& c)
        : mix(opts), energy(energy), ns(mix.nSpecies()), nt(mix.nEnergyEqns()),
          rho(ns), T(VectorXd::Constant(nt, c.wallT)), dx(c.dx), edgeT(c.edgeT)
    {
        mix.equilibrate(c.edgeT, c.pressure);
        edge = Map<const VectorXd>(mix.X(), ns);
        mix.densities(rho.data());
        mix.setState(rho.data(), T.data(), 1);
        pressure = mix.P();
    }

    bool solve() {
        const VectorXd Te = VectorXd::Constant(nt, edgeT);
        mix.setSurfaceState(rho.data(), T.data(), 1);
        mix.setDiffusionModel(edge.data(), dx);
        if (energy)
            mix.setGasFourierHeatFluxModel(Te.data(), dx);
        mix.setIterationsSurfaceBalance(100);
        const bool converged = mix.solveSurfaceBalance();
        mix.getSurfaceState(rho.data(), T.data(), 1);
        mix.setState(rho.data(), T.data(), 1);
        x = Map<const VectorXd>(mix.X(), ns);
        return converged;
    }

    double netCharge() const {
        double q = 0.;
        for (int i = 0; i < ns; ++i) q += x[i]*mix.speciesCharge(i)/QE;
        return q;
    }

    // Relative species imbalance. The direct flux function does not lose the
    // flux of a species that is absent at the wall. It needs one temperature.
    double imbalance() {
        VectorXd gradient = (x - edge)/dx, flux(ns), w(ns);
        Eigen::Index major;
        x.maxCoeff(&major);
        gradient[major] -= gradient.sum();
        double field;
        mix.surfaceReactionRates(w.data());
        mix.setState(rho.data(), T.data(), 1);
        mix.stefanMaxwellMassFluxes(gradient.data(), flux.data(), field);
        return (flux - w).lpNorm<Eigen::Infinity>() /
               (flux.cwiseAbs() + w.cwiseAbs()).maxCoeff();
    }

    // Start from the pressure of the edge.
    void setEdgePressure(double p) {
        rho *= p/pressure;
        pressure = p;
    }

    // Largest imbalance of an ion relative to its own fluxes, and that of the
    // heat fluxes. The wall radiates with an emissivity of 0.86.
    struct Errors { double ion, heat; };
    Errors errors() {
        VectorXd gradient = (x - edge)/dx, V(ns), w(ns), h(ns);
        double field;
        mix.surfaceReactionRates(w.data());
        mix.setState(rho.data(), T.data(), 1);
        mix.stefanMaxwell(gradient.data(), V.data(), field);
        const VectorXd flux = rho.cwiseProduct(V);
        Errors e {0., 0.};
        for (int i = 1; i < ns; ++i)
            if (mix.speciesCharge(i) > 0.)
                e.ion = std::max(e.ion, std::abs(flux[i] - w[i]) /
                    (std::abs(flux[i]) + std::abs(w[i])));
        mix.getEnthalpiesMass(h.data());
        const double diffusion = h.dot(flux);
        const double conduction = mix.frozenThermalConductivity()*(edgeT - T[0])/dx;
        const double radiation = .86*SB*std::pow(T[0], 4);
        e.heat = std::abs(diffusion + conduction - radiation) /
            (std::abs(diffusion) + std::abs(conduction) + radiation);
        return e;
    }
};

} // namespace

TEST_CASE("Ionized walls converge to a neutral balanced state", "[gsi][charge]")
{
    Fixtures directory;
    struct { const char* mixture; WallCase wall; } const cases[] = {
        {"smb_air11_RRHO_ChemNonEq1T", { 5000., 1000., 3000., 1.e-5}},
        {"smb_air11_RRHO_ChemNonEq1T", { 7000., 101325., 1800., 1.e-5}},
        {"smb_air11_RRHO_ChemNonEq1T", { 8000., 101325., 300., 1.e-4}},
        {"smb_air11_RRHO_ChemNonEq1T", {11000., 1000., 1800., 1.e-5}},
        {"seb_air11_RRHO_ChemNonEq1T", { 5000., 100., 1000., 1.e-2}},
        {"seb_air11_RRHO_ChemNonEq1T", { 7000., 101325., 2000., 1.e-4}},
        {"seb_air11_RRHO_ChemNonEq1T", { 9000., 1000., 6000., 1.e-5}}};

    int restarts = 0;
    for (const auto& c : cases)
        for (const char* model : {"ChemNonEq1T", "ChemNonEqTTv"}) {
            INFO(c.mixture << ' ' << model << ", edge " << c.wall.edgeT << " K, "
                 << c.wall.pressure << " Pa, wall " << c.wall.wallT << " K, dx "
                 << c.wall.dx << " m");
            MixtureOptions opts(c.mixture);
            opts.setStateModel(model);
            const bool energy = c.mixture[1] == 'e';
            Wall wall(opts, energy, c.wall);
            REQUIRE(wall.solve());
            CHECK(wall.x[0] > 1.e-9);
            CHECK(wall.x.minCoeff() >= 0.);
            CHECK(std::abs(wall.netCharge()) < 1.e-12*wall.x[0] + 1.e-15);
            CHECK(std::abs(wall.mix.P()/wall.pressure - 1.) < 1.e-10);
            if (wall.nt == 1)
                CHECK(wall.imbalance() < 1.e-8);

            // The answer must not depend on the charge or ions of the start.
            Wall other(opts, energy, c.wall);
            other.rho[0] = 0.;
            other.rho[other.mix.speciesIndex("N+")] *= .7;
            // Recover the pressure of the first wall.
            other.mix.setState(other.rho.data(), other.T.data(), 1);
            other.rho *= wall.pressure/other.mix.P();
            if (!other.solve())
                continue;
            ++restarts;
            for (int i = 0; i < wall.ns; ++i) {
                INFO(wall.mix.speciesName(i));
                CHECK(std::abs(other.x[i] - wall.x[i]) < 1.e-5);
            }
            CHECK(std::abs(other.T[0]/wall.T[0] - 1.) < 1.e-5);
        }
    CHECK(restarts >= 10); // of 14
}

TEST_CASE("Ionized walls do not report success with a vanished ion", "[gsi][charge]")
{
    Fixtures directory;
    // The field drives NO+ and N2+ to these walls faster than they recombine at
    // low concentration. An absent ion balances only if its flux is lost.
    for (const WallCase& c : {WallCase{8000., 10000., 2000., 1.e-3},
                              WallCase{9000., 1000., 3000., 1.e-3},
                              WallCase{11000., 10000., 1800., 1.e-5}}) {
        INFO("edge " << c.edgeT << " K, " << c.pressure << " Pa, wall " << c.wallT
             << " K, dx " << c.dx << " m");
        Wall wall(MixtureOptions("smb_air11_RRHO_ChemNonEq1T"), false, c);
        bool converged = true;
        REQUIRE_NOTHROW(converged = wall.solve());
        // Failure is allowed. A false success is not.
        if (converged)
            CHECK(wall.imbalance() < 1.e-6);
        CHECK(wall.x.minCoeff() >= 0.);
        CHECK(std::abs(wall.netCharge()) < 1.e-12);
    }
}

TEST_CASE("Solved ionized walls are reported as solved", "[gsi][charge]")
{
    Fixtures directory;
    // The step of a major species used to stop just above the tolerance, because
    // the smaller steps, which balance it, were set to zero.
    struct { const char* mixture; WallCase wall; } const cases[] = {
        {"seb_air11_RRHO_ChemNonEq1T", {4500., 500., 1500., 3.e-4}},
        {"seb_air11_RRHO_ChemNonEq1T", {4500., 1000., 4000., 5.e-4}},
        {"seb_air11_RRHO_ChemNonEq1T", {4500., 4000., 2000., 5.e-5}},
        {"seb_air11_RRHO_ChemNonEq1T", {5000., 1000., 2500., 1.e-4}},
        {"seb_air11_RRHO_ChemNonEq1T", {5000., 30000., 4000., 3.e-4}},
        {"seb_air11_RRHO_ChemNonEq1T", {5500., 4000., 2500., 1.e-3}},
        {"seb_air11_RRHO_ChemNonEq1T", {6000., 2000., 2000., 5.e-4}},
        {"seb_air11_RRHO_ChemNonEq1T", {6500., 1000., 3500., 5.e-5}},
        {"smb_air11_RRHO_ChemNonEq1T", {4500., 500., 2000., 3.e-4}},
        {"smb_air11_RRHO_ChemNonEq1T", {4500., 5000., 2000., 1.e-3}},
        {"smb_air11_RRHO_ChemNonEq1T", {5400., 500., 3500., 3.e-4}},
        {"smb_air11_RRHO_ChemNonEq1T", {7000., 30000., 3500., 1.e-3}}};
    for (const auto& c : cases) {
        INFO(c.mixture << ", edge " << c.wall.edgeT << " K, " << c.wall.pressure
             << " Pa, wall " << c.wall.wallT << " K, dx " << c.wall.dx << " m");
        const bool energy = c.mixture[1] == 'e';
        Wall wall(MixtureOptions(c.mixture), energy, c.wall);
        wall.setEdgePressure(c.wall.pressure);
        CHECK(wall.solve());
        CHECK(std::abs(wall.mix.P()/wall.pressure - 1.) < 1.e-10);
        const Wall::Errors e = wall.errors();
        CHECK(e.ion < 1.e-8);
        if (energy)
            CHECK(e.heat < 1.e-8);
    }
}

TEST_CASE("Walls that find their temperature balance every ion", "[gsi][charge]")
{
    Fixtures directory;
    // The fluxes of these ions are many orders smaller than the heat flux. The
    // solver used to drop the balance of O2+ and reported success at a wall
    // temperature up to 7 K away.
    for (const WallCase& c : {WallCase{5500., 2000., 3000., 5.e-4},
                              WallCase{6400., 10000., 2000., 3.e-4},
                              WallCase{6500., 10000., 2000., 3.e-4}}) {
        INFO("edge " << c.edgeT << " K, " << c.pressure << " Pa, wall " << c.wallT
             << " K, dx " << c.dx << " m");
        Wall wall(MixtureOptions("seb_air11_RRHO_ChemNonEq1T"), true, c);
        wall.setEdgePressure(c.pressure);
        CHECK(wall.solve());
        const Wall::Errors e = wall.errors();
        CHECK(e.ion < 1.e-8);
        CHECK(e.heat < 1.e-8);
    }
}

TEST_CASE("Walls do not report success without a heat balance", "[gsi][charge]")
{
    Fixtures directory;
    // The estimated electron heat conductivity diverges near the solution. Edges
    // which differ in the 11th digit led to a wall at 1933 K instead of 2023 K,
    // where the step vanished with a heat flux of 14 MW/m^2 left over.
    const WallCase c {5400., 3000., 2000., 7.e-4};
    for (int k = 0; k < 10; ++k) {
        INFO("edge " << k);
        Wall wall(MixtureOptions("seb_air11_RRHO_ChemNonEq1T"), true, c);
        wall.setEdgePressure(c.pressure);
        for (int i = 1; i < wall.ns; ++i)
            wall.edge[i] *= 1. + 1.e-11*((7*k + 3*i) % 5 - 2);
        bool converged = true;
        REQUIRE_NOTHROW(converged = wall.solve());
        // Failure is allowed. A false success is not.
        if (converged) {
            const Wall::Errors e = wall.errors();
            CHECK(e.ion < 1.e-6);
            CHECK(e.heat < 1.e-6);
        }
    }
}

TEST_CASE("Ionized walls keep their pressure with two temperatures", "[gsi][charge]")
{
    const Fixtures fixtures;
    for (bool energy : {false, true}) {
        MixtureOptions opts(energy ? "seb_air11_RRHO_ChemNonEq1T" :
                                     "smb_air11_RRHO_ChemNonEq1T");
        opts.setStateModel("ChemNonEqTTv");
        if (energy)
            opts.setGSIMechanism("seb_air_catalysis_gamma_ions_noneq");
        for (double Tv : {1000., 3000., 6000., 9000.}) {
            INFO((energy ? "energy" : "mass") << " balance, Tv = " << Tv);
            Wall wall(opts, energy, {7000., 1.e4, 3000., 1.e-4});
            wall.T[1] = Tv;
            wall.mix.setState(wall.rho.data(), wall.T.data(), 1);
            const double pressure = wall.mix.P();

            // The electrons have the pressure of their own temperature. A flow
            // solver starts each solve from the returned state, so that small
            // errors would add up.
            for (int k = 0; k < 5; ++k) {
                REQUIRE(wall.solve());
                CHECK(std::abs(wall.mix.P()/pressure-1.) < 1.e-10);
            }
            CHECK(wall.T[1] == Tv);
            CHECK(wall.x[0] > 1.e-4);
        }
    }
}

TEST_CASE("Two-temperature walls warm up from a cold first guess", "[gsi][charge]")
{
    const Fixtures fixtures;
    MixtureOptions opts("seb_air11_RRHO_ChemNonEq1T");
    opts.setStateModel("ChemNonEqTTv");
    opts.setGSIMechanism("seb_air_catalysis_gamma_ions_noneq");
    for (double Tv : {2000., 4000., 8000.}) {
        double hot = 0.;
        for (double start : {4000., 1000., 500., 300.}) {
            INFO("Tv = " << Tv << ", from " << start << " K");
            Wall wall(opts, true, {10000., 1.e4, start, 2.e-5});
            wall.T[1] = Tv;
            // The same pressure from every start
            wall.mix.setState(wall.rho.data(), wall.T.data(), 1);
            wall.rho *= 1.e4/wall.mix.P();
            CHECK(wall.solve());
            CHECK(std::abs(wall.mix.P()/1.e4 - 1.) < 1.e-10);
            CHECK(wall.T[1] == Tv);
            if (start == 4000.)
                hot = wall.T[0];
            CHECK(hot > 4000.);
            CHECK(std::abs(wall.T[0]/hot - 1.) < 1.e-9);
        }
    }
}
