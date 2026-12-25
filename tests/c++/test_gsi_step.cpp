#include "Configuration.h"
#include "NewtonSolver.h"
#include "SurfaceNewtonStep.h"
#include "mutation++.h"
#include <catch.hpp>
#include <Eigen/Dense>
#include <cmath>
#include <limits>
#include <string>

using namespace Mutation;
using Eigen::Map;
using Eigen::VectorXd;
using Mutation::GasSurfaceInteraction::applySurfaceNewtonStep;

namespace {

struct Fixtures {
    std::string old = GlobalOptions::workingDirectory();
    Fixtures() { GlobalOptions::workingDirectory(TEST_DATA_FOLDER); }
    ~Fixtures() { GlobalOptions::workingDirectory(old); }
};

struct WallCase {
    const char* mixture;
    double edgeT, pressure, wallT, dx; // K, Pa, K, m
};

struct WallResult {
    bool converged;
    VectorXd rho, T; // kg/m^3, K
    double residual; // relative, mass, energy and pressure
};

// Solves from the edge composition and evaluates the balances from public
// functions, independently of the solver. The edge is in equilibrium unless its
// mole fractions are given.
WallResult solveWall(
    const WallCase& c, const int iterations = 100, const VectorXd& x = VectorXd())
{
    const std::string name(c.mixture);
    const bool energy = name.compare(0, 3, "seb") == 0;
    const double emissivity = name.find("inert") == std::string::npos ? .86 : 1.;
    MixtureOptions opts(name);
    if (name.find("TTv") != std::string::npos)
        opts.setThermodynamicDatabase("RRHO");
    Mixture mix(opts);
    const int ns = mix.nSpecies(), nt = mix.nEnergyEqns();

    const VectorXd edgeT = VectorXd::Constant(nt, c.edgeT);
    if (x.size() == 0)
        mix.equilibrate(c.edgeT, c.pressure);
    else {
        const VectorXd rho = x.cwiseProduct(
            Map<const VectorXd>(mix.speciesMw().data(), ns))*c.pressure/(RU*c.edgeT);
        mix.setState(rho.data(), edgeT.data(), 1);
    }
    const VectorXd edge = Map<const VectorXd>(mix.X(), ns);
    WallResult r;
    r.rho.resize(ns);
    r.T = VectorXd::Constant(nt, c.wallT);
    mix.densities(r.rho.data());
    mix.setState(r.rho.data(), r.T.data(), 1);
    const double pressure = mix.P();

    mix.setSurfaceState(r.rho.data(), r.T.data(), 1);
    mix.setDiffusionModel(edge.data(), c.dx);
    if (energy)
        mix.setGasFourierHeatFluxModel(edgeT.data(), c.dx);
    mix.setIterationsSurfaceBalance(iterations);
    r.converged = mix.solveSurfaceBalance();
    mix.getSurfaceState(r.rho.data(), r.T.data(), 1);

    VectorXd w(ns), v(ns), h(ns*nt), lambda(nt);
    mix.surfaceReactionRates(w.data());
    mix.setState(r.rho.data(), r.T.data(), 1);
    const VectorXd gradient = (Map<const VectorXd>(mix.X(), ns) - edge)/c.dx;
    double field;
    mix.stefanMaxwell(gradient.data(), v.data(), field);
    const VectorXd flux = r.rho.cwiseProduct(v);
    const double blowing = w.sum();
    const VectorXd mass = flux + r.rho/r.rho.sum()*blowing - w;
    r.residual = std::max(
        mass.lpNorm<Eigen::Infinity>() /
            std::max((flux.cwiseAbs() + w.cwiseAbs()).maxCoeff(), 1.e-8),
        std::abs(mix.P()/pressure - 1.));
    if (energy) {
        mix.getEnthalpiesMass(h.data());
        mix.frozenThermalConductivityVector(lambda.data());
        const double conduction = lambda.dot((r.T - edgeT)/c.dx);
        const double radiation = emissivity*SB*std::pow(r.T(0), 4);
        const double diffusion = h.head(ns).dot(flux);
        const double convection = mix.mixtureHMass()*blowing;
        r.residual = std::max(r.residual,
            std::abs(diffusion + convection - conduction - radiation) /
            (std::abs(diffusion) + std::abs(convection) +
             std::abs(conduction) + radiation));
    }
    return r;
}

} // namespace

TEST_CASE("Surface Newton step is exact when admissible and bounded otherwise",
          "[gsi][step]")
{
    const double tol = 1.e-12;
    VectorXd x(5), dx(5);
    x << .5, .3, .2, 1000., 900.; // three mole fractions, two temperatures

    // An admissible step is unchanged, including one that lands on zero or
    // within the tolerance of it.
    dx << -.1, .3, -.2, 300., 0.;
    VectorXd y = x;
    REQUIRE(applySurfaceNewtonStep(y, dx, 3, tol));
    CHECK(y == x - dx);
    dx << -.3 - .5*tol, .3 + .5*tol, 0., -2000., 0.;
    y = x;
    REQUIRE(applySurfaceNewtonStep(y, dx, 3, tol));
    CHECK(y == x - dx);

    // Depleted species keep part of their value. The sum is conserved.
    dx << -.6, .8, -.2, 10., 0.;
    y = x;
    REQUIRE(applySurfaceNewtonStep(y, dx, 3, tol));
    CHECK(y.head(3).minCoeff() > 0.);
    CHECK(std::abs(y.head(3).sum() - 1.) < 1.e-15);
    CHECK(y(1) < x(1));
    CHECK(y(3) == 990.);

    // An absent species stays absent if the step would make it negative.
    x << .8, 0., .2, 1000., 900.;
    dx << -.1, .1, 0., 0., 0.;
    y = x;
    REQUIRE(applySurfaceNewtonStep(y, dx, 3, tol));
    CHECK(y(1) == 0.);

    // Temperatures move by a bounded factor when they would leave the range.
    dx << 0., 0., 0., 5000., 0.;
    y = x;
    REQUIRE(applySurfaceNewtonStep(y, dx, 3, tol));
    CHECK(y(3) == 800.);
    CHECK(y(4) == 900.);
    dx(3) = -1.e6;
    y = x;
    REQUIRE(applySurfaceNewtonStep(y, dx, 3, tol));
    CHECK(y(3) == 1250.);
    y(3) = 55.;
    dx(3) = 100.;
    REQUIRE(applySurfaceNewtonStep(y, dx, 3, tol));
    CHECK(y(3) == 50.);

    // Continuing outside the range or a nonfinite step is refused.
    VectorXd kept = y;
    CHECK_FALSE(applySurfaceNewtonStep(y, dx, 3, tol));
    CHECK(y == kept);
    dx(3) = -20.;
    CHECK(applySurfaceNewtonStep(y, dx, 3, tol));
    CHECK(y(3) == 70.);
    for (double bad : {std::numeric_limits<double>::quiet_NaN(),
                       std::numeric_limits<double>::infinity()}) {
        kept = y;
        dx(0) = bad;
        CHECK_FALSE(applySurfaceNewtonStep(y, dx, 3, tol));
        CHECK(y == kept);
    }
}

TEST_CASE("Newton solver stops when a step is refused", "[numerics][NewtonSolver][step]")
{
    struct Probe : Mutation::Numerics::NewtonSolver<double, Probe> {
        int evaluations = 0;
        void updateFunction(double&) { ++evaluations; }
        void updateJacobian(double&) {}
        double systemSolution() { return 0.; }
        double norm() const { return 0.; }
        bool applyStep(double&, double) { return false; }
    };
    Probe solver;
    double x = 1.;
    CHECK_FALSE(solver.solve(x));
    CHECK(x == 1.);
    CHECK(solver.evaluations == 1);
}

TEST_CASE("Wall balances converge through inadmissible Newton steps", "[gsi][step]")
{
    Fixtures directory;
    // The unbounded step passes through a negative density or temperature.
    for (const WallCase& c : {
            WallCase{"smb_sublimation_NASA9_ChemNonEq1T", 1000., 100., 1000., 1.},
            WallCase{"smb_sublimation_NASA9_ChemNonEq1T", 1000., 1000., 1800., 1.},
            WallCase{"smb_aircarbon11_RRHO_ChemNonEq1T", 7000., 101325., 300., 1.},
            WallCase{"seb_catalysis_NASA9_ChemNonEq1T", 3000., 100., 300., 1.e-2},
            WallCase{"seb_catalysis_NASA9_ChemNonEq1T", 3000., 1000., 300., 1.e-2},
            WallCase{"seb_oxidation_NASA9_ChemNonEq1T", 3000., 101325., 1000., 1.e-3},
            WallCase{"seb_oxidation_NASA9_ChemNonEq1T", 3000., 1000., 1000., 1.e-2},
            WallCase{"seb_inert_NASA9_ChemNonEq1T", 3000., 100., 300., 1.e-3},
            WallCase{"seb_aircarbon11_ablation_NASA9_ChemNonEqTTv", 3000., 10000., 1000., 1.e-3}}) {
        INFO(c.mixture << " edge " << c.edgeT << " K, " << c.pressure
             << " Pa, wall " << c.wallT << " K, dx " << c.dx << " m");
        WallResult r;
        REQUIRE_NOTHROW(r = solveWall(c));
        CHECK(r.converged);
        CHECK(r.rho.minCoeff() >= 0.);
        CHECK(r.T.minCoeff() > 50.);
        CHECK(r.T.maxCoeff() <= std::max(c.edgeT, c.wallT));
        CHECK(r.residual < 1.e-8);
    }
}

TEST_CASE("Walls at fixed temperature converge within five iterations", "[gsi][step]")
{
    Fixtures directory;
    // Five is the default limit. With a coarse difference step Newton converges
    // only linearly and needs at least seven iterations here.
    for (const WallCase& c : {
            WallCase{"smb_o2_RRHO_ChemNonEq1T", 9000., 1000., 1000., 1.e-5},
            WallCase{"smb_air5_RRHO_ChemNonEq1T", 9000., 1000., 2000., 1.e-3},
            WallCase{"smb_aircarbon11_RRHO_ChemNonEq1T", 8000., 10000., 1000., 1.e-5},
            WallCase{"smb_sublimation_NASA9_ChemNonEq1T", 3000., 10000., 1800., 1.e-3}}) {
        INFO(c.mixture << " edge " << c.edgeT << " K, " << c.pressure
             << " Pa, wall " << c.wallT << " K, dx " << c.dx << " m");
        const WallResult r = solveWall(c, 5);
        CHECK(r.converged);
        CHECK(r.rho.minCoeff() > 0.);
        CHECK(r.residual < 1.e-10);
    }
}

TEST_CASE("Failed wall balances report failure and leave an admissible state",
          "[gsi][step]")
{
    Fixtures directory;
    // Without bounds these reach negative values. Bounds relative to the
    // iterate alone converge near 0 K or at 6e5 K in the energy cases.
    for (const WallCase& c : {
            WallCase{"smb_air5_RRHO_ChemNonEq1T", 3000., 101325., 300., 1.},
            WallCase{"seb_catalysis_NASA9_ChemNonEq1T", 3000., 10000., 300., 1.e-3},
            WallCase{"seb_inert_NASA9_ChemNonEq1T", 3000., 100., 300., 1.e-5}}) {
        INFO(c.mixture << " edge " << c.edgeT << " K, " << c.pressure
             << " Pa, wall " << c.wallT << " K, dx " << c.dx << " m");
        WallResult r;
        REQUIRE_NOTHROW(r = solveWall(c));
        // A solver improvement may converge here. A false success may not.
        if (r.converged)
            CHECK(r.residual < 1.e-6);
        CHECK(r.rho.allFinite());
        CHECK(r.rho.minCoeff() >= 0.);
        CHECK(r.rho.sum() > 0.);
        CHECK(r.T.minCoeff() >= 50.);
        CHECK(r.T.maxCoeff() <= 50000.);
    }
}

TEST_CASE("Oxygen above a condensing carbon wall does not vanish at the wall",
          "[gsi][step][massflux]")
{
    Fixtures directory;
    Mixture mix(MixtureOptions("smb_sublimation_NASA9_ChemNonEq1T"));
    const int ns = mix.nSpecies();
    const int c3 = mix.speciesIndex("C3"), o2 = mix.speciesIndex("O2");
    const double T = 1500., p = 1.e4, dx = 1.e-3; // K, Pa, m
    VectorXd edge = VectorXd::Zero(ns), rho(ns), w(ns);
    edge(c3) = .05;
    edge(o2) = .95;

    // Mole fractions at the wall after a solve from the given ones
    auto solve = [&](const VectorXd& start, VectorXd& x) {
        rho = start.cwiseProduct(Map<const VectorXd>(mix.speciesMw().data(), ns))*p/(RU*T);
        mix.setSurfaceState(rho.data(), &T, 1);
        mix.setDiffusionModel(edge.data(), dx);
        mix.setIterationsSurfaceBalance(100);
        const bool converged = mix.solveSurfaceBalance();
        double Tw;
        mix.getSurfaceState(rho.data(), &Tw, 1);
        mix.setState(rho.data(), &T, 1);
        x = Map<const VectorXd>(mix.X(), ns);
        return converged;
    };

    VectorXd right, x;
    REQUIRE(solve(edge, right));
    REQUIRE(right.minCoeff() >= 0.);
    CHECK(right(o2) > edge(o2));

    // O2 does not react. The condensing vapor carries it to the wall, and it
    // diffuses back at the same rate: Y_O2 mdot = rho D M_O2 M_C3/M^2 dX/dx.
    mix.surfaceReactionRates(w.data());
    mix.setState(rho.data(), &T, 1);
    CHECK(w(o2) == 0.);
    CHECK(w(c3) > 0.);
    const int i = std::min(c3, o2), j = std::max(c3, o2);
    const double D = mix.collisionDB().nDij()[i*ns - i*(i+1)/2 + j]/mix.numberDensity();
    const double back = mix.density()*D*mix.speciesMw(o2)*mix.speciesMw(c3)
        / std::pow(mix.mixtureMw(), 2)*(right(o2) - edge(o2))/dx;
    const double carried = rho(o2)/rho.sum()*w.sum();
    CHECK(std::abs(back - carried) < 1.e-9*carried);

    // From a wall of nearly pure vapor, Newton steps point to negative O2 and
    // the bounded steps shrink it to zero. Without O2 the wall is not balanced.
    // A solver improvement may find the solution. A false success may not occur.
    for (double start : {1.e-1, 1.e-2, 1.e-4, 1.e-6, 1.e-8, 1.e-10, 1.e-14, 0.}) {
        INFO("start with x(O2) = " << start);
        VectorXd guess = VectorXd::Zero(ns);
        guess(o2) = start;
        guess(c3) = 1. - start;
        bool converged = true;
        REQUIRE_NOTHROW(converged = solve(guess, x));
        CHECK(x.allFinite());
        CHECK(x.minCoeff() >= 0.);
        if (converged)
            CHECK((x - right).lpNorm<Eigen::Infinity>() < 1.e-9);
    }
}

TEST_CASE("Driving forces near round-off or underflow do not stop a wall solve",
          "[gsi][step][massflux]")
{
    Fixtures directory;
    Mixture mix(MixtureOptions("smb_air5_RRHO_ChemNonEq1T"));
    const int ns = mix.nSpecies();
    VectorXd edge(ns), rho(ns);
    auto solve = [&](const VectorXd& start, double T, double p, double dx) {
        rho = start.cwiseProduct(Map<const VectorXd>(mix.speciesMw().data(), ns))*p/(RU*T);
        mix.setSurfaceState(rho.data(), &T, 1);
        mix.setDiffusionModel(edge.data(), dx);
        mix.setIterationsSurfaceBalance(100);
        const bool converged = mix.solveSurfaceBalance();
        mix.getSurfaceState(rho.data(), &T, 1);
        return converged;
    };

    // Cold air barely reacts. The major driving forces cancel to round-off,
    // which is large compared to those of the traces.
    for (double edgeT : {200., 300., 400., 500.})
        for (double p : {1., 100., 1.e4})
            for (double T : {300., 1000., 3000.})
                for (double dx : {1.e-6, 1.e-5, 1.e-4, 1.e-3}) {
                    INFO("edge " << edgeT << " K, " << p << " Pa, wall " << T
                         << " K, dx " << dx << " m");
                    mix.equilibrate(edgeT, p);
                    edge = Map<const VectorXd>(mix.X(), ns);
                    bool converged = false;
                    REQUIRE_NOTHROW(converged = solve(edge, T, p, dx));
                    CHECK(converged);
                    CHECK(rho.minCoeff() >= 0.);
                }

    // The smallest double at the edge, and a wall which starts without it
    edge.setZero();
    edge(mix.speciesIndex("N2")) = .79;
    edge(mix.speciesIndex("O2")) = .21;
    edge(mix.speciesIndex("N")) = std::numeric_limits<double>::denorm_min();
    for (const char* start : {"O", "NO", "N2", "O2"}) {
        INFO("start with pure " << start);
        VectorXd x = VectorXd::Zero(ns);
        x(mix.speciesIndex(start)) = 1.;
        bool converged = false;
        REQUIRE_NOTHROW(converged = solve(x, 1000., .01, 1.e-3));
        CHECK(converged);
        CHECK(rho.minCoeff() >= 0.);
    }
}

TEST_CASE("Small steps of trace species are not lost", "[gsi][step][massflux]")
{
    Fixtures directory;
    Mixture mix(MixtureOptions("smb_air5_RRHO_ChemNonEq1T"));
    const int ns = mix.nSpecies();
    // The steps of the traces fall below the tolerance of the solver while that
    // of NO, which balances their sum, stays above it.
    for (double trace : {1.e-9, 1.e-8, 1.e-7, 1.e-6, 1.e-5})
        for (double T : {1000., 2000., 3000.})
            for (double p : {1.e3, 1.e4, 1.e5})
                for (double dx : {1.e-6, 1.e-5, 1.e-4}) {
                    INFO("traces " << trace << ", wall " << T << " K, " << p
                         << " Pa, dx " << dx << " m");
                    VectorXd edge = VectorXd::Constant(ns, trace);
                    edge(mix.speciesIndex("NO")) = 1. - (ns-1)*trace;
                    const VectorXd rho = edge.cwiseProduct(
                        Map<const VectorXd>(mix.speciesMw().data(), ns))*p/(RU*T);
                    mix.setSurfaceState(rho.data(), &T, 1);
                    mix.setDiffusionModel(edge.data(), dx);
                    mix.setIterationsSurfaceBalance(100);
                    CHECK(mix.solveSurfaceBalance());
                }
}

TEST_CASE("Walls with an edge that is not a number report failure", "[gsi][step]")
{
    Fixtures directory;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (const char* name : {"smb_air5_RRHO_ChemNonEq1T", "smb_air11_RRHO_ChemNonEq1T"})
        for (const char* model : {"ChemNonEq1T", "ChemNonEqTTv"}) {
            MixtureOptions opts(name);
            opts.setStateModel(model);
            Mixture mix(opts);
            const int ns = mix.nSpecies();
            VectorXd T = VectorXd::Constant(mix.nEnergyEqns(), 1500.), rho(ns), out(ns);
            mix.equilibrate(6000., 1.e4);
            const VectorXd edge = Map<const VectorXd>(mix.X(), ns);
            mix.densities(rho.data());
            for (int bad = 0; bad < 3; ++bad) {
                INFO(name << " " << model << " case " << bad);
                VectorXd x = edge;
                if (bad == 1) x(ns-1) = nan;
                mix.setSurfaceState(rho.data(), T.data(), 1);
                mix.setDiffusionModel(x.data(), bad == 2 ? nan : 1.e-4);
                mix.setIterationsSurfaceBalance(100);
                bool converged = false;
                REQUIRE_NOTHROW(converged = mix.solveSurfaceBalance());
                CHECK(converged == (bad == 0));
                mix.getSurfaceState(out.data(), T.data(), 1);
                CHECK(out.allFinite());
                CHECK(out.minCoeff() >= 0.);
            }
        }
}

TEST_CASE("Walls that find their temperature keep all species", "[gsi][step][massflux]")
{
    Fixtures directory;
    // With fluxes computed as density times velocity, N and O vanish from these
    // walls. They were reported as converged at 1894.6, 2095.7 and 51.6 K.
    const WallCase cases[] = {
        {"seb_catalysis_NASA9_ChemNonEq1T", 2000., 9.9e5, 800., 2.1e-5},
        {"seb_catalysis_NASA9_ChemNonEq1T", 2200., 3.4e5, 640., 1.5e-5},
        {"seb_catalysis_NASA9_ChemNonEq1T", 7900., 19., 1000., 1.6e-3}};
    const double T[] = {1895.49, 2101.41, 1890.74}; // K
    for (int i = 0; i < 3; ++i) {
        INFO("edge " << cases[i].edgeT << " K");
        const WallResult r = solveWall(cases[i]);
        REQUIRE(r.converged);
        CHECK(r.residual < 1.e-8);
        CHECK(r.rho.minCoeff() > 0.);
        CHECK(std::abs(r.T(0) - T[i]) < .01);
    }
}

TEST_CASE("Mass balances count next to a much larger energy balance",
          "[gsi][step][massflux]")
{
    Fixtures directory;
    // Carbon vapor with a little oxygen below a thick layer. The mass balances
    // are 14 orders of magnitude smaller than the energy balance in SI units.
    // Without scaling, one of them was dropped and the solver reported 474 K.
    const char* name = "seb_oxidation_NASA9_ChemNonEq1T";
    Mixture mix{MixtureOptions(name)};
    VectorXd edge(mix.nSpecies());
    edge(mix.speciesIndex("O"))  = 2.e-4;
    edge(mix.speciesIndex("O2")) = 3.e-3;
    edge(mix.speciesIndex("CO")) = 4.e-3;
    edge(mix.speciesIndex("C"))  = .9928;
    const WallResult r = solveWall({name, 3000., 3.75e5, 2400., .1}, 100, edge);
    REQUIRE(r.converged);
    CHECK(r.residual < 1.e-8);
    CHECK(r.rho.minCoeff() > 0.);
    CHECK(std::abs(r.T(0) - 375.07) < .01);
}

TEST_CASE("Walls that find their temperature report an edge that is not a number",
          "[gsi][step]")
{
    Fixtures directory;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (const char* name : {"seb_catalysis_NASA9_ChemNonEq1T",
                             "seb_oxidation_NASA9_ChemNonEq1T",
                             "seb_air11_RRHO_ChemNonEq1T"}) {
        Mixture mix{MixtureOptions(name)};
        const int ns = mix.nSpecies();
        VectorXd rho(ns), out(ns);
        mix.equilibrate(6000., 1.e4);
        const VectorXd edge = Map<const VectorXd>(mix.X(), ns);
        const double wallT = 4000.;
        mix.densities(rho.data());
        rho *= 6000./wallT;
        for (int bad = 0; bad < 4; ++bad) {
            INFO(name << " case " << bad);
            VectorXd x = edge;
            if (bad == 1) x(ns-1) = nan;
            const double edgeT = bad == 2 ? nan : 6000.;
            const double dx = bad == 3 ? nan : 1.e-4;
            double T = wallT;
            mix.setSurfaceState(rho.data(), &T, 1);
            mix.setDiffusionModel(x.data(), 1.e-4);
            mix.setGasFourierHeatFluxModel(&edgeT, dx);
            mix.setIterationsSurfaceBalance(100);
            bool converged = false;
            REQUIRE_NOTHROW(converged = mix.solveSurfaceBalance());
            CHECK(converged == (bad == 0));
            mix.getSurfaceState(out.data(), &T, 1);
            CHECK(out.allFinite());
            CHECK(out.minCoeff() >= 0.);
            CHECK(std::isfinite(T));
        }
    }
}

TEST_CASE("Walls without a solution leave the gas at the returned state",
          "[gsi][step]")
{
    Fixtures directory;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (const char* name : {"seb_catalysis_NASA9_ChemNonEq1T",
                             "seb_air11_RRHO_ChemNonEq1T",
                             "smb_air5_RRHO_ChemNonEq1T",
                             "smb_air11_RRHO_ChemNonEq1T"}) {
        INFO(name);
        Mixture mix{MixtureOptions(name)};
        const int ns = mix.nSpecies();
        const double edgeT = 6000.;
        double T = 3000.;
        VectorXd rho(ns), wall(ns), gas(ns);
        mix.equilibrate(edgeT, 1.e4);
        VectorXd edge = Map<const VectorXd>(mix.X(), ns);
        mix.densities(rho.data());
        rho *= edgeT/T;
        // The first step is refused after the derivatives have been computed
        edge(ns-1) = nan;
        mix.setSurfaceState(rho.data(), &T, 1);
        mix.setDiffusionModel(edge.data(), 1.e-4);
        if (name[1] == 'e')
            mix.setGasFourierHeatFluxModel(&edgeT, 1.e-4);
        CHECK_FALSE(mix.solveSurfaceBalance());
        mix.getSurfaceState(wall.data(), &T, 1);
        mix.densities(gas.data());
        CHECK(mix.T() == T);
        CHECK((gas - wall).lpNorm<Eigen::Infinity>() < 1.e-14*wall.sum());
    }
}

TEST_CASE("The wall temperature does not depend on a cold first guess", "[gsi][step]")
{
    Fixtures directory;
    // The same composition and pressure at the wall for every first guess
    auto solveFrom = [](WallCase c, const double start) {
        Mixture mix{MixtureOptions(c.mixture)};
        mix.equilibrate(c.edgeT, c.pressure);
        c.pressure *= c.edgeT/start;
        c.wallT = start;
        return solveWall(c, 100, Map<const VectorXd>(mix.X(), mix.nSpecies()));
    };

    // Colder than its solution a wall receives more heat the warmer it gets. In
    // the oxidation case a search that cools the wall ends near 53 K, where the
    // conductivity vanishes and the balances seem to hold.
    for (const WallCase& c : {
            WallCase{"seb_inert_NASA9_ChemNonEq1T", 6000., 1.e4, 4000., 1.e-4},
            WallCase{"seb_catalysis_NASA9_ChemNonEq1T", 5000., 1.e4, 4000., 1.e-4},
            WallCase{"seb_oxidation_NASA9_ChemNonEq1T", 2000., 100., 4000., 1.e-4},
            WallCase{"seb_air11_RRHO_ChemNonEq1T", 7000., 1.e4, 4000., 1.e-4}}) {
        const WallResult hot = solveFrom(c, c.wallT);
        REQUIRE(hot.converged);
        CHECK(hot.T(0) > 1600.);
        for (double start : {50., 60., 100., 300., 1000., 1500.}) {
            INFO(c.mixture << " from " << start << " K");
            const WallResult r = solveFrom(c, start);
            CHECK(r.converged);
            CHECK(r.residual < 1.e-7);
            CHECK(std::abs(r.T(0)/hot.T(0) - 1.) < 1.e-10);
        }
    }

    // A wall that gives off more heat than it receives still cools.
    const WallCase cool {"seb_inert_NASA9_ChemNonEq1T", 1000., 100., 900., 1.};
    const WallResult r = solveFrom(cool, cool.wallT);
    CHECK(r.converged);
    CHECK(r.residual < 1.e-7);
    CHECK(r.T(0) < 200.);
    CHECK(r.T(0) > 100.);
}

TEST_CASE("Repeated wall solves warm up a cold wall", "[gsi][step]")
{
    Fixtures directory;
    // A flow solver goes on from the returned state, here with the default limit
    // of five iterations. No call may cool a wall that is still far too cold.
    const double edgeT = 6000., dx = 1.e-4;
    for (double start : {50., 300., 1500.}) {
        INFO("from " << start << " K");
        Mixture mix{MixtureOptions("seb_inert_NASA9_ChemNonEq1T")};
        const int ns = mix.nSpecies();
        mix.equilibrate(edgeT, 1.e4);
        const VectorXd edge = Map<const VectorXd>(mix.X(), ns);
        VectorXd rho(ns);
        mix.densities(rho.data());
        rho *= edgeT/start;
        double T = start;
        for (int call = 0; call < 4; ++call) {
            const double former = T;
            mix.setSurfaceState(rho.data(), &T, 1);
            mix.setDiffusionModel(edge.data(), dx);
            mix.setGasFourierHeatFluxModel(&edgeT, dx);
            mix.solveSurfaceBalance();
            mix.getSurfaceState(rho.data(), &T, 1);
            if (former < 3000.)
                CHECK(T > former);
        }
        mix.setState(rho.data(), &T, 1);
        const double heat = mix.frozenThermalConductivity()*(edgeT - T)/dx;
        CHECK(std::abs(heat/(SB*std::pow(T, 4)) - 1.) < 1.e-6);
    }
}
