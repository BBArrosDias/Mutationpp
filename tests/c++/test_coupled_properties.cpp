#include "mutation++.h"
#include "Configuration.h"
#include <catch.hpp>
#include <cmath>
#include <map>
#include <vector>

using namespace Mutation;

namespace {

using Vector = std::vector<double>;

struct WallFixtures {
    std::string previous = GlobalOptions::workingDirectory();
    WallFixtures() { GlobalOptions::workingDirectory(TEST_DATA_FOLDER); }
    ~WallFixtures() { GlobalOptions::workingDirectory(previous); }
};

} // namespace

TEST_CASE("Binary diffusion scales with pressure across repeated and dilute states",
          "[transport]")
{
    MixtureOptions options;
    options.setStateModel("ChemNonEq1T");
    options.setThermodynamicDatabase("RRHO");
    options.setSpeciesDescriptor("N2 O2");
    Mixture air(options);
    options.setSpeciesDescriptor("O2 N2");
    Mixture reversed(options);
    REQUIRE(air.speciesIndex("N2") != reversed.speciesIndex("N2"));

    struct Result { double mu, lambda, speed; };
    auto sample = [](Mixture& m, double p, double T, double oxygen) {
        const int n = m.speciesIndex("N2"), o = m.speciesIndex("O2");
        double y[2], grad[2], v[2], field;
        y[o] = oxygen;
        y[n] = 1. - oxygen;
        const double pt[] = {p, T}; // Pa, K and mass fractions
        m.setState(y, pt, 2);
        const double mu = m.viscosity(), lambda = m.frozenThermalConductivity();
        REQUIRE(std::isfinite(mu));
        REQUIRE(mu > 0.);
        REQUIRE(std::isfinite(lambda));
        REQUIRE(lambda > 0.);

        // Binary Stefan-Maxwell gives V_N2 - V_O2 = D12 * grad(X_O2)/(X_N2 X_O2).
        grad[o] = m.X()[n] * m.X()[o]; // 1/m
        grad[n] = -grad[o];
        m.stefanMaxwell(grad, v, field);
        REQUIRE(field == 0.);
        REQUIRE(std::isfinite(v[n] - v[o]));
        REQUIRE(v[n] > v[o]);
        CHECK(std::abs(y[n]*v[n] + y[o]*v[o]) <= 1.e-12 * (v[n] - v[o]));
        return Result{mu, lambda, v[n] - v[o]};
    };

    const auto a = sample(air, 101325., 1000., 0.23);
    const auto b = sample(air, 20000., 3000., 0.6);
    CHECK(b.mu > a.mu);
    const auto again = sample(air, 101325., 1000., 0.23);
    const auto fresh = sample(reversed, 101325., 1000., 0.23);
    for (const auto& r : {again, fresh}) {
        CHECK(std::abs(r.mu - a.mu) <= 1.e-12 * a.mu);
        CHECK(std::abs(r.lambda - a.lambda) <= 1.e-12 * a.lambda);
        CHECK(std::abs(r.speed - a.speed) <= 1.e-12 * a.speed);
    }
    const auto dilute = sample(air, 101325., 1000., 1.e-7);
    const auto low = sample(air, 50662.5, 1000., 0.23);
    // Allow for the mole fraction floor and poorer conditioning at trace levels.
    CHECK(std::abs(dilute.speed - a.speed) <= 1.e-7 * a.speed);
    CHECK(std::abs(low.speed - 2.*a.speed) <= 2.e-12 * a.speed);
}

TEST_CASE("Park air density Jacobian matches fixed temperature source differences",
          "[kinetics]")
{
    MixtureOptions options("air_5");
    options.setStateModel("ChemNonEq1T");
    Mixture mix(options);
    REQUIRE(mix.nSpecies() == 5);
    REQUIRE(mix.nReactions() == 5);

    // N, O, NO, N2, O2 in kg/m^3. Pressure varies with partial density.
    const Vector rho = {0.003, 0.005, 0.004, 0.025, 0.008};
    const double T = 6000.; // K
    const int n = mix.nSpecies();
    Vector jac(n*n), plus(n), minus(n), previous(n);
    mix.setState(rho.data(), &T, 1);
    mix.jacobianRho(jac.data());

    for (int j = 0; j < n; ++j) {
        Vector trial = rho;
        for (double fraction : {0.01, 0.005, 0.0025}) {
            const double h = fraction * rho[j];
            trial[j] = rho[j] + h;
            mix.setState(trial.data(), &T, 1);
            mix.netProductionRates(plus.data());
            trial[j] = rho[j] - h;
            mix.setState(trial.data(), &T, 1);
            mix.netProductionRates(minus.data());

            for (int i = 0; i < n; ++i) {
                INFO("source " << i << ", density " << j << ", step " << h);
                const double slope = (plus[i] - minus[i]) / (2*h);
                REQUIRE(std::isfinite(slope));
                // Third-body recombination is cubic at fixed T. Cancel the h² term.
                if (fraction < 0.01) {
                    const double expected = (4*slope - previous[i])/3;
                    REQUIRE(std::isfinite(jac[i*n+j]));
                    CHECK(std::abs(jac[i*n+j] - expected) <=
                          1.e-5 + 2.e-8*std::abs(expected)); // 1/s
                }
                previous[i] = slope;
            }
        }
    }
}

TEST_CASE("Catalytic wall reports iteration exhaustion and recovers after reset",
          "[gsi]")
{
    WallFixtures directory;
    Mixture mix("smb_air5_RRHO_ChemNonEq1T");
    Mixture fresh("smb_air5_RRHO_ChemNonEq1T");
    const int n = mix.nSpecies();
    mix.equilibrate(3000., 100.); // K, Pa
    const Vector edge(mix.X(), mix.X() + n);
    Vector initial(n), recovered(n), reference(n);
    mix.densities(initial.data()); // kg/m^3
    const double wallT = 1800.; // K

    auto solve = [&](Mixture& gas, int iterations) {
        gas.setSurfaceState(initial.data(), &wallT, 1);
        gas.setDiffusionModel(edge.data(), 1.e-3); // m
        gas.setIterationsSurfaceBalance(iterations);
        return gas.solveSurfaceBalance();
    };

    REQUIRE_FALSE(solve(mix, 1));
    REQUIRE(solve(mix, 100));
    REQUIRE(solve(fresh, 100));
    double recoveredT, referenceT;
    mix.getSurfaceState(recovered.data(), &recoveredT, 1);
    fresh.getSurfaceState(reference.data(), &referenceT, 1);
    CHECK(recoveredT == wallT);
    CHECK(referenceT == wallT);
    for (int i = 0; i < n; ++i) {
        INFO("wall species " << i);
        REQUIRE(std::isfinite(recovered[i]));
        REQUIRE(std::isfinite(reference[i]));
        CHECK(recovered[i] >= 0.);
        CHECK(std::abs(recovered[i] - reference[i]) <=
              1.e-16 + 1.e-10*std::abs(reference[i]));
    }
}

TEST_CASE("Multiple condensed phases preserve elements and phase order invariance",
          "[equilibrium]")
{
    // NASA-9 at 1600 K and one atmosphere. N2 provides a persistent gas phase.
    const std::string gases = "C O Si CO CO2 O2 SiO SiO2 N2 ";
    const std::string solids[] = {"C(gr) SiC(b) SiO2(b-crt)", "SiO2(b-crt) SiC(b) C(gr)"};
    std::map<std::string, double> reference;
    for (const auto& order : solids) {
        INFO(order);
        Thermodynamics::Thermodynamics gas(gases + order, "NASA-9", "ChemNonEq1T");
        REQUIRE(gas.nCondensed() == 3);
        Vector z(gas.nElements()), x(gas.nSpecies());
        z.at(gas.elementIndex("C")) = 1./6;
        z.at(gas.elementIndex("O")) = 2./6;
        z.at(gas.elementIndex("Si")) = 1./6;
        z.at(gas.elementIndex("N")) = 2./6;
        const auto stats = gas.equilibriumComposition(
            1600., 101325., z.data(), x.data(), Thermodynamics::GLOBAL);
        REQUIRE(stats.first >= 0);
        REQUIRE(stats.second >= 0);
        double total = 0.;
        for (double value : x) {
            REQUIRE(std::isfinite(value));
            REQUIRE(value >= 0.);
            total += value;
        }
        CHECK(std::abs(total - 1.) < 1.e-12);
        // Count atoms explicitly, including the active solids.
        auto fraction = [&](const char* name) { return x.at(gas.speciesIndex(name)); };
        // Pure solids have unit activity. Absent solids must not lower G.
        Vector g(x.size()), lambda(z.size());
        gas.speciesGOverRT(1600., 101325., g.data());
        gas.elementPotentials(lambda.data());
        for (int j = gas.nGas(); j < gas.nSpecies(); ++j) {
            INFO(gas.speciesName(j));
            double affinity = g[j];
            for (int k = 0; k < gas.nElements(); ++k)
                affinity -= gas.elementMatrix()(j,k)*lambda[k];
            REQUIRE(std::isfinite(affinity));
            CHECK(affinity >= -1.e-8);
            if (x[j] > 1.e-10)
                CHECK(std::abs(affinity) < 1.e-8);
        }
        REQUIRE(fraction("C(gr)") > 1.e-6);
        REQUIRE(fraction("SiC(b)") > 1.e-6);
        REQUIRE(fraction("SiO2(b-crt)") > 1.e-6);
        const double c = fraction("C") + fraction("CO") + fraction("CO2")
                       + fraction("C(gr)") + fraction("SiC(b)");
        const double si = fraction("Si") + fraction("SiO") + fraction("SiO2")
                        + fraction("SiC(b)") + fraction("SiO2(b-crt)");
        const double o = fraction("O") + 2*fraction("O2") + fraction("CO")
                       + 2*fraction("CO2") + fraction("SiO") + 2*fraction("SiO2")
                       + 2*fraction("SiO2(b-crt)");
        // Absolute margins allow for the 1e-12 solver residual and normalization.
        CHECK(std::abs(c - si) < 1.e-10);
        CHECK(std::abs(o - 2*c) < 1.e-10);
        CHECK(std::abs(fraction("N2") - c) < 1.e-10);
        for (int i = 0; i < gas.nSpecies(); ++i) {
            const auto name = gas.speciesName(i);
            INFO(name);
            if (order == solids[0])
                reference[name] = x[i];
            else
                CHECK(std::abs(x[i] - reference.at(name)) < 1.e-10);
        }
    }
}

TEST_CASE("Invalid transport algorithms preserve active models", "[transport][exceptions]")
{
    MixtureOptions options;
    options.setSpeciesDescriptor("N2 O2");
    MixtureOptions invalid(options);
    invalid.setThermalConductivityAlgorithm("missing");
    REQUIRE_THROWS_AS((void)Mixture(invalid), InvalidInputError);

    Mixture mix(options);
    const double y[] = {0.77, 0.23}, pt[] = {101325., 1000.};
    mix.setState(y, pt, 2);
    const double mu = mix.viscosity(), k = mix.heavyThermalConductivity();
    const Eigen::MatrixXd d = mix.diffusionMatrix();
    REQUIRE(std::isfinite(mu));
    REQUIRE(std::isfinite(k));
    REQUIRE(d.allFinite());

    REQUIRE_THROWS_AS(mix.setViscosityAlgo("missing"), InvalidInputError);
    CHECK(mix.viscosity() == mu);
    mix.setViscosityAlgo(options.getViscosityAlgorithm());
    CHECK(mix.viscosity() == mu);

    REQUIRE_THROWS_AS(mix.setThermalConductivityAlgo("missing"), InvalidInputError);
    CHECK(mix.heavyThermalConductivity() == k);
    mix.setThermalConductivityAlgo(options.getThermalConductivityAlgorithm());
    CHECK(mix.heavyThermalConductivity() == k);

    REQUIRE_THROWS_AS(mix.setDiffusionMatrixAlgo("missing"), InvalidInputError);
    CHECK(mix.diffusionMatrix().isApprox(d, 1.e-12));
    mix.setDiffusionMatrixAlgo("Ramshaw");
    CHECK(mix.diffusionMatrix().isApprox(d, 1.e-12));
}

TEST_CASE("Unknown state model fails during construction", "[thermo][exceptions]")
{
    REQUIRE_THROWS_AS(Thermodynamics::Thermodynamics("N2 O2", "RRHO", "missing"),
                      InvalidInputError);
}

TEST_CASE("Condensed phase redistribution and failed trial recovery", "[equilibrium]")
{
    Thermodynamics::Thermodynamics gas(
        "C O Si CO CO2 O2 SiO SiO2 C(gr) SiC(b) SiO2(b-crt)", "NASA-9", "ChemNonEq1T");
    Eigen::VectorXd z = Eigen::VectorXd::Ones(gas.nElements());
    z[gas.elementIndex("C")] = 2.;
    z /= z.sum();
    const double T = 1900., P = 1000.; // K and Pa
    gas.equilibrate(T, P, z.data());
    const Eigen::VectorXd x = Eigen::Map<const Eigen::VectorXd>(gas.X(), gas.nSpecies());
    REQUIRE(x.allFinite());
    REQUIRE(x.minCoeff() >= 0.);
    CHECK(std::abs(x.sum()-1.) < 1.e-12);
    Eigen::VectorXd atoms = gas.elementMatrix().transpose()*x;
    CHECK((atoms/atoms.sum()-z).cwiseAbs().maxCoeff() < 1.e-10);

    // SiO2(s) + 3 C(gr) -> SiC(s) + 2 CO(g). Only the reverse
    // direction is feasible when silica is absent, so delta G <= 0.
    Eigen::VectorXd g(x.size());
    gas.speciesGOverRT(T, P, g.data());
    const int co = gas.speciesIndex("CO"), c = gas.speciesIndex("C(gr)");
    const int sic = gas.speciesIndex("SiC(b)"), silica = gas.speciesIndex("SiO2(b-crt)");
    REQUIRE(x[c] > 0.);
    REQUIRE(x[sic] > 0.);
    REQUIRE(x[silica] == 0.);
    const double yCO = x[co]/x.head(gas.nGas()).sum();
    const double delta = g[sic]+2.*(g[co]+std::log(yCO))-3.*g[c]-g[silica];
    REQUIRE(std::isfinite(delta));
    CHECK(delta <= 1.e-8);

    // Pure graphite, SiC and silica each have equal amounts from
    // C:O:Si = 1:1:1. There is no gas composition for IN_PHASE.
    Eigen::VectorXd equal = Eigen::VectorXd::Constant(z.size(), 1./3.);
    Eigen::VectorXd trial(x.size());
    const auto status = gas.equilibriumComposition(1300., 101325., equal.data(), trial.data());
    REQUIRE(status.first >= 0);
    REQUIRE(trial.allFinite());
    CHECK(trial.head(gas.nGas()).isZero(0.));
    for (int j : {c,sic,silica})
        CHECK(std::abs(trial[j]-1./3.) < 1.e-11);
    const auto failed = gas.equilibriumComposition(
        1300., 101325., equal.data(), trial.data(), Thermodynamics::IN_PHASE);
    CHECK(failed.first == -1);
    CHECK(failed.second == -1);
    CHECK(trial.isZero(0.));
    gas.equilibrate(T, P, z.data());
    CHECK(Eigen::Map<const Eigen::VectorXd>(gas.X(), x.size()).isApprox(x, 1.e-10));
}

TEST_CASE("Empty elemental input leaves the gas state intact", "[equilibrium]")
{
    Thermodynamics::Thermodynamics gas("N2 O2", "RRHO", "ChemNonEq1T");
    double z[] = {0.8, 0.2};
    gas.equilibrate(1200., 101325., z);
    const double x[] = {gas.X()[0], gas.X()[1]};
    double empty[] = {0., 0.};
    REQUIRE_THROWS_AS(gas.equilibrate(900., 1000., empty), Error);
    CHECK(gas.T() == 1200.);
    CHECK(gas.P() == 101325.);
    CHECK(gas.X()[0] == x[0]);
    CHECK(gas.X()[1] == x[1]);
    REQUIRE_NOTHROW(gas.equilibrate(1200., 101325., z));
}
