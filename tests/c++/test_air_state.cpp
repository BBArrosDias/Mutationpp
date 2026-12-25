#include "mutation++.h"
#include "Configuration.h"
#include "StateModel.h"
#include <catch.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

using namespace Mutation;

namespace {

struct FixtureDirectory {
    std::string previous = GlobalOptions::workingDirectory();
    FixtureDirectory() { GlobalOptions::workingDirectory(TEST_DATA_FOLDER); }
    ~FixtureDirectory() { GlobalOptions::workingDirectory(previous); }
};

using Values = std::vector<double>;

void checkClose(double actual, double expected, double absolute, double relative)
{
    INFO("actual = " << actual << ", expected = " << expected);
    REQUIRE(std::isfinite(actual));
    REQUIRE(std::isfinite(expected));
    CHECK(std::abs(actual - expected) <= absolute + relative * std::abs(expected));
}

Values neutralAir(const Mixture& mix, double trace = 0.0)
{
    Values x(mix.nSpecies(), 0.0);
    x.at(mix.speciesIndex("N2")) = 0.79 - trace;
    x.at(mix.speciesIndex("O2")) = 0.21;
    x.at(mix.speciesIndex("NO")) = trace;
    return x;
}

Values massFractions(const Mixture& mix, const Values& x)
{
    Values y(x.size());
    double total = 0.0;
    for (int i = 0; i < mix.nSpecies(); ++i) {
        y[i] = x[i] * mix.speciesMw(i);
        total += y[i];
    }
    for (double& value : y)
        value /= total;
    return y;
}

// Norms alone can hide a lost trace constituent.
void checkFractions(const double* actual, const Values& expected)
{
    double sum = 0.0;
    for (size_t i = 0; i < expected.size(); ++i) {
        INFO("component " << i);
        checkClose(actual[i], expected[i], 0.0, 1.e-12);
        sum += actual[i];
    }
    checkClose(sum, 1.0, 32 * std::numeric_limits<double>::epsilon(), 0.0);
}

// Gives access to the temperature solver for manufactured energies.
struct Probe : Mutation::Thermodynamics::StateModel {
    explicit Probe(const Mixture& air) : StateModel(air, 1, air.nSpecies()) {
        mp_X[0] = 1.;
    }
    void setState(const double*, const double*, int) override {}
    using StateModel::getTFromRhoE;
};

} // namespace

TEST_CASE("Air conversions preserve each species and elemental abundance",
          "[state][thermodynamics]")
{
    FixtureDirectory directory;
    Mixture mix("air5_RRHO_ChemNonEq1T");
    using namespace Mutation::Thermodynamics;

    for (double trace : {0.0, 1.e-10}) {
        INFO("NO mole fraction " << trace);
        const Values x = neutralAir(mix, trace);
        const Values y = massFractions(mix, x);
        Values converted(x.size()), restored(x.size());
        mix.convert<X_TO_Y>(x.data(), converted.data());
        checkFractions(converted.data(), y);
        mix.convert<Y_TO_X>(converted.data(), restored.data());
        checkFractions(restored.data(), x);

        restored = y;
        mix.convert<Y_TO_X>(restored.data(), restored.data());
        checkFractions(restored.data(), x);
        mix.convert<X_TO_Y>(restored.data(), restored.data());
        checkFractions(restored.data(), y);

        // All molecules here are diatomic. NO contributes half to each element.
        Values xe(mix.nElements()), ye(mix.nElements());
        Values expectedX(mix.nElements()), expectedY(mix.nElements());
        expectedX.at(mix.elementIndex("N")) = 0.79 - trace / 2;
        expectedX.at(mix.elementIndex("O")) = 0.21 + trace / 2;
        double mean = 0.0;
        for (int i = 0; i < mix.nElements(); ++i) {
            expectedY[i] = expectedX[i] * mix.atomicMass(i);
            mean += expectedY[i];
        }
        for (double& value : expectedY)
            value /= mean;
        mix.convert<Y_TO_YE>(y.data(), ye.data());
        mix.convert<YE_TO_XE>(ye.data(), xe.data());
        checkFractions(ye.data(), expectedY);
        checkFractions(xe.data(), expectedX);
    }
}

TEST_CASE("Repeated air states agree with a fresh mixture after interleaved updates",
          "[state][thermodynamics]")
{
    FixtureDirectory directory;
    Mixture plasma("air11_RRHO_ChemNonEq1T");
    plasma.equilibrate(9000., 101325.);
    const Values ions(plasma.X(), plasma.X() + plasma.nSpecies());
    const double hotH = plasma.mixtureHMass();

    Mixture air("air5_RRHO_ChemNonEq1T");
    Mixture fresh("air5_RRHO_ChemNonEq1T");
    const Values x = neutralAir(air);
    const Values y = massFractions(air, x);
    const double cold[] = {101325., 300.}; // Pa, K
    fresh.setState(y.data(), cold, 2);
    auto checkCold = [&]() {
        air.setState(y.data(), cold, 2);
        checkFractions(air.X(), x);
        checkFractions(air.Y(), y);
        CHECK(air.T() == cold[1]);
        checkClose(air.P(), cold[0], 0., 1.e-12);
        checkClose(air.density(), fresh.density(), 0., 1.e-12);
        checkClose(air.mixtureHMass(), fresh.mixtureHMass(), 1.e-8, 1.e-12);
        checkClose(air.mixtureFrozenCpMass(), fresh.mixtureFrozenCpMass(), 0., 1.e-12);
    };
    checkCold();
    checkCold();
    const double low[] = {cold[0] / 2, cold[1]};
    air.setState(y.data(), low, 2);
    checkClose(air.density(), fresh.density() / 2, 0., 1.e-12);

    air.equilibrate(5000., 10000.);
    const Values dissociated(air.Y(), air.Y() + air.nSpecies());
    REQUIRE(dissociated.at(air.speciesIndex("O")) > 0.);
    const double hot[] = {10000., 5000.};
    air.setState(dissociated.data(), hot, 2);
    REQUIRE(air.T() == hot[1]);
    REQUIRE(air.mixtureHMass() > fresh.mixtureHMass());
    checkCold();
    checkFractions(plasma.X(), ions);
    checkClose(plasma.mixtureHMass(), hotH, 0., 1.e-12);
    CHECK_THROWS_AS(fresh.setState(y.data(), cold, 99), InvalidInputError);
}

TEST_CASE("Energy inversion recovers every temperature from a displaced state",
          "[state][thermodynamics]")
{
    FixtureDirectory directory;
    auto recover = [](Mixture& mix, const Values& y, const Values& pt) {
        const int modes = mix.nEnergyEqns();
        REQUIRE(pt.size() == modes + 1);
        mix.setState(y.data(), pt.data(), 2);
        Values rhoi(mix.nSpecies()), energy(modes), displaced(modes);
        mix.densities(rhoi.data()); // kg/m^3
        mix.mixtureEnergies(energy.data());
        for (int k = 0; k < modes; ++k) {
            energy[k] *= mix.density(); // J/m^3
            displaced[k] = pt[k+1] * (k == 0 ? 1.1 : 0.9);
        }
        double pressure = 0.;
        for (int i = 0; i < mix.nSpecies(); ++i) {
            const double T = (i == mix.speciesIndex("e-")) ? pt.back() : pt[1];
            pressure += RU * T * rhoi[i] / mix.speciesMw(i);
        }
        checkClose(pressure, pt[0], 0., 1.e-12);
        mix.setState(rhoi.data(), displaced.data(), 1);
        Values recovered(modes), result(modes);
        mix.getTemperatures(recovered.data());
        for (int k = 0; k < modes; ++k)
            REQUIRE(recovered[k] == displaced[k]);
        mix.setState(rhoi.data(), energy.data(), 0);
        mix.getTemperatures(recovered.data());
        mix.mixtureEnergies(result.data());
        for (int k = 0; k < modes; ++k) {
            INFO("mode " << k << " at " << pt[k+1] << " K");
            // Allow conditioning of mode Cv and the 1e-12 total-energy stop.
            checkClose(recovered[k], pt[k+1], 1.e-7, 1.e-10);
            checkClose(result[k] * mix.density(), energy[k], 1.e-7, 1.e-10);
        }
        checkClose(mix.P(), pressure, 0., 1.e-10);
    };

    SECTION("Ionized air with separate T and Tv") {
        Mixture mix("air11_RRHO_ChemNonEqTTv");
        mix.equilibrate(9000., 101325.);
        const Values y(mix.Y(), mix.Y() + mix.nSpecies());
        REQUIRE(y.at(mix.speciesIndex("e-")) > 0.);
        recover(mix, y, {101325., 9000., 6000.});
    }
    SECTION("Neutral air") {
        Mixture mix("air5_RRHO_ChemNonEq1T");
        recover(mix, massFractions(mix, neutralAir(mix)), {101325., 300.});
        mix.equilibrate(5000., 101325.);
        const Values y(mix.Y(), mix.Y() + mix.nSpecies());
        recover(mix, y, {101325., 5000.});
    }
}

TEST_CASE("Frozen heat capacity matches enthalpy slopes at fixed composition",
          "[state][thermodynamics]")
{
    FixtureDirectory directory;
    MixtureOptions opts;
    opts.setSpeciesDescriptor("Ar");
    opts.setThermodynamicDatabase("RRHO");
    opts.setStateModel("ChemNonEq1T");
    Mixture argon(opts);
    const double pure = 1.;
    const double cold[] = {101325., 300.};
    argon.setState(&pure, cold, 2);
    // At 300 K the first Ar excitation (93144.1 cm^-1) is negligible.
    checkClose(argon.mixtureFrozenCpMole(), 2.5 * RU, 0., 1.e-12);

    auto checkSlope = [](Mixture& air, double T, double rtol) {
        INFO("T = " << T << ", rtol = " << rtol);
        const Values y = massFractions(air, neutralAir(air));
        auto enthalpy = [&](double temperature) {
            const double pt[] = {101325., temperature};
            air.setState(y.data(), pt, 2);
            return air.mixtureHMass(); // J/kg
        };
        enthalpy(T);
        const double cp = air.mixtureFrozenCpMass(); // J/(kg K)
        REQUIRE(std::isfinite(cp));
        REQUIRE(cp > 0.);
        double bestPair = std::numeric_limits<double>::infinity();
        double previous = bestPair;
        for (double scale : {1.e-3, 1.e-4, 1.e-5, 1.e-6}) {
            const double step = T * scale;
            const double plus = enthalpy(T + step);
            const double minus = enthalpy(T - step);
            const double slope = (plus - minus) / (2 * step);
            REQUIRE(std::isfinite(slope));
            // Both members of at least one adjacent pair must agree.
            const double error = std::abs(slope - cp);
            bestPair = std::min(bestPair, std::max(previous, error));
            previous = error;
        }
        INFO("Cp = " << cp << ", best adjacent absolute error = " << bestPair);
        CHECK(bestPair <= 1.e-6 + rtol * cp);
    };

    SECTION("NASA-9 polynomial derivative within each interval") {
        Mixture air("air5_NASA-9_ChemNonEq1T");
        checkSlope(air, 300., 1.e-7);
        checkSlope(air, 5000., 1.e-7);
    }
    SECTION("RRHO with tabulated electronic contributions") {
        Mixture air("air5_RRHO_ChemNonEq1T");
        checkSlope(air, 300., 1.e-7);
        // Characterization only at 5000 K. Interpolated electronic moments
        // give a 3.01e-5 relative slope discrepancy on 40267651.
        checkSlope(air, 5000., 5.e-5);
    }
}

TEST_CASE("1T energy recovery clips below 50 K and rejects invalid inputs",
          "[thermo][air11]")
{
    MixtureOptions opts("air_11");
    opts.setStateModel("ChemNonEq1T");
    Mixture air(opts);
    Values rho(air.nSpecies(), 0.);
    rho[air.speciesIndex("N2")] = .0077;
    rho[air.speciesIndex("O2")] = .0023;
    auto energy = [&](double T) {
        air.setState(rho.data(), &T, 1);
        return air.density()*air.mixtureEnergyMass();
    };
    const double floor = energy(50.);
    const double floorPressure = air.P();
    const double hot = energy(9000.);
    air.equilibrate(7000., 12000.);
    const double T = air.T(), p = air.P();
    const Values x(air.X(), air.X()+air.nSpecies());
    const Values y(air.Y(), air.Y()+air.nSpecies());
    const double nan = std::numeric_limits<double>::quiet_NaN();
    try {
        air.setState(rho.data(), &nan, 0);
        FAIL("accepted a nonfinite energy");
    } catch (const Error& e) {
        const std::string message(e.what());
        for (const char* key : {"rhoE", "T_initial", "residual", "N2=", "e-="})
            CHECK(message.find(key) != std::string::npos);
    }
    Values bad(rho.size(), 0.);
    REQUIRE_THROWS_AS(air.setState(bad.data(), &hot, 0), Error);
    bad = rho;
    bad[0] = -1.e-20;
    REQUIRE_THROWS_AS(air.setState(bad.data(), &hot, 0), Error);
    CHECK(air.T() == T);
    CHECK(air.P() == p);
    for (int j = 0; j < air.nSpecies(); ++j) {
        CHECK(air.X()[j] == x[j]);
        CHECK(air.Y()[j] == y[j]);
    }
    using Update = Mixture::StateUpdate;
    for (double deficit : {1000., 1.5e6}) {
        const double target = floor-deficit; // J/m³
        REQUIRE(air.setStateWithStatus(rho.data(), &target, 0) == Update::Clipped);
        CHECK(air.T() == 50.);
        checkClose(air.P(), floorPressure, 1.e-10, 1.e-12);
        checkClose(air.density()*air.mixtureEnergyMass(), floor, 1.e-8, 1.e-12);
        for (int j = 0; j < air.nSpecies(); ++j)
            checkClose(air.density()*air.Y()[j], rho[j], 1.e-16, 1.e-12);
    }
    REQUIRE(air.setStateWithStatus(rho.data(), &floor, 0) == Update::Accepted);
    checkClose(air.T(), 50., 1.e-8, 0.);
    REQUIRE(air.setStateWithStatus(rho.data(), &hot, 0) == Update::Accepted);
    checkClose(air.T(), 9000., 1.e-7, 0.);
}

TEST_CASE("Temperature inversion safeguards an overshooting Newton step",
          "[thermo][air11]")
{
    // A manufactured monotone energy with its exact derivative. Newton
    // overshoots below 50 K from 500 K, then above 500 K from 50 K.
    Mixture air("air_11");
    Probe probe(air);
    Values work(air.nSpecies(), 0.);
    auto h = [](double T, double* v) {
        v[0] = (2.+std::atan((T-250.)/10.))/T;
    };
    auto cp = [](double T, double* v) {
        const double x = (T-250.)/10.;
        v[0] = .1/(1.+x*x);
    };
    double T = 500.;
    REQUIRE(probe.getTFromRhoE(cp, h, 2.*RU, T, work.data()));
    checkClose(T, 250., 1.e-9, 0.);
    T = 500.;
    CHECK_FALSE(probe.getTFromRhoE(cp, h, 2.*RU, T, work.data(), 0., 1.e-12, 1.e-12, 1));
    auto invalid = [](double, double* v) {
        v[0] = std::numeric_limits<double>::quiet_NaN();
    };
    CHECK_FALSE(probe.getTFromRhoE(cp, invalid, 2.*RU, T, work.data()));
}

TEST_CASE("Temperature inversion leaves a Newton cycle around a heat capacity peak",
          "[state][thermodynamics]")
{
    // E/R = T + 5000 atan((T-10000)/1050). From most starts Newton alternates
    // between two points around the solution and approaches it too slowly.
    Mixture air("air_11");
    Probe probe(air);
    Values work(air.nSpecies(), 0.);
    auto h = [](double T, double* v) {
        v[0] = (T + 5000.*std::atan((T-10000.)/1050.))/T;
    };
    auto cp = [](double T, double* v) {
        const double x = (T-10000.)/1050.;
        v[0] = 1. + 5000./1050./(1.+x*x);
    };
    for (double start : {50., 100., 1000., 5000., 8000., 15000., 30000.}) {
        INFO("start " << start << " K");
        double T = start;
        CHECK(probe.getTFromRhoE(cp, h, 10000.*RU, T, work.data()));
        checkClose(T, 10000., 1.e-7, 0.);
    }
}

TEST_CASE("1T recovery passes the heat capacity peak of hot nitrogen",
          "[state][thermodynamics]")
{
    // Electronic excitation gives this gas a heat capacity peak near 27,000 K.
    MixtureOptions opts;
    opts.setSpeciesDescriptor("N2 N");
    opts.setStateModel("ChemNonEq1T");
    opts.setThermodynamicDatabase("RRHO");
    Mixture mix(opts);
    const int molecule = mix.speciesIndex("N2"), atom = mix.speciesIndex("N");
    Values rho(mix.nSpecies());
    for (double x : {.02, .1}) {
        rho[molecule] = .05*x*mix.speciesMw(molecule); // kg/m^3
        rho[atom] = .05*(1.-x)*mix.speciesMw(atom);
        for (double T = 24000.; T <= 32000.; T += 250.) {
            mix.setState(rho.data(), &T, 1);
            const double energy = mix.density()*mix.mixtureEnergyMass();
            for (double start : {50., 300., 1000., 1500., 2000., 40000.}) {
                INFO("N2 mole fraction " << x << ", T " << T << " K from " << start);
                mix.setState(rho.data(), &start, 1);
                REQUIRE(mix.setStateWithStatus(rho.data(), &energy, 0)
                        == Mixture::StateUpdate::Accepted);
                checkClose(mix.T(), T, 0., 1.e-9);
            }
        }
    }
}

TEST_CASE("Shocked air above the end of the NASA-9 fits agrees with summed levels",
          "[state][air11][nasa9]")
{
    MixtureOptions options("air_11");
    options.setStateModel("ChemNonEq1T");
    options.setThermodynamicDatabase("NASA-9");
    Mixture fits(options);
    options.setThermodynamicDatabase("RRHO-Direct");
    Mixture levels(options);
    const int n = fits.nSpecies();

    // Partly dissociated and ionized gas behind a shock at 8174 Pa
    const std::pair<const char*, double> shock[] = {
        {"e-", 7.1304e-2}, {"N+", 5.90e-2}, {"O+", 1.14e-2}, {"NO+", 1.60e-4},
        {"N2+", 5.77e-4}, {"O2+", 1.67e-4}, {"N", 2.62e-1}, {"O", 8.14e-2},
        {"NO", 6.57e-4}, {"N2", 4.13e-1}, {"O2", 1.01e-1}};

    for (double T : {22000., 25000., 28000., 33000., 40000., 50000.}) {
        INFO("T = " << T);
        Values rho(n);
        for (const auto& x : shock) {
            const int i = fits.speciesIndex(x.first);
            REQUIRE(i == levels.speciesIndex(x.first));
            rho.at(i) = 8174.*x.second*fits.speciesMw(i)/(RU*T);
        }
        fits.setState(rho.data(), &T, 1);
        levels.setState(rho.data(), &T, 1);

        // The databases differ by up to 26% and 13% here
        CHECK(fits.mixtureFrozenCpMass() ==
            Approx(levels.mixtureFrozenCpMass()).epsilon(0.30));
        CHECK(fits.frozenThermalConductivity() ==
            Approx(levels.frozenThermalConductivity()).epsilon(0.15));

        const double energy = fits.density()*fits.mixtureEnergyMass();
        for (double start : {300., 19000., 45000.}) {
            INFO("start = " << start);
            fits.setState(rho.data(), &start, 1);
            REQUIRE_NOTHROW(fits.setState(rho.data(), &energy, 0));
            checkClose(fits.T(), T, 0., 1.e-9);
        }
    }
}

TEST_CASE("1T recovery with NASA-9 does not depend on a far hotter earlier state",
          "[state][nasa9]")
{
    MixtureOptions options("air_5");
    options.setStateModel("ChemNonEq1T");
    options.setThermodynamicDatabase("NASA-9");
    Mixture mix(options);
    for (const char* name : {"NO", "O2", "N2", "O", "N"}) {
        Values rho(mix.nSpecies(), 0.);
        rho.at(mix.speciesIndex(name)) = 1.e-3;
        // Away from 1000 K and 6000 K, where the fits meet with tiny jumps
        for (double T : {1500., 5000., 15000., 30000.}) {
            mix.setState(rho.data(), &T, 1);
            const double energy = mix.density()*mix.mixtureEnergyMass();
            for (double start : {25000., 35000., 50000.}) {
                INFO(name << " at " << T << " K from " << start << " K");
                mix.setState(rho.data(), &start, 1);
                CHECK_NOTHROW(mix.setState(rho.data(), &energy, 0));
                checkClose(mix.T(), T, 0., 1.e-9);
            }
        }
    }
}

TEST_CASE("1T recovery with NASA-9 holds for gases whose fits end at 6000 K",
          "[state][nasa9]")
{
    Mutation::Thermodynamics::Thermodynamics gas(
        "N2 O H2O SiO TiO2 MoO3", "NASA-9", "ChemNonEq1T");
    for (const char* name : {"H2O", "SiO", "TiO2", "MoO3"}) {
        Values rho(gas.nSpecies(), 0.);
        rho.at(gas.speciesIndex(name)) = 1.e-3;
        rho.at(gas.speciesIndex("N2")) = 1.e-4;
        for (double T : {1500., 5000., 9000., 15000., 30000.}) {
            gas.setState(rho.data(), &T, 1);
            const double energy = gas.density()*gas.mixtureEnergyMass();
            for (double start : {300., 12000., 20000., 50000.}) {
                INFO(name << " at " << T << " K from " << start << " K");
                gas.setState(rho.data(), &start, 1);
                CHECK_NOTHROW(gas.setState(rho.data(), &energy, 0));
                checkClose(gas.T(), T, 0., 1.e-9);
            }
        }
    }
}

TEST_CASE("1T recovery near zero internal energy scales with mixture density",
          "[thermo][air11]")
{
    MixtureOptions opts("air_11");
    opts.setStateModel("ChemNonEq1T");
    Mixture air(opts);
    Values rho(air.nSpecies(), 0.);
    for (double density : {.01, 1., 10.}) {
        rho[air.speciesIndex("N2")] = .77*density;
        rho[air.speciesIndex("O2")] = .23*density;
        for (double q : {-10., -1., 0., 1., 10.}) {
            INFO("density = " << density << ", energy density = " << q);
            // Independent bisection of the forward energy relation.
            double lo = 300., hi = 600.;
            for (int k = 0; k < 50; ++k) {
                double mid = .5*(lo+hi);
                air.setState(rho.data(), &mid, 1);
                if (density*air.mixtureEnergyMass() < q) lo = mid;
                else hi = mid;
            }
            for (double guess : {50., 6000., 15000.}) {
                air.setState(rho.data(), &guess, 1);
                air.setState(rho.data(), &q, 0);
                checkClose(air.T(), .5*(lo+hi), 1.e-9, 0.);
                checkClose(air.density()*air.mixtureEnergyMass(), q, 1.e-8*density+1.e-11, 0.);
            }
        }
    }
}

TEST_CASE("1T invalid primitive inputs preserve the accepted state",
          "[thermo][air11]")
{
    MixtureOptions opts("air_11");
    opts.setStateModel("ChemNonEq1T");
    Mixture air(opts);
    air.equilibrate(6000., 10000.);
    const int n = air.nSpecies();
    const double T = air.T(), p = air.P();
    const Values x(air.X(), air.X()+n), y(air.Y(), air.Y()+n);
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    Values v(n, 0.);
    const double pt[] = {101325., 300.};
    for (int vars : {1, 2}) {
        v.assign(n, 0.);
        REQUIRE_THROWS_AS(air.setState(v.data(), pt+2-vars, vars), Error);
        v[air.speciesIndex("N2")] = 1.;
        for (double bad : {-1., inf, nan}) {
            v[air.speciesIndex("O2")] = bad;
            REQUIRE_THROWS_AS(air.setState(v.data(), pt+2-vars, vars), Error);
        }
        v[air.speciesIndex("O2")] = 0.;
        for (double bad : {0., -1., inf, nan}) {
            const double trial[] = {bad, 300.};
            REQUIRE_THROWS_AS(air.setState(v.data(), trial, vars), Error);
            const double cold[] = {101325., bad};
            REQUIRE_THROWS_AS(air.setState(v.data(), cold, 2), Error);
        }
        CHECK(air.T() == T);
        CHECK(air.P() == p);
        for (int i = 0; i < n; ++i) {
            CHECK(air.X()[i] == x[i]);
            CHECK(air.Y()[i] == y[i]);
        }
    }
}
