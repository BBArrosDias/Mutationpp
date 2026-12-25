#include "mutation++.h"
#include <catch.hpp>
#include <array>
#include <cmath>
#include <vector>

using namespace Mutation;

TEST_CASE("Two-temperature recovery requires mode-resolved thermodynamics",
          "[thermo][derivatives]")
{
    MixtureOptions opts("air_5");
    opts.setStateModel("ChemNonEqTTv");
    for (const char* db : {"NASA-7", "NASA-9", "NASA-9-New"}) {
        INFO(db);
        opts.setThermodynamicDatabase(db);
        try {
            Mixture mix(opts);
            FAIL_CHECK("Accepted a database without mode energies");
        } catch (const InvalidInputError& error) {
            const std::string message(error.what());
            CHECK(message.find(db) != std::string::npos);
            CHECK(message.find("ChemNonEqTTv") != std::string::npos);
        }
    }
    for (const char* db : {"RRHO", "RRHO-Direct"}) {
        opts.setThermodynamicDatabase(db);
        CHECK(Mixture(opts).nEnergyEqns() == 2);
    }
    opts.setThermodynamicDatabase("NASA-9");
    opts.setStateModel("ChemNonEq1T");
    CHECK(Mixture(opts).nEnergyEqns() == 1);
}

TEST_CASE("Two-temperature energy derivatives resolve both temperature modes",
          "[thermo][derivatives][air11]")
{
    MixtureOptions opts("air_11");
    opts.setThermodynamicDatabase("RRHO-Direct");
    opts.setStateModel("ChemNonEqTTv");
    Mixture mix(opts);
    const int n = mix.nSpecies();
    REQUIRE(mix.nEnergyEqns() == 2);
    // One mol/m³, charge neutral. Hold partial densities fixed in kg/m³.
    std::vector<double> rho(n, 0.), cv(2*n);
    auto add = [&](const char* name, double molarDensity) {
        const int i = mix.speciesIndex(name);
        rho.at(i) = molarDensity*mix.speciesMw(i);
    };
    add("e-", .01);
    add("NO+", .01);
    add("N", .20);
    add("O", .10);
    add("N2", .53);
    add("O2", .15);

    using Pair = std::array<double, 2>;
    auto energies = [&](Pair temperatures) {
        mix.setState(rho.data(), temperatures.data(), 1);
        std::vector<double> e(2*n);
        mix.getEnergiesMass(e.data());
        return e;
    };
    for (Pair t : {Pair{9000., 4000.}, Pair{6000., 12000.}}) {
        INFO("T = " << t[0] << ", Tv = " << t[1]);
        const auto base = energies(t);
        mix.getCvsMass(cv.data());
        Pair energy{}, capacity{};
        for (int j = 0; j < 2; ++j) {
            for (int i = 0; i < n; ++i) {
                energy[j] += rho[i]*base[j*n+i];
                capacity[j] += rho[i]*cv[j*n+i];
            }
            REQUIRE(std::isfinite(capacity[j]));
            REQUIRE(capacity[j] > 0.);
        }

        // The energy rows are total and vibronic. The derivative matrix
        // at fixed composition is [ Cv_h, Cv_v ; 0, Cv_v ] per species.
        for (int j = 0; j < 2; ++j) {
            for (double fraction : {1.e-4, 1.e-5}) {
                const double h = t[j]*fraction;
                Pair hi = t, lo = t;
                hi[j] += h;
                lo[j] -= h;
                const auto plus = energies(hi);
                const auto minus = energies(lo);
                for (int row = 0; row < 2; ++row) {
                    for (int i = 0; i < n; ++i) {
                        INFO(mix.speciesName(i) << ", row " << row << ", column " << j);
                        const int k = row*n+i;
                        const double slope = (plus[k]-minus[k])/(2*h);
                        const double expected = row > j ? 0. : cv[j*n+i];
                        REQUIRE(std::isfinite(slope));
                        REQUIRE(std::isfinite(expected));
                        // Molar scaling bounds cancellation for light electrons
                        // and large formation offsets, including zero slopes.
                        CHECK(std::abs(slope-expected)*mix.speciesMw(i)/RU
                              <= 2.e-8 + 1.e-7*std::abs(expected)*mix.speciesMw(i)/RU);
                    }
                }
            }
        }

        // Perturb one energy density at a time (J/m³). Keep the other fixed.
        for (int j = 0; j < 2; ++j) {
            for (double fraction : {1.e-4, 1.e-5}) {
                const double h = fraction*capacity[j]*t[j];
                auto recover = [&](double delta) {
                    Pair target = energy;
                    target[j] += delta;
                    mix.setState(rho.data(), t.data(), 1);
                    mix.setState(rho.data(), target.data(), 0);
                    return Pair{mix.T(), mix.Tv()};
                };
                const Pair hi = recover(h), lo = recover(-h);
                for (int row = 0; row < 2; ++row) {
                    const double scaled = capacity[row]*(hi[row]-lo[row])/(2*h);
                    const double expected = row == j ? 1. : (row == 0 ? -1. : 0.);
                    INFO("inverse row " << row << ", column " << j << ", step " << h);
                    REQUIRE(std::isfinite(scaled));
                    CHECK(std::abs(scaled-expected) < 1.e-6);
                }
            }
        }
    }
}

TEST_CASE("Frozen vibration has no heat capacity however cold it is",
          "[thermo][derivatives]")
{
    for (const char* db : {"RRHO", "RRHO-Direct", "RRHO-Hermite"}) {
        INFO(db);
        MixtureOptions opts("air_11");
        opts.setThermodynamicDatabase(db);
        opts.setStateModel("ChemNonEqTTv");
        Mixture mix(opts);
        const int n = mix.nSpecies();
        std::vector<double> vib(n), cv(2*n), lambda(2), rho(n, 1.e-9);
        rho.at(mix.speciesIndex("N2")) = .01;
        auto vibration = [&](double Tv) {
            mix.speciesCvOverR(300., 300., 300., Tv, 300., nullptr, nullptr,
                nullptr, vib.data(), nullptr);
        };

        // Below 5 K the Boltzmann factor of the N2 vibration, exp(3408 K/Tv),
        // exceeds the range of double precision.
        for (double Tv : {.1, 1., 3., 4.88, 4.9, 6., 10., 30.}) {
            INFO("Tv = " << Tv);
            vibration(Tv);
            for (int i = 0; i < n; ++i) {
                INFO(mix.speciesName(i));
                CHECK(vib[i] >= 0.);
                CHECK(vib[i] < 1.e-20);
            }

            const double T[] = {300., Tv};
            mix.setState(rho.data(), T, 1);
            mix.getCvsMass(cv.data());
            for (double value : cv)
                CHECK(std::isfinite(value));
            mix.frozenThermalConductivityVector(lambda.data());
            CHECK(lambda[0] > 0.);
            CHECK(std::isfinite(lambda[1]));
        }

        // The guard must not hide an undefined temperature.
        vibration(std::nan(""));
        CHECK(std::isnan(vib[mix.speciesIndex("N2")]));

        std::vector<double> cp(n);
        mix.speciesCpOverR(4., cp.data());
        CHECK(std::abs(cp[mix.speciesIndex("N2")]-3.5) < 1.e-12);
    }
}
