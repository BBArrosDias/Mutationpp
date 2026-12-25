/**
 * Tests of the collision integrals Q14 and Q15 which are estimated for
 * electron-neutral pairs without data for them.
 */
#include "Configuration.h"
#include "mutation++.h"
#include "CollisionDB.h"
#include "ElectronSubSystem.h"

#include <catch.hpp>
#include <Eigen/Dense>

#include <cmath>
#include <map>
#include <string>

using namespace Mutation;
using namespace Mutation::Transport;

namespace {

struct FixtureDirectory
{
    std::string previous = GlobalOptions::workingDirectory();
    FixtureDirectory() { GlobalOptions::workingDirectory(TEST_DATA_FOLDER); }
    ~FixtureDirectory() { GlobalOptions::workingDirectory(previous); }
};

MixtureOptions gas(const std::string& species)
{
    MixtureOptions options;
    options.setSpeciesDescriptor(species);
    options.setThermodynamicDatabase("RRHO");
    options.setStateModel("ChemNonEq1T");
    return options;
}

// Electron properties obtained with the collision data of the given file
struct Electrons
{
    FixtureDirectory directory;
    Mixture mix;
    CollisionDB db;
    ElectronSubSystem transport;

    Electrons(const MixtureOptions& options, const char* file)
        : mix(options), db(file, mix), transport(mix, db)
    { }

    // Species which are not given are absent
    void setState(double p, double T, const std::map<std::string, double>& X)
    {
        Eigen::VectorXd rhoi = Eigen::VectorXd::Zero(mix.nSpecies());
        for (const auto& x : X) {
            const int i = mix.speciesIndex(x.first);
            REQUIRE(i >= 0);
            rhoi[i] = p*x.second*mix.speciesMw(i)/(RU*T);
        }
        mix.setState(rhoi.data(), &T, 1);
    }
};

} // namespace

TEST_CASE("Estimated electron integrals are exact for power-law cross sections",
          "[transport][electrons][integrals]")
{
    Electrons e(gas("e- Ar CO C"), "electron_neutral.xml");
    e.setState(1000., 5000., {{"e-", .25}, {"Ar", .25}, {"CO", .25}, {"C", .25}});

    // Cross sections proportional to E^-a. The averages follow from
    // int x^(s+1-a) exp(-x) dx = Gamma(s+2-a).
    const std::map<std::string, double> exponents =
        {{"Ar", .5}, {"CO", -.5}, {"C", 0.}};
    for (const auto& species : exponents) {
        INFO(species.first);
        const int i = e.mix.speciesIndex(species.first);
        const double a = species.second;
        const double Q[] = {e.db.Q11ei()[i], e.db.Q12ei()[i], e.db.Q13ei()[i],
            e.db.Q14ei()[i], e.db.Q15ei()[i]};
        for (int s = 1; s < 5; ++s) {
            INFO("Q1" << s+1);
            CHECK(std::abs(Q[s]/Q[s-1]-(1.-a/(s+2))) < 1.e-13);
        }
    }
}

TEST_CASE("Electron conductivities are exact for a constant collision frequency",
          "[transport][electrons][integrals]")
{
    // The cross section of Ar in the test data is inversely proportional to the
    // speed. The Boltzmann equation then has a solution in closed form.
    Electrons e(gas("e- Ar"), "electron_neutral.xml");
    const double me = e.mix.speciesMw(0)/NA, xe = 1.e-12, p = 1.e4;
    for (double T : {500., 5000., 20000.}) {
        INFO(T);
        e.setState(p, T, {{"e-", xe}, {"Ar", 1.-xe}});
        const double n = p/(KB*T);
        const double frequency = 4./3.*n*3.e-19*std::sqrt(8.*KB*T/(PI*me));
        const double sigma = xe*n*QE*QE/(me*frequency);
        const double lambda = 2.5*xe*n*KB*KB*T/(me*frequency);
        for (int order : {2, 3}) {
            INFO(order);
            CHECK(std::abs(e.transport.electricConductivity(order)/sigma-1.)
                  < 1.e-6);
            CHECK(std::abs(e.transport.electronThermalConductivity(order)/lambda
                  -1.) < 1.e-6);
        }
        CHECK(std::abs(e.transport.electronThermalDiffusionRatio()) < 1.e-12);
    }
}

TEST_CASE("Estimated electron integrals agree with published ones",
          "[transport][electrons][integrals]")
{
    // The database has all five integrals of these pairs
    Electrons estimate(gas("e- H He"), "electron_neutral.xml");
    CollisionDB published("collisions.xml", estimate.mix);
    for (double T = 1000.; T <= 20000.; T += 500.) {
        INFO(T);
        estimate.setState(1000., T, {{"e-", .4}, {"H", .3}, {"He", .3}});
        for (const char* name : {"H", "He"}) {
            INFO(name);
            const int i = estimate.mix.speciesIndex(name);
            REQUIRE(estimate.db.Q13ei()[i] == published.Q13ei()[i]);
            CHECK(std::abs(estimate.db.Q14ei()[i]/published.Q14ei()[i]-1.) < .005);
            CHECK(std::abs(estimate.db.Q15ei()[i]/published.Q15ei()[i]-1.) < .02);
        }
    }
}

TEST_CASE("Electron conductivities of weakly ionized air stay positive",
          "[transport][electrons][integrals]")
{
    Electrons air(MixtureOptions("air_11"), "electron_neutral.xml");

    // With Q14 = Q15 = Q13 the thermal conductivity goes through infinity and
    // becomes negative near 8460.56 K for this composition.
    const std::map<std::string, double> X = {
        {"e-",  1.375314500025399e-05}, {"N",   1.381336504180248e-02},
        {"N+",  2.234981917594866e-08}, {"O",   8.046912019686989e-02},
        {"O+",  4.131891610715999e-08}, {"NO",  7.823145572472066e-03},
        {"NO+", 4.681056307784109e-06}, {"N2",  7.438066178454060e-01},
        {"N2+", 3.836522632850859e-07}, {"O2",  1.540602451347611e-01},
        {"O2+", 8.624686381909313e-06}};
    double previous = 0.;
    for (double T : {8260.487, 8460.487, 8460.561, 8460.987, 8660.487}) {
        INFO(T);
        air.setState(1.463021541602702e+05, T, X);
        const double lambda = air.transport.electronThermalConductivity(3);
        CHECK(lambda > previous);
        CHECK(std::abs(lambda/air.transport.electronThermalConductivity(2)-1.)
              < .05);
        previous = lambda;
    }

    // One neutral species at a time, inside and outside of the tables
    for (const char* name : {"N", "O", "NO", "N2", "O2"})
        for (double T = 300.; T <= 30000.; T *= 1.05) {
            INFO(name << " at " << T << " K");
            air.setState(1.e4, T, {{"e-", 1.e-9}, {name, 1.-1.e-9}});
            const double lambda2 = air.transport.electronThermalConductivity(2);
            const double lambda3 = air.transport.electronThermalConductivity(3);
            CHECK(lambda2 > 0.);
            CHECK(lambda3 >= lambda2*(1.-1.e-12));
            CHECK(lambda3 < 2.*lambda2);
            CHECK(air.transport.electricConductivity(3) > 0.);
        }
}
