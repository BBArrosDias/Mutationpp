#include "mutation++.h"
#include <catch.hpp>
#include <Eigen/Dense>
#include <cmath>

using Mutation::Thermodynamics::Thermodynamics;
using Eigen::VectorXd;

namespace {

// Check conservation and phase stability separately. The dual gas sum
// must equal one for a gas mixture, and can be smaller if gas is absent.
VectorXd checkState(Thermodynamics& mix, VectorXd atoms, double T, double P)
{
    atoms /= atoms.sum();
    VectorXd x(mix.nSpecies()), g(x.size()), potentials(atoms.size());
    const auto stats = mix.equilibriumComposition(T, P, atoms.data(), x.data());
    REQUIRE(stats.first >= 0);
    REQUIRE(stats.second >= 0);
    REQUIRE(x.allFinite());
    REQUIRE(x.minCoeff() >= 0.);
    REQUIRE(std::abs(x.sum()-1.) < 1.e-11);
    VectorXd balance = mix.elementMatrix().transpose()*x;
    CHECK((balance/balance.sum()-atoms).cwiseAbs().maxCoeff() < 1.e-10);

    mix.speciesGOverRT(T, P, g.data());
    mix.elementPotentials(potentials.data());
    const VectorXd reduced = g-mix.elementMatrix()*potentials;
    REQUIRE(reduced.allFinite());
    const double gas = x.head(mix.nGas()).sum();
    const VectorXd y = (-reduced.head(mix.nGas())).array().exp();
    REQUIRE(y.allFinite());
    CHECK(y.sum() <= 1.+1.e-8);
    if (gas > 1.e-10)
        CHECK((x.head(mix.nGas())/gas-y).cwiseAbs().maxCoeff() < 1.e-8);
    for (int j = mix.nGas(); j < mix.nSpecies(); ++j) {
        INFO(mix.speciesName(j));
        CHECK(reduced[j] >= -1.e-8);
        if (x[j] > 1.e-10)
            CHECK(std::abs(reduced[j]) < 1.e-8);
    }
    return x;
}

} // namespace

TEST_CASE("Magnesium silicates and iron oxides across gas disappearance",
          "[equilibrium][condensed]")
{
    const std::string gases = "Mg MgO Si SiO SiO2 O O2 Fe FeO ";
    for (const char* solids : {
        "MgO(cr) Mg2SiO4(cr) MgSiO3(III) SiO2(b-crt) Fe(c) Fe3O4(cr),above Fe2O3(cr),above",
        "Fe2O3(cr),above Fe3O4(cr),above Fe(c) SiO2(b-crt) MgSiO3(III) Mg2SiO4(cr) MgO(cr)"}) {
        INFO(solids);
        Thermodynamics mix(gases+solids, "NASA-9", "ChemNonEq1T");
        REQUIRE(mix.nCondensed() == 7);
        VectorXd z(mix.nElements());
        z[mix.elementIndex("Mg")] = 3.;
        z[mix.elementIndex("Si")] = 2.;
        z[mix.elementIndex("Fe")] = 2.;
        for (double T : {1300., 1500., 1600.}) {
            INFO(T);
            for (int j = 0; j < mix.nSpecies(); ++j)
                REQUIRE(mix.speciesThermoValidAtT(j,T));
            for (int oxygen : {12, 9, 10, 6, 16, 12}) {
                INFO(oxygen);
                z[mix.elementIndex("O")] = oxygen;
                const auto x = checkState(mix,z,T,100000.);
                if (oxygen == 9 || oxygen == 10) {
                    REQUIRE(x.head(mix.nGas()).isZero(0.));
                    // Atom counting gives one mole each of forsterite and
                    // enstatite, plus hematite or half each of Fe and magnetite.
                    for (auto name : {"Mg2SiO4(cr)", "MgSiO3(III)"})
                        CHECK(std::abs(x[mix.speciesIndex(name)]-1./3.) < 1.e-10);
                    if (oxygen == 10)
                        CHECK(std::abs(x[mix.speciesIndex("Fe2O3(cr),above")]-1./3.) < 1.e-10);
                    else
                        for (auto name : {"Fe(c)", "Fe3O4(cr),above"})
                            CHECK(std::abs(x[mix.speciesIndex(name)]-1./6.) < 1.e-10);
                } else {
                    CHECK(x.head(mix.nGas()).sum() > .1);
                }
            }
        }
    }
}

TEST_CASE("Carbon silicon oxygen phase exchange and trace carbide",
          "[equilibrium][condensed]")
{
    const std::string gases = "C O Si CO CO2 O2 SiO SiO2 ";
    for (auto order : {"C(gr) SiC(b) SiO2(b-crt)", "SiO2(b-crt) SiC(b) C(gr)"}) {
        Thermodynamics mix(gases+order, "NASA-9", "ChemNonEq1T");
        VectorXd z = VectorXd::Ones(mix.nElements());
        z[mix.elementIndex("C")] = 2.;
        z[mix.elementIndex("O")] = 4.;
        const auto x = checkState(mix,z,1300.,101325.);
        // Independent Gibbs references in docs/oxidation-dev/reference-profile.md.
        CHECK(std::abs(x[mix.speciesIndex("C(gr)")]-0.003398089055396) < 1.e-10);
        CHECK(x[mix.speciesIndex("SiC(b)")] == 0.);
        z[mix.elementIndex("O")] = 2.;
        const auto solid = checkState(mix,z,1300.,1000.);
        CHECK(solid.head(mix.nGas()).isZero(0.));
        CHECK(std::abs(solid[mix.speciesIndex("C(gr)")]-2./3.) < 1.e-10);
    }

    Thermodynamics trace(gases+"N2 C(gr) SiC(b)", "NASA-9", "ChemNonEq1T");
    VectorXd z = VectorXd::Ones(trace.nElements());
    z[trace.elementIndex("O")] = z[trace.elementIndex("N")] = 2.;
    const auto x = checkState(trace,z,1600.,1000.);
    CHECK(std::abs(x[trace.speciesIndex("SiC(b)")]-2.086540232746e-6) < 1.e-11);
}

TEST_CASE("Global solid composition responds to elemental constraints",
          "[equilibrium][condensed]")
{
    Thermodynamics mix("C O Si CO CO2 O2 SiO SiO2 C(gr) SiC(b) SiO2(b-crt)",
                       "NASA-9", "ChemNonEq1T");
    VectorXd z = VectorXd::Constant(mix.nElements(),1./3.);
    const int c = mix.elementIndex("C");
    VectorXd dx(mix.nSpecies()), plus(dx.size()), minus(dx.size());
    mix.equilibrate(1300.,101325.,z.data());
    mix.dXjdci(c,dx.data());
    REQUIRE(dx.allFinite());
    for (double h : {1.e-4,1.e-5,1.e-6}) {
        z[c] = 1./3.+h;
        REQUIRE(mix.equilibriumComposition(1300.,101325.,z.data(),plus.data()).first >= 0);
        z[c] = 1./3.-h;
        REQUIRE(mix.equilibriumComposition(1300.,101325.,z.data(),minus.data()).first >= 0);
        CHECK((dx-(plus-minus)/(2*h)).cwiseAbs().maxCoeff() < 5.e-8+10.*h*h);
    }
}
