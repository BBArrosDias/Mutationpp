#include "mutation++.h"
#include <catch.hpp>
#include <Eigen/Dense>
#include <cmath>
#include <limits>

using namespace Mutation;

TEST_CASE("Separate electron and ion drives satisfy ambipolar momentum balance",
          "[transport][electrons][batch]")
{
    MixtureOptions opts;
    opts.setStateModel("ChemNonEq1T");
    opts.setSpeciesDescriptor("e- NO+ N2");
    Mixture mix(opts);
    const int e = mix.speciesIndex("e-"), ion = mix.speciesIndex("NO+");
    const int n = mix.speciesIndex("N2");
    const double T = 6000.;
    Eigen::Matrix<double,3,2> d = Eigen::Matrix<double,3,2>::Zero(), v;
    d(e,0) = d(ion,1) = 1.;
    d.row(n).setConstant(-1.);
    for (double f : {1.e-3, 1.e-12, 1.e-25, 1.e-50}) {
        INFO(f);
        double rho[3], E[2];
        rho[e] = f*mix.speciesMw(e);
        rho[ion] = f*mix.speciesMw(ion);
        rho[n] = (1.-2.*f)*mix.speciesMw(n);
        mix.setState(rho, &T, 1);
        mix.stefanMaxwellBatch(2, d.data(), v.data(), E);
        const double De = mix.collisionDB().nDei()[n]/mix.numberDensity();
        const double Di = mix.collisionDB().nDij()[1]/mix.numberDensity();
        // Adding the two carrier equations eliminates the field. Zero
        // current fixes their common velocity relative to nitrogen.
        const double slip = -1./(f*(1.-2.*f)*(1./De+1./Di));
        for (int j = 0; j < 2; ++j) {
            double single[3], field;
            mix.stefanMaxwell(d.col(j).data(), single, field);
            // The field acts against the gradient of the electrons
            const double expected = -(KB*T/QE)/f*(d(e,j)-Di/(De+Di));
            CHECK(std::abs(E[j]/expected-1.) < 1.e-10);
            CHECK(std::abs(field/expected-1.) < 1.e-10);
            for (int i : {e, ion}) {
                CHECK(std::abs((v(i,j)-v(n,j))/slip-1.) < 1.e-10);
                CHECK(std::abs((single[i]-single[n])/slip-1.) < 1.e-10);
            }
        }
    }
}

TEST_CASE("Stefan Maxwell batch matches separate velocity and field solves",
          "[transport][air11][batch]")
{
    for (const char* name : {"air_5", "air_11"}) {
        for (const char* model : {"ChemNonEq1T", "ChemNonEqTTv"}) {
            INFO(name << " " << model);
            MixtureOptions opts(name);
            opts.setStateModel(model);
            Mixture mix(opts);
            const int n = mix.nGas();
            const int n2 = mix.speciesIndex("N2"), o2 = mix.speciesIndex("O2");
            Eigen::VectorXd rho(n), ref(n);
            Eigen::MatrixXd d = Eigen::MatrixXd::Zero(n, 4), v(n, 4);
            Eigen::VectorXd field(4);
            d(n2,0) = 1.;
            d(o2,0) = -1.;
            d.col(1) = -1.e-6*d.col(0);
            const double T[] = {6000., 4800.};
            for (double f : {0., 1.e-25, 1.e-9, 1.e-3, 0.}) {
                INFO("carrier mole fraction = " << f);
                rho.setZero();
                rho[n2] = (.79-2*f)*mix.speciesMw(n2);
                rho[o2] = .21*mix.speciesMw(o2);
                d.col(2) = 2.*d.col(0);
                if (mix.hasElectrons() && f > 0.) {
                    for (int i : {mix.speciesIndex("e-"), mix.speciesIndex("NO+")}) {
                        rho[i] = f*mix.speciesMw(i);
                        d(i,2) = 1.;
                    }
                    d(n2,2) = 0.;
                }
                mix.setState(rho.data(), T, 1);
                mix.stefanMaxwellBatch(4, d.data(), v.data(), field.data());
                REQUIRE(v.allFinite());
                REQUIRE(field.allFinite());
                CHECK(v.col(3).isZero(0.));
                CHECK(field[3] == 0.);
                for (int j = 0; j < 4; ++j) {
                    INFO("column = " << j);
                    double E;
                    mix.stefanMaxwell(d.col(j).data(), ref.data(), E);
                    CHECK(std::abs(E-field[j]) <= 1.e-11 + 1.e-9*std::abs(E));
                    for (int i = 0; i < n; ++i) {
                        INFO(mix.speciesName(i));
                        CHECK(std::abs(ref[i]-v(i,j)) <= 1.e-11 + 1.e-9*std::abs(ref[i]));
                    }
                }
            }
            v.setConstant(7.);
            field.setConstant(8.);
            d(0,3) = std::numeric_limits<double>::quiet_NaN();
            CHECK_THROWS_AS(mix.stefanMaxwellBatch(4, d.data(), v.data(), field.data()), Error);
            CHECK_THROWS_AS(mix.stefanMaxwellBatch(0, d.data(), v.data(), field.data()), Error);
            CHECK(v.isConstant(7.));
            CHECK(field.isConstant(8.));
        }
    }
}
