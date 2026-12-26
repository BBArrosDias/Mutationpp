/*
 * Copyright 2018-2020 von Karman Institute for Fluid Dynamics (VKI)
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

using namespace Mutation;
using namespace Catch;
using namespace Eigen;


TEST_CASE("Converting thermodynamic properties of species and elements",
        "[thermodynamic]"
)
{
    const double tol = std::numeric_limits<double>::epsilon();

    MIXTURE_LOOP
    (
        Eigen::VectorXd Ys(mix.nSpecies());
        Eigen::VectorXd rhoi(mix.nSpecies());

        Eigen::VectorXd Ye(mix.nElements());
        Eigen::VectorXd Xe(mix.nElements());

        EQUILIBRATE_LOOP
        (
            mix.densities(rhoi.data());

            mix.convert<Mutation::Thermodynamics::RHO_TO_CONC>(rhoi.data(),Ys.data());

            mix.convert<Mutation::Thermodynamics::CONC_TO_Y>(Ys.data(),Ys.data());

            CHECK(Ys.sum() == Approx(1.0).margin(tol));

            mix.convert<Mutation::Thermodynamics::Y_TO_X>(Ys.data(),Ys.data());

            CHECK(Ys.sum() == Approx(1.0).margin(tol));

            mix.convert<Mutation::Thermodynamics::X_TO_Y>(Ys.data(),Ys.data());

            CHECK(Ys.sum() == Approx(1.0).margin(tol));

            mix.convert<Mutation::Thermodynamics::Y_TO_YE>(Ys.data(),Ye.data());

            CHECK(Ye.sum() == Approx(1.0).margin(tol));

            mix.convert<Mutation::Thermodynamics::YE_TO_XE>(Ye.data(),Xe.data());

            CHECK(Xe.sum() == Approx(1.0).margin(tol));

            CHECK( Xe.isApprox(Eigen::Map<const Eigen::VectorXd>(mix.getDefaultComposition(),mix.nElements())));
        )
    )
}

TEST_CASE("Element amounts are counted from the species amounts",
        "[thermodynamic]"
)
{
    // Ionized air with a different amount of each species, so that a mix-up
    // shows.  The atoms are counted by hand from the formulas; an ion lacks
    // one electron.
    Mixture air("air_11");
    REQUIRE(air.nSpecies() == 11);
    REQUIRE(air.nElements() == 3);

    std::vector<double> n(11), elements(3, -7.);
    for (int j = 0; j < 11; ++j)
        n[j] = 0.1 + 0.07*j;
    const auto of = [&](const char* const name) {
        const int j = air.speciesIndex(name);
        REQUIRE(j >= 0);
        return n[j];
    };

    air.elementMoles(n.data(), elements.data());
    CHECK(elements[air.elementIndex("e-")] == Approx(
        of("e-") - of("N+") - of("O+") - of("NO+") - of("N2+") - of("O2+"))
        .margin(1.e-14));
    CHECK(elements[air.elementIndex("N")] == Approx(
        of("N+") + of("NO+") + 2.*of("N2+") + of("N") + of("NO") + 2.*of("N2"))
        .epsilon(1.e-14));
    CHECK(elements[air.elementIndex("O")] == Approx(
        of("O+") + of("NO+") + 2.*of("O2+") + of("O") + of("NO") + 2.*of("O2"))
        .epsilon(1.e-14));

    // An equilibrium composition holds the elements it was made of, and no
    // net charge.
    std::vector<double> x(11);
    REQUIRE(air.equilibriumComposition(6000., ONEATM, x.data()).first >= 0);
    air.elementMoles(x.data(), elements.data());
    CHECK(elements[air.elementIndex("N")]/elements[air.elementIndex("O")]
        == Approx(0.79/0.21).epsilon(1.e-10));
    CHECK(std::abs(elements[air.elementIndex("e-")]) < 1.e-12);

    // Fewer species than in air and a condensed one: carbon in C2, C3 and
    // graphite, oxygen in CO2.
    MixtureOptions options;
    options.setSpeciesDescriptor("CO2 C2 C3 C(gr)");
    options.setThermodynamicDatabase("NASA-9");
    options.setStateModel("ChemNonEq1T");
    Mixture carbon(options);
    REQUIRE(carbon.nSpecies() == 4);
    REQUIRE(carbon.nElements() == 2);
    const double amounts[4] = {0.3, 0.5, 0.7, 1.1};
    std::vector<double> two(2, -7.);
    carbon.elementMoles(amounts, two.data());
    double c = 0.;
    c += amounts[carbon.speciesIndex("CO2")];
    c += 2.*amounts[carbon.speciesIndex("C2")];
    c += 3.*amounts[carbon.speciesIndex("C3")];
    c += amounts[carbon.speciesIndex("C(gr)")];
    CHECK(two[carbon.elementIndex("C")] == Approx(c).epsilon(1.e-14));
    CHECK(two[carbon.elementIndex("O")] ==
        Approx(2.*amounts[carbon.speciesIndex("CO2")]).epsilon(1.e-14));
}
