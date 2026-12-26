/*
 * Equilibrium surface mass balance (the B' approach): the char mass blowing
 * rate, its default carbon surface, and the part of each element in the rate
 * for a condensed phase of several elements.
 */

#include "mutation++.h"
#include <catch.hpp>
#include <cmath>
#include <limits>
#include <string>
#include <utility>
#include <vector>

using namespace Mutation;

namespace {

typedef std::vector<std::pair<std::string, double> > Parts;

const char* const GRAPHITE_AIR = "N2 O2 NO N O CO CO2 C C2 C3 CN C(gr)";
const char* const TWO_METALS = "N Na Mg Na(cr) Na(L) Mg(cr) Mg(L)";
const char* const CARBIDE_AIR =
    "N2 O2 NO N O CO CO2 C C2 C3 CN Si Si2 Si3 SiO SiO2 SiC SiC2 Si2C SiN "
    "Si2N C(gr) SiC(b) SiO2(a-qz) SiO2(b-qz) SiO2(b-crt) SiO2(L) Si(cr) Si(L)";
const char* const CARBIDE_NITROGEN =
    "N2 N C C2 C3 CN Si Si2 Si3 SiC SiC2 Si2C SiN Si2N C(gr) SiC(b)";

const double ONE_ATM = 101325.;

MixtureOptions fromSpecies(const char* const species)
{
    MixtureOptions options;
    options.setSpeciesDescriptor(species);
    options.setThermodynamicDatabase("NASA-9");
    options.setStateModel("ChemNonEq1T");
    return options;
}

// Element mass fractions from masses of elements.
std::vector<double> byMass(const Mixture& mix, const Parts& parts)
{
    std::vector<double> y(mix.nElements(), 0.);
    double sum = 0.;
    for (const auto& part : parts) {
        y.at(mix.elementIndex(part.first)) = part.second;
        sum += part.second;
    }
    for (double& value : y)
        value /= sum;
    return y;
}

// Element mass fractions from numbers of atoms.
std::vector<double> byAtoms(const Mixture& mix, Parts parts)
{
    for (auto& part : parts)
        part.second *= mix.atomicMass(mix.elementIndex(part.first));
    return byMass(mix, parts);
}

// Element mass fractions of the gas, from the mole fractions of all species.
std::vector<double> gasElements(const Mixture& mix, const std::vector<double>& x)
{
    const int ne = mix.nElements();
    std::vector<double> y(ne, 0.);
    double mass = 0.;
    for (int j = 0; j < mix.nGas(); ++j) {
        mass += x[j]*mix.speciesMw(j);
        for (int i = 0; i < ne; ++i)
            y[i] += x[j]*mix.elementMatrix()(j,i)*mix.atomicMass(i);
    }
    for (double& value : y)
        value /= mass;
    return y;
}

// One call of the routine with the parts of the elements.
struct Balance {
    double Bc, hw;
    bool supplied;
    std::vector<double> parts, x;

    Balance(Mixture& mix, const std::vector<double>& edge,
            const std::vector<double>& pyrolysis, double T, double P,
            double Bg, const double* p_condensed)
        : Bc(0.), hw(0.), parts(mix.nElements(), 7.), x(mix.nSpecies(), 7.)
    {
        supplied = mix.surfaceMassBalanceElements(
            edge.data(), pyrolysis.data(), T, P, Bg, Bc, hw, parts.data(),
            x.data(), p_condensed);
    }
};

bool close(double a, double b, double relative)
{
    return std::abs(a - b) <= relative*std::max(std::abs(a), std::abs(b));
}

} // namespace

TEST_CASE("The surface mass balance reports a missing carbon surface",
          "[thermodynamics][equilibrium]")
{
    // Without a composition of the condensed phase the surface is carbon.
    Mixture mix("air_5");
    const std::vector<double> air = byMass(mix, {{"N", 0.767}, {"O", 0.233}});
    std::vector<double> none(mix.nElements(), 0.), x(mix.nSpecies());
    std::vector<double> parts(mix.nElements());
    double Bc = -7., hw = -7.;

    CHECK_THROWS_AS(
        mix.surfaceMassBalance(air.data(), none.data(), 2000., ONE_ATM, 0.,
                               Bc, hw),
        InvalidInputError);
    CHECK_THROWS_AS(
        mix.surfaceMassBalance(air.data(), none.data(), 2000., ONE_ATM, 0.,
                               Bc, hw, x.data()),
        InvalidInputError);
    CHECK_THROWS_AS(
        mix.surfaceMassBalanceElements(air.data(), none.data(), 2000., ONE_ATM,
                                       0., Bc, hw, parts.data()),
        InvalidInputError);

    std::string message;
    try {
        mix.surfaceMassBalance(air.data(), none.data(), 2000., ONE_ATM, 0.,
                               Bc, hw);
    } catch (const Error& error) {
        message = error.what();
    }
    CHECK(message.find("this mixture has no carbon") != std::string::npos);

    // The mixture is unharmed.
    CHECK(Bc == -7.);
    CHECK(hw == -7.);
    CHECK(mix.equilibriumComposition(2000., ONE_ATM, x.data()).first >= 0);
    double sum = 0.;
    for (const double value : x)
        sum += value;
    CHECK(std::abs(sum - 1.) < 1.e-12);
}

TEST_CASE("Graphite in air gives the two limits of the char blowing rate",
          "[thermodynamics][equilibrium]")
{
    Mixture mix(fromSpecies(GRAPHITE_AIR));
    const int ns = mix.nSpecies();
    const int iC = mix.elementIndex("C");
    const int iN = mix.elementIndex("N");
    const int iO = mix.elementIndex("O");
    const double yO = 0.233;
    const std::vector<double> air = byMass(mix, {{"N", 1. - yO}, {"O", yO}});
    const std::vector<double> none(mix.nElements(), 0.);
    const std::vector<double> carbon = byMass(mix, {{"C", 1.}});
    const double ratio = mix.atomicMass(iC)/mix.atomicMass(iO);

    // Cold: every oxygen atom leaves in CO2.  Hot, below sublimation: in CO.
    const double T[] = {400., 2000.};
    const double limit[] = {0.5*yO*ratio, yO*ratio};
    const double tolerance[] = {1.e-6, 5.e-5};
    const char* const carrier[] = {"CO2", "CO"};

    for (int k = 0; k < 2; ++k) {
        INFO("T = " << T[k] << " K");
        std::vector<double> x(ns), again(ns), h(ns);
        double Bc, hw, Bc2, hw2;
        mix.surfaceMassBalance(air.data(), none.data(), T[k], ONE_ATM, 0.,
                               Bc, hw, x.data());
        CHECK(close(Bc, limit[k], tolerance[k]));
        CHECK(x[mix.speciesIndex("C(gr)")] > 0.);

        // The gas at the wall: mole fractions sum to one, the oxygen sits in
        // the expected oxide and carbon changes neither nitrogen nor oxygen.
        double sum = 0.;
        for (int j = 0; j < mix.nGas(); ++j)
            sum += x[j];
        CHECK(std::abs(sum - 1.) < 1.e-9);
        const std::vector<double> wall = gasElements(mix, x);
        CHECK(close(wall[iN]/wall[iO], (1. - yO)/yO, 1.e-9));
        const double oxygen =
            x[mix.speciesIndex("CO")] + 2.*x[mix.speciesIndex("CO2")];
        const double carried = (k == 0 ? 2. : 1.)*x[mix.speciesIndex(carrier[k])];
        CHECK(carried > 0.999*oxygen);

        // Enthalpy of that gas from the species enthalpies.
        mix.speciesHOverRT(T[k], h.data());
        double enthalpy = 0., mass = 0.;
        for (int j = 0; j < mix.nGas(); ++j) {
            enthalpy += x[j]*h[j]*RU*T[k];
            mass += x[j]*mix.speciesMw(j);
        }
        CHECK(close(hw, enthalpy/mass, 1.e-12));

        // A carbon surface given by name is the default surface.
        mix.surfaceMassBalance(air.data(), none.data(), T[k], ONE_ATM, 0.,
                               Bc2, hw2, again.data(), carbon.data());
        CHECK(Bc2 == Bc);
        CHECK(hw2 == hw);
        for (int j = 0; j < ns; ++j)
            CHECK(again[j] == x[j]);
    }
}

TEST_CASE("The parts of the elements close every element balance",
          "[thermodynamics][equilibrium]")
{
    struct Case {
        const char* species;
        Parts edge, pyrolysis, condensed; // pyrolysis and condensed in atoms
        double Bg, P;
        std::vector<double> T;
    };
    const Case cases[] = {
        {GRAPHITE_AIR, {{"N", 0.767}, {"O", 0.233}}, {}, {}, 0., ONE_ATM,
         {800., 1500., 2500., 3200.}},
        {GRAPHITE_AIR, {{"N", 0.767}, {"O", 0.233}}, {{"C", 1.}, {"O", 1.}},
         {{"C", 1.}}, 0.5, 1.e4, {1500., 2500.}},
        {TWO_METALS, {{"N", 1.}}, {}, {{"Na", 1.}, {"Mg", 1.}}, 0., 1000.,
         {600., 700., 780.}},
        {CARBIDE_AIR, {{"N", 0.767}, {"O", 0.233}}, {},
         {{"Si", 1.}, {"C", 1.}}, 0., ONE_ATM, {2000., 2200., 2600.}}};

    for (const Case& c : cases) {
        Mixture mix(fromSpecies(c.species)), legacy(fromSpecies(c.species));
        const int ne = mix.nElements();
        const int ns = mix.nSpecies();
        const std::vector<double> edge = byMass(mix, c.edge);
        std::vector<double> pyrolysis(ne, 0.), condensed;
        if (!c.pyrolysis.empty())
            pyrolysis = byAtoms(mix, c.pyrolysis);
        if (!c.condensed.empty())
            condensed = byAtoms(mix, c.condensed);
        const double* const p_condensed =
            (condensed.empty() ? nullptr : condensed.data());
        std::vector<bool> ofSurface(ne, false);
        if (condensed.empty())
            ofSurface[mix.elementIndex("C")] = true;
        for (int i = 0; i < ne && !condensed.empty(); ++i)
            ofSurface[i] = (condensed[i] > 0.);

        for (const double T : c.T) {
            INFO(ns << " species, T = " << T << " K, P = " << c.P
                 << " Pa, Bg = " << c.Bg);
            const Balance b(mix, edge, pyrolysis, T, c.P, c.Bg, p_condensed);
            CHECK(b.supplied);

            // The routine without the parts gives the same rate, enthalpy
            // and wall composition.
            std::vector<double> x(ns);
            double Bc, hw;
            legacy.surfaceMassBalance(edge.data(), pyrolysis.data(), T, c.P,
                                      c.Bg, Bc, hw, x.data(), p_condensed);
            CHECK(close(b.Bc, Bc, 1.e-13));
            CHECK(b.hw == hw);
            for (int j = 0; j < ns; ++j)
                CHECK(b.x[j] == x[j]);

            // Each element: edge gas + pyrolysis gas + its part of the char
            // gas = what the wall gas carries away.
            const std::vector<double> wall = gasElements(mix, b.x);
            double ofSurfaceSum = 0.;
            for (int i = 0; i < ne; ++i) {
                INFO(mix.elementName(i));
                CHECK(std::abs(edge[i] + c.Bg*pyrolysis[i] + b.parts[i] -
                               (1. + c.Bg + b.Bc)*wall[i]) <
                      1.e-12*(1. + b.Bc));
                if (ofSurface[i]) {
                    CHECK(b.parts[i] > 0.);
                    ofSurfaceSum += b.parts[i];
                } else
                    CHECK(std::abs(b.parts[i]) < 1.e-9*(1. + b.Bc));
            }
            CHECK(close(ofSurfaceSum, b.Bc, 1.e-12));
        }
    }
}

TEST_CASE("Two metals leave the surface by their vapour pressures",
          "[thermodynamics][equilibrium]")
{
    // Liquid sodium and solid magnesium under nitrogen atoms.  The wall gas
    // is saturated with both, x = exp(g(condensed) - g(gas at P)), which
    // gives the rate and the part of each metal in closed form.
    Mixture mix(fromSpecies(TWO_METALS));
    const int ns = mix.nSpecies();
    const int iN = mix.elementIndex("N");
    const int iNa = mix.elementIndex("Na");
    const int iMg = mix.elementIndex("Mg");
    const std::vector<double> nitrogen = byMass(mix, {{"N", 1.}});
    const std::vector<double> none(mix.nElements(), 0.);
    const std::vector<double> metals = byAtoms(mix, {{"Na", 1.}, {"Mg", 1.}});
    const double P = 1000.;

    for (const double T : {500., 600., 700., 780.}) {
        INFO("T = " << T << " K");
        std::vector<double> g(ns);
        mix.speciesGOverRT(T, P, g.data());
        const double xNa = std::exp(
            g[mix.speciesIndex("Na(L)")] - g[mix.speciesIndex("Na")]);
        const double xMg = std::exp(
            g[mix.speciesIndex("Mg(cr)")] - g[mix.speciesIndex("Mg")]);
        const double mN = (1. - xNa - xMg)*mix.atomicMass(iN);
        const double mNa = xNa*mix.atomicMass(iNa);
        const double mMg = xMg*mix.atomicMass(iMg);
        // Nitrogen only passes: 1 = (1 + B) y(N at the wall).
        const double B = (mNa + mMg)/mN;

        const Balance b(mix, nitrogen, none, T, P, 0., metals.data());
        CHECK(b.supplied);
        CHECK(close(b.Bc, B, 1.e-10));
        CHECK(close(b.parts[iNa], mNa/mN, 1.e-10));
        CHECK(close(b.parts[iMg], mMg/mN, 1.e-10));
        CHECK(std::abs(b.parts[iN]) < 1.e-12);

        // Far from the ratio of the two metals in the surface.
        CHECK(b.parts[iNa]/b.parts[iMg] > 40.*metals[iNa]/metals[iMg]);
    }

    // Sodium vapour in the edge gas over a cold surface condenses.  The rate
    // is negative here and the routine without the parts stops at 1e-15.
    const std::vector<double> vapour = byMass(mix, {{"N", 0.5}, {"Na", 0.5}});
    const Balance b(mix, vapour, none, 400., P, 0., metals.data());
    CHECK(close(b.Bc, -0.5, 1.e-6));
    CHECK(close(b.parts[iNa], -0.5, 1.e-6));
    CHECK(std::abs(b.parts[iN]) < 1.e-12);
    double Bc, hw;
    mix.surfaceMassBalance(vapour.data(), none.data(), 400., P, 0., Bc, hw,
                           nullptr, metals.data());
    CHECK(Bc == 1.e-15);
}

TEST_CASE("The surface mass balance tells when the surface runs out of an element",
          "[thermodynamics][equilibrium]")
{
    SECTION("two metals") {
        Mixture mix(fromSpecies(TWO_METALS));
        const std::vector<double> nitrogen = byMass(mix, {{"N", 1.}});
        const std::vector<double> none(mix.nElements(), 0.);
        const std::vector<double> metals =
            byAtoms(mix, {{"Na", 1.}, {"Mg", 1.}});
        const int iNa = mix.elementIndex("Na");

        CHECK(Balance(mix, nitrogen, none, 700., 1000., 0., metals.data()).supplied);

        // Sodium is used up: all of the 100 parts of surface that the
        // equilibrium was given are in the gas.
        const Balance some(mix, nitrogen, none, 850., 1000., 0., metals.data());
        CHECK_FALSE(some.supplied);
        CHECK(some.x[mix.speciesIndex("Na(L)")] == 0.);
        CHECK(some.x[mix.speciesIndex("Mg(cr)")] > 0.);
        CHECK(close(some.parts[iNa], 100.*metals[iNa], 1.e-9));

        const Balance gone(mix, nitrogen, none, 1000., 1000., 0., metals.data());
        CHECK_FALSE(gone.supplied);
        CHECK(close(gone.Bc, 100., 1.e-9));
    }

    SECTION("graphite") {
        Mixture mix(fromSpecies(GRAPHITE_AIR));
        const std::vector<double> air = byMass(mix, {{"N", 0.767}, {"O", 0.233}});
        const std::vector<double> none(mix.nElements(), 0.);
        CHECK(Balance(mix, air, none, 2000., ONE_ATM, 0., nullptr).supplied);
        const Balance gone(mix, air, none, 4500., ONE_ATM, 0., nullptr);
        CHECK_FALSE(gone.supplied);
        CHECK(close(gone.Bc, 100., 1.e-9));
    }

    SECTION("a surface that the solids at the wall cannot take up") {
        // Twice as much silicon as carbon, and silicon carbide as the only
        // solid of silicon: silicon is in a solid, but the excess is not.
        Mixture mix(fromSpecies(CARBIDE_NITROGEN));
        const std::vector<double> nitrogen = byMass(mix, {{"N", 1.}});
        const std::vector<double> none(mix.nElements(), 0.);
        const std::vector<double> rich = byAtoms(mix, {{"Si", 2.}, {"C", 1.}});
        const std::vector<double> even = byAtoms(mix, {{"Si", 1.}, {"C", 1.}});

        const Balance excess(mix, nitrogen, none, 2000., ONE_ATM, 0., rich.data());
        CHECK(excess.x[mix.speciesIndex("SiC(b)")] > 0.);
        CHECK_FALSE(excess.supplied);
        CHECK(excess.Bc > 40.);

        const Balance matched(mix, nitrogen, none, 2000., ONE_ATM, 0., even.data());
        CHECK(matched.supplied);
        CHECK(matched.Bc < 1.e-3);
    }

    SECTION("a surface that would use up a solid at the wall") {
        // The pyrolysis gas leaves graphite at the wall.  A surface with 1%
        // more silicon than carbon goes into silicon carbide only by taking
        // graphite away: 100 parts leave some, 200 parts would leave none.
        // With 1% more carbon the surface adds to both solids.
        Mixture mix(fromSpecies(CARBIDE_NITROGEN));
        const std::vector<double> nitrogen = byMass(mix, {{"N", 1.}});
        const std::vector<double> sooty = byAtoms(mix, {{"C", 1.}, {"N", 1.}});
        const std::vector<double> moreSilicon =
            byAtoms(mix, {{"Si", 1.01}, {"C", 1.}});
        const std::vector<double> moreCarbon =
            byAtoms(mix, {{"Si", 1.}, {"C", 1.01}});

        const Balance takes(mix, nitrogen, sooty, 1800., ONE_ATM, 1., moreSilicon.data());
        CHECK(takes.x[mix.speciesIndex("C(gr)")] > 0.);
        CHECK(takes.x[mix.speciesIndex("SiC(b)")] > 0.);
        CHECK_FALSE(takes.supplied);

        const Balance adds(mix, nitrogen, sooty, 1800., ONE_ATM, 1., moreCarbon.data());
        CHECK(adds.x[mix.speciesIndex("C(gr)")] > 0.);
        CHECK(adds.x[mix.speciesIndex("SiC(b)")] > 0.);
        CHECK(adds.supplied);
    }

    SECTION("two forms of one solid at the wall") {
        // Sodium at its melting point in this data, where the solid and the
        // liquid may both be at the wall: either takes up the surface.
        Mixture mix(fromSpecies(TWO_METALS));
        const std::vector<double> nitrogen = byMass(mix, {{"N", 1.}});
        const std::vector<double> none(mix.nElements(), 0.);
        const std::vector<double> metals =
            byAtoms(mix, {{"Na", 1.}, {"Mg", 1.}});
        for (const double T : {370., 370.98, 372.}) {
            INFO("T = " << T << " K");
            CHECK(Balance(mix, nitrogen, none, T, 1000., 0., metals.data()).supplied);
        }
    }

    SECTION("an oxide shows in the part of oxygen") {
        // Silicon carbide in air at 1400 K: silica forms.  The surface still
        // supplies its elements, but it takes the oxygen of the edge gas, so
        // the rate is not the mass that the surface loses.
        Mixture mix(fromSpecies(CARBIDE_AIR));
        const std::vector<double> air = byMass(mix, {{"N", 0.767}, {"O", 0.233}});
        const std::vector<double> none(mix.nElements(), 0.);
        const std::vector<double> carbide = byAtoms(mix, {{"Si", 1.}, {"C", 1.}});
        const int iN = mix.elementIndex("N");
        const int iO = mix.elementIndex("O");

        const Balance oxide(mix, air, none, 1400., ONE_ATM, 0., carbide.data());
        CHECK(oxide.supplied);
        CHECK(oxide.x[mix.speciesIndex("SiO2(b-crt)")] > 0.);
        CHECK(oxide.Bc > 0.);
        CHECK(oxide.Bc < 0.01);
        CHECK(oxide.parts[iO] < -0.2);
        CHECK(std::abs(oxide.parts[iO] + oxide.parts[iN]) < 1.e-9);

        // Without an oxide the parts of oxygen and nitrogen are zero.
        const Balance bare(mix, air, none, 2000., ONE_ATM, 0., carbide.data());
        CHECK(bare.supplied);
        CHECK(std::abs(bare.parts[iO]) < 1.e-9);
        CHECK(std::abs(bare.parts[iN]) < 1.e-9);
    }
}

TEST_CASE("The surface mass balance with parts checks its input",
          "[thermodynamics][equilibrium]")
{
    Mixture mix(fromSpecies(GRAPHITE_AIR));
    const int ne = mix.nElements();
    const int iC = mix.elementIndex("C");
    const int iO = mix.elementIndex("O");
    const std::vector<double> air = byMass(mix, {{"N", 0.767}, {"O", 0.233}});
    const std::vector<double> none(ne, 0.);
    const std::vector<double> carbon = byMass(mix, {{"C", 1.}});
    const std::vector<double> monoxide = byAtoms(mix, {{"C", 1.}, {"O", 1.}});
    const double NaN = std::numeric_limits<double>::quiet_NaN();
    const double Inf = std::numeric_limits<double>::infinity();
    std::vector<double> parts(ne);
    double Bc, hw;

    auto refused = [&](const std::vector<double>& edge,
                       const std::vector<double>& pyrolysis, double Bg,
                       const std::vector<double>& condensed) {
        try {
            mix.surfaceMassBalanceElements(
                edge.data(), pyrolysis.data(), 2000., ONE_ATM, Bg, Bc, hw,
                parts.data(), nullptr, condensed.data());
        } catch (const InvalidInputError&) {
            return true;
        }
        return false;
    };

    REQUIRE_FALSE(refused(air, none, 0., carbon));
    REQUIRE_FALSE(refused(air, monoxide, 0.5, carbon));

    for (const double bad : {-0.1, NaN, Inf}) {
        INFO("value " << bad);
        std::vector<double> changed = air;
        changed[iO] = bad;
        CHECK(refused(changed, none, 0., carbon));
        changed = carbon;
        changed[iC] = bad;
        CHECK(refused(air, none, 0., changed));
        changed = monoxide;
        changed[iO] = bad;
        CHECK(refused(air, changed, 0.5, carbon));
        // Not looked at when no pyrolysis gas is blown.
        if (bad < 0.)
            CHECK_FALSE(refused(air, changed, 0., carbon));
        CHECK(refused(air, monoxide, bad, carbon));
    }
    CHECK(refused(none, none, 0., carbon));     // no edge gas
    CHECK(refused(air, none, 0., none));        // no surface
    CHECK(refused(air, none, 0.5, carbon));     // blown gas without a composition
    CHECK(refused(carbon, none, 0., carbon));   // nothing but carbon anywhere

    // Compositions are scaled to a sum of one.
    std::vector<double> edge3 = air, surface5 = carbon, pyrolysis2 = monoxide;
    for (int i = 0; i < ne; ++i) {
        edge3[i] *= 3.;
        surface5[i] *= 5.;
        pyrolysis2[i] *= 2.;
    }
    const Balance plain(mix, air, monoxide, 2000., ONE_ATM, 0.5, carbon.data());
    const Balance scaled(mix, edge3, pyrolysis2, 2000., ONE_ATM, 0.5, surface5.data());
    CHECK(close(scaled.Bc, plain.Bc, 1.e-12));
    CHECK(close(scaled.hw, plain.hw, 1.e-12));
    for (int i = 0; i < ne; ++i)
        CHECK(std::abs(scaled.parts[i] - plain.parts[i]) < 1.e-12);
}
