/*
 * Equilibrium at given temperature and density (the minimum of the Helmholtz
 * energy): the pressure is a result, and a condensed species can be present
 * together with its vapour.
 */

#include "mutation++.h"
#include <catch.hpp>
#include <cmath>
#include <limits>
#include <string>
#include <utility>
#include <vector>

using namespace Mutation;
using namespace Mutation::Thermodynamics;

namespace {

typedef std::vector<std::pair<std::string, double> > Parts;

const char* const GRAPHITE_AIR = "N2 O2 NO N O CO CO2 C C2 C3 CN C(gr)";
const char* const TWO_METALS = "N Na Mg Na(cr) Na(L) Mg(cr) Mg(L)";
const char* const CARBIDE_AIR =
    "N2 O2 NO N O CO CO2 C C2 C3 CN Si Si2 Si3 SiO SiO2 SiC SiC2 Si2C SiN "
    "Si2N C(gr) SiC(b) SiO2(a-qz) SiO2(b-qz) SiO2(b-crt) SiO2(L) Si(cr) Si(L)";
const char* const TITANIUM_OXIDES =
    "Ti TiO TiO2 Ti(a) Ti(b) Ti(L) TiO(a) TiO(b) TiO(c) TiO(L) TiO2(cr) "
    "TiO2(L) Ti2O3(I) Ti2O3(L) Ti3O5(a) Ti3O5(b) Ti3O5(L) Ti4O7(cr) Ti4O7(L)";
const char* const MOLYBDENUM_OXIDES =
    "Mo MoO MoO2 MoO3 Mo2O6 Mo3O9 Mo4O12 Mo5O15 Mo(cr) Mo(L) MoO2(cr) "
    "MoO3(cr) MoO3(L)";

MixtureOptions fromSpecies(const char* const species)
{
    MixtureOptions options;
    options.setSpeciesDescriptor(species);
    options.setThermodynamicDatabase("NASA-9");
    options.setStateModel("ChemNonEq1T");
    return options;
}

// Element mole fractions from numbers of atoms.
std::vector<double> atoms(const Mixture& mix, const Parts& parts)
{
    std::vector<double> x(mix.nElements(), 0.);
    double sum = 0.;
    for (const auto& part : parts) {
        x.at(mix.elementIndex(part.first)) = part.second;
        sum += part.second;
    }
    for (double& value : x)
        value /= sum;
    return x;
}

// Density of an equilibrium at given pressure: the mass of all species over
// the volume of the gas.  x are mole fractions over all species.
double density(const Mixture& mix, const std::vector<double>& x, double T,
               double P)
{
    double gas = 0., mass = 0.;
    for (int j = 0; j < mix.nSpecies(); ++j) {
        if (j < mix.nGas())
            gas += x[j];
        mass += x[j]*mix.speciesMw(j);
    }
    return mass*P/(gas*RU*T);
}

// G/RT of the species at one atmosphere.
std::vector<double> gibbs(const Mixture& mix, double T)
{
    std::vector<double> g(mix.nSpecies());
    mix.speciesGOverRT(T, ONEATM, g.data());
    return g;
}

// Solves at given density and checks the answer against the conditions of the
// minimum of the Helmholtz energy themselves: the elements are all there, the
// pressure is that of the gas in its volume, one potential per element gives
// every species that is present, and no condensed species that is absent
// would form.  Returns the number of condensed species present.
int checkMinimum(Mixture& mix, const std::vector<double>& xe, double T,
                 double rho)
{
    INFO("T = " << T << " K, rho = " << rho << " kg/m^3");
    const int ns = mix.nSpecies(), ng = mix.nGas(), ne = mix.nElements();
    std::vector<double> x(ns, 7.);
    double P = -7.;
    REQUIRE(mix.equilibriumCompositionAtDensity(
        T, rho, xe.data(), x.data(), P).first >= 0);
    REQUIRE(P > 0.);

    const std::vector<double> g = gibbs(mix, T);
    const Eigen::MatrixXd B = mix.elementMatrix();
    double gas = 0., mass = 0.;
    Eigen::VectorXd elements = Eigen::VectorXd::Zero(ne);
    std::vector<int> present;
    int condensed = 0;
    for (int j = 0; j < ns; ++j) {
        REQUIRE(x[j] >= 0.);
        gas += (j < ng ? x[j] : 0.);
        mass += x[j]*mix.speciesMw(j);
        elements += x[j]*B.row(j).transpose();
        if (x[j] > 1.e-250)
            present.push_back(j);
        if (j >= ng && x[j] > 0.)
            ++condensed;
    }
    REQUIRE(gas > 0.);
    for (int i = 0; i < ne; ++i)
        CHECK(std::abs(elements[i]/elements.sum() - xe[i]) < 1.e-9);
    CHECK(std::abs(mass*P/(gas*RU*T)/rho - 1.) < 1.e-9);

    Eigen::MatrixXd formulas(present.size(), ne);
    Eigen::VectorXd potentials(present.size());
    for (std::size_t k = 0; k < present.size(); ++k) {
        const int j = present[k];
        formulas.row(k) = B.row(j);
        potentials[k] =
            g[j] + (j < ng ? std::log(x[j]/gas*P/ONEATM) : 0.);
    }
    const Eigen::VectorXd lambda =
        formulas.colPivHouseholderQr().solve(potentials);
    CHECK((formulas*lambda - potentials).cwiseAbs().maxCoeff() < 1.e-8);
    for (int j = ng; j < ns; ++j) {
        if (x[j] > 0. || !mix.speciesThermoValidAtT(j, T))
            continue;
        INFO(mix.speciesName(j) << " is absent");
        CHECK(B.row(j).dot(lambda) - g[j] < 1.e-8);
    }
    return condensed;
}

// Solves at given pressure, then at the density of that answer, and checks
// that pressure and composition come back.  Returns false, with nothing
// checked, if there is no answer at given pressure.
bool roundTrip(Mixture& mix, const std::vector<double>& xe, double T, double P)
{
    INFO("T = " << T << " K, P = " << P << " Pa");
    const int ns = mix.nSpecies();
    std::vector<double> x(ns), back(ns, 7.);
    if (mix.equilibriumComposition(T, P, xe.data(), x.data()).first < 0)
        return false;

    double pressure = -7.;
    const std::pair<int, int> result = mix.equilibriumCompositionAtDensity(
        T, density(mix, x, T, P), xe.data(), back.data(), pressure);
    REQUIRE(result.first >= 0);
    CHECK(std::abs(pressure/P - 1.) < 1.e-8);
    for (int j = 0; j < ns; ++j) {
        INFO(mix.speciesName(j));
        CHECK(std::abs(back[j] - x[j]) < 1.e-9);
    }
    return true;
}

} // namespace

TEST_CASE("Equilibrium at given density returns the equilibrium at given pressure",
          "[thermodynamics][equilibrium]")
{
    SECTION("air with ions") {
        Mixture mix("air_11");
        const std::vector<double> air = atoms(mix, {{"N", 0.79}, {"O", 0.21}});
        for (const double T : {300., 2500., 6000., 10000., 15000.})
            for (const double P : {10., 1000., ONEATM, 1.e7})
                CHECK(roundTrip(mix, air, T, P));
    }

    SECTION("graphite in air") {
        Mixture mix(fromSpecies(GRAPHITE_AIR));
        const std::vector<double> poor = atoms(mix, {{"N", 4.}, {"O", 1.}, {"C", 0.5}});
        const std::vector<double> rich = atoms(mix, {{"N", 4.}, {"O", 1.}, {"C", 5.}});
        for (const double T : {400., 1500., 3000., 4200.})
            for (const double P : {100., ONEATM}) {
                CHECK(roundTrip(mix, poor, T, P));
                CHECK(roundTrip(mix, rich, T, P));
            }
    }

    SECTION("two metals under nitrogen") {
        Mixture mix(fromSpecies(TWO_METALS));
        const std::vector<double> xe = atoms(mix, {{"N", 1.}, {"Na", 1.}, {"Mg", 1.}});
        for (const double T : {350., 600., 850., 1200.})
            for (const double P : {1000., ONEATM})
                CHECK(roundTrip(mix, xe, T, P));
    }

    SECTION("silicon carbide in air, with solids that are sums of others") {
        // Carbon, silicon and silicon carbide cannot all be present.
        Mixture mix(fromSpecies(CARBIDE_AIR));
        const Parts cases[] = {
            {{"N", 4.}, {"O", 1.}, {"Si", 3.}, {"C", 3.}},
            {{"N", 4.}, {"O", 1.}, {"Si", 5.}, {"C", 2.}},
            {{"N", 4.}, {"O", 1.}, {"Si", 2.}, {"C", 5.}},
            {{"N", 1.}, {"O", 3.}, {"Si", 1.}, {"C", 1.}}};
        // The routine at given pressure has no answer for some of these
        // states; those are left out.
        int compared = 0;
        for (const Parts& parts : cases) {
            const std::vector<double> xe = atoms(mix, parts);
            for (const double T : {600., 1400., 2100., 2800., 3600.})
                for (const double P : {10., 1400., ONEATM})
                    compared += roundTrip(mix, xe, T, P) ? 1 : 0;
        }
        CHECK(compared >= 50);
    }
}

TEST_CASE("Equilibrium at given density satisfies the conditions of the minimum",
          "[thermodynamics][equilibrium]")
{
    struct State { double T, rho; Parts parts; };

    SECTION("titanium and its oxides") {
        // Seven oxides of which several are sums of others.  On the way to
        // the first answer two are present and a third, their sum, takes the
        // place of one; on the way to the next two a second one joins the
        // first.
        Mixture mix(fromSpecies((std::string("O2 O ") + TITANIUM_OXIDES).c_str()));
        const State states[] = {
            {3984., 27.18, {{"O", 0.6688}, {"Ti", 0.3312}}},
            {2378., 2.25e-5, {{"O", 0.5835}, {"Ti", 0.4165}}},
            {3398., 0.0344, {{"O", 0.5888}, {"Ti", 0.4112}}}};
        for (const State& state : states)
            CHECK(checkMinimum(mix, atoms(mix, state.parts), state.T, state.rho) >= 1);

        // At 2300 K and 10 kg/m^3 with 40% titanium one oxide takes the
        // place of another of which there is very little.
        int withCondensed = 0;
        for (const double titanium : {0.2, 0.4, 0.6, 0.9})
            for (const double T : {700., 1500., 2300., 3100., 3900.})
                for (const double rho : {1.e-5, 1.e-2, 10., 1.e3})
                    withCondensed += checkMinimum(mix, atoms(mix,
                        {{"O", 1. - titanium}, {"Ti", titanium}}), T, rho) > 0;
        CHECK(withCondensed >= 40);
    }

    SECTION("titanium in air") {
        // Three elements, with the nitride.  A sum of two oxides that are
        // present enters while a third solid could still be added.
        Mixture mix(fromSpecies((std::string("N2 O2 N O NO ") + TITANIUM_OXIDES + " TiN(cr) TiN(L)").c_str()));
        CHECK(checkMinimum(mix, atoms(mix, {{"N", 0.0622}, {"O", 0.5621}, {"Ti", 0.3757}}), 3570., 975.8) >= 2);
        CHECK(checkMinimum(mix, atoms(mix, {{"N", 0.2958}, {"O", 0.4163}, {"Ti", 0.2879}}), 3317., 740.4) >= 2);
        for (const double T : {900., 1900., 2900.})
            for (const double rho : {1.e-4, 0.1, 100.}) {
                checkMinimum(mix, atoms(mix, {{"N", 4.}, {"O", 1.}, {"Ti", 1.}}), T, rho);
                checkMinimum(mix, atoms(mix, {{"N", 4.}, {"O", 1.}, {"Ti", 5.}}), T, rho);
            }
    }

    SECTION("molybdenum and its oxides") {
        // The metal joins an oxide that is present.
        Mixture mix(fromSpecies((std::string("O2 O ") + MOLYBDENUM_OXIDES).c_str()));
        CHECK(checkMinimum(mix, atoms(mix, {{"Mo", 0.2573}, {"O", 0.7427}}), 1883., 1.363e-4) >= 1);
        CHECK(checkMinimum(mix, atoms(mix, {{"Mo", 0.2968}, {"O", 0.7032}}), 2669., 3.17) >= 1);
        for (const double molybdenum : {0.15, 0.3, 0.5, 0.8})
            for (const double T : {600., 1100., 2000., 3200.})
                for (const double rho : {1.e-5, 1.e-2, 10., 1.e3})
                    checkMinimum(mix, atoms(mix,
                        {{"Mo", molybdenum}, {"O", 1. - molybdenum}}), T, rho);
    }

    SECTION("silicon carbide in air") {
        // The carbide enters as the sum of carbon and silicon that are
        // present, with two and with three solids out of four elements.
        Mixture mix(fromSpecies(CARBIDE_AIR));
        CHECK(checkMinimum(mix, atoms(mix,
            {{"C", 0.3727}, {"N", 0.2862}, {"O", 0.2348}, {"Si", 0.1062}}), 2836., 197.3) >= 2);
        CHECK(checkMinimum(mix, atoms(mix,
            {{"C", 0.3327}, {"N", 0.3932}, {"O", 0.1983}, {"Si", 0.0759}}), 2564., 194.0) >= 2);
        for (const double T : {800., 1700., 2600., 3500.})
            for (const double rho : {1.e-5, 1.e-2, 10.}) {
                checkMinimum(mix, atoms(mix, {{"N", 4.}, {"O", 1.}, {"Si", 3.}, {"C", 3.}}), T, rho);
                checkMinimum(mix, atoms(mix, {{"N", 4.}, {"O", 1.}, {"Si", 1.}, {"C", 4.}}), T, rho);
            }
    }

    SECTION("air with ions, graphite and metals") {
        Mixture air("air_11");
        for (const double T : {300., 5000., 12000.})
            for (const double rho : {1.e-6, 1.e-2, 10.})
                CHECK(checkMinimum(air, atoms(air, {{"N", 0.79}, {"O", 0.21}}), T, rho) == 0);

        // At 3800 K the carbon is all vapour at the two lower densities
        Mixture graphite(fromSpecies(GRAPHITE_AIR));
        for (const double T : {500., 2000., 3800.})
            for (const double rho : {1.e-5, 1.e-2, 10.})
                CHECK(checkMinimum(graphite, atoms(graphite,
                    {{"N", 4.}, {"O", 1.}, {"C", 3.}}), T, rho)
                      == (T > 3000. && rho < 1. ? 0 : 1));

        Mixture metals(fromSpecies(TWO_METALS));
        for (const double T : {350., 700., 1100.})
            for (const double rho : {1.e-3, 1., 300.})
                checkMinimum(metals, atoms(metals,
                    {{"N", 1.}, {"Na", 1.}, {"Mg", 2.}}), T, rho);
    }
}

TEST_CASE("A substance alone has its vapour pressure at given density",
          "[thermodynamics][equilibrium]")
{
    SECTION("sodium") {
        // Vapour of Na and Na2 over the solid or the liquid.  With a given
        // pressure the substance is all vapour or all condensed.
        Mixture mix(fromSpecies("Na Na2 Na(cr) Na(L)"));
        const int iNa = mix.speciesIndex("Na");
        const int iNa2 = mix.speciesIndex("Na2");
        const double M = mix.atomicMass(0);
        const std::vector<double> xe(1, 1.);

        for (const double T : {300., 600., 800., 1000., 1156., 1500.}) {
            const std::vector<double> g = gibbs(mix, T);
            const double gc =
                g[mix.speciesIndex(T < 371. ? "Na(cr)" : "Na(L)")];
            const double pNa = ONEATM*std::exp(gc - g[iNa]);
            const double pNa2 = ONEATM*std::exp(2.*gc - g[iNa2]);
            const double saturated = (pNa + 2.*pNa2)*M/(RU*T);

            for (const double factor : {1.e-3, 0.5, 2., 100., 1.e6}) {
                const double rho = factor*saturated;
                INFO("T = " << T << " K, rho = " << rho << " kg/m^3");
                std::vector<double> x(4, 7.);
                double P = -7.;
                const std::pair<int, int> result =
                    mix.equilibriumCompositionAtDensity(
                        T, rho, xe.data(), x.data(), P);
                REQUIRE(result.first >= 0);

                // The matter is all there: atoms per mole of species
                const double condensed = x[2] + x[3];
                const double perMole = x[iNa] + 2.*x[iNa2] + condensed;
                CHECK(std::abs(x[iNa] + x[iNa2] + condensed - 1.) < 1.e-12);
                // The pressure is the one of the gas in the volume
                CHECK(std::abs(P*M/(rho*RU*T)*perMole/(x[iNa] + x[iNa2]) - 1.)
                      < 1.e-9);

                if (factor > 1.) {
                    // The condensed species is in the first guess, next to
                    // the gas.  Left out it would come in after some 90
                    // Newton steps instead of 3.
                    CHECK(result.second <= 25);
                    CHECK(std::abs(P/(pNa + pNa2) - 1.) < 1.e-9);
                    CHECK(std::abs(x[iNa2]/x[iNa] - pNa2/pNa) < 1.e-9*pNa2/pNa);
                    CHECK(std::abs(condensed/perMole - (1. - 1./factor))
                          < 1.e-9);
                } else {
                    CHECK(condensed == 0.);
                    CHECK(P < pNa + pNa2);
                    // Na2 = 2 Na in the vapour
                    const double pa = x[iNa]/(x[iNa] + x[iNa2])*P;
                    const double pb = x[iNa2]/(x[iNa] + x[iNa2])*P;
                    CHECK(std::abs(pb*ONEATM/(pa*pa)/
                                   std::exp(2.*g[iNa] - g[iNa2]) - 1.) < 1.e-8);
                }
            }
        }

        // At the normal boiling point of the data the vapour is at one
        // atmosphere, whatever the amount of liquid.
        std::vector<double> x(4);
        double P1, P2;
        mix.equilibriumCompositionAtDensity(1156., 1., xe.data(), x.data(), P1);
        mix.equilibriumCompositionAtDensity(1156., 500., xe.data(), x.data(), P2);
        CHECK(std::abs(P1/ONEATM - 1.) < 0.01);
        CHECK(std::abs(P2/P1 - 1.) < 1.e-10);
    }

    SECTION("graphite") {
        Mixture mix(fromSpecies("C C2 C3 C(gr)"));
        const std::vector<double> xe(1, 1.);
        for (const double T : {1500., 3000., 4000.}) {
            INFO("T = " << T << " K");
            const std::vector<double> g = gibbs(mix, T);
            double vapour = 0.;
            for (int n = 1; n <= 3; ++n)
                vapour += ONEATM*std::exp(n*g[3] - g[n-1]);
            std::vector<double> x(4);
            double P;
            REQUIRE(mix.equilibriumCompositionAtDensity(
                T, 10., xe.data(), x.data(), P).first >= 0);
            CHECK(std::abs(P/vapour - 1.) < 1.e-9);
            CHECK(x[3] > 0.9);
        }
    }
}

TEST_CASE("Two metals under a gas add their vapour pressures at given density",
          "[thermodynamics][equilibrium]")
{
    // Nitrogen atoms that take no part, over sodium and magnesium that are
    // both condensed: the pressure is that of the nitrogen in the volume and
    // of the two saturated vapours.
    Mixture mix(fromSpecies(TWO_METALS));
    const int ns = mix.nSpecies();
    const std::vector<double> xe = atoms(mix, {{"N", 1.}, {"Na", 2.}, {"Mg", 2.}});
    const int iN = mix.elementIndex("N");
    double mass = 0.;
    for (int i = 0; i < mix.nElements(); ++i)
        mass += xe[i]*mix.atomicMass(i);

    for (const double T : {500., 700., 800.}) {
        for (const double rho : {1., 30.}) {
            INFO("T = " << T << " K, rho = " << rho << " kg/m^3");
            const std::vector<double> g = gibbs(mix, T);
            const double pNa = ONEATM*std::exp(
                g[mix.speciesIndex("Na(L)")] - g[mix.speciesIndex("Na")]);
            const double pMg = ONEATM*std::exp(
                g[mix.speciesIndex("Mg(cr)")] - g[mix.speciesIndex("Mg")]);
            const double pN = xe[iN]*rho/mass*RU*T;

            std::vector<double> x(ns), inGas(ns);
            double P, P2;
            REQUIRE(mix.equilibriumCompositionAtDensity(
                T, rho, xe.data(), x.data(), P).first >= 0);
            CHECK(std::abs(P/(pN + pNa + pMg) - 1.) < 1.e-9);
            CHECK(x[mix.speciesIndex("Na(L)")] > 0.);
            CHECK(x[mix.speciesIndex("Mg(cr)")] > 0.);

            // Mole fractions in each phase give the partial pressures
            REQUIRE(mix.equilibriumCompositionAtDensity(
                T, rho, xe.data(), inGas.data(), P2, IN_PHASE).first >= 0);
            CHECK(P2 == P);
            CHECK(std::abs(inGas[mix.speciesIndex("Na")]*P/pNa - 1.) < 1.e-9);
            CHECK(std::abs(inGas[mix.speciesIndex("Mg")]*P/pMg - 1.) < 1.e-9);
            CHECK(inGas[mix.speciesIndex("Na(L)")] == Approx(1.).epsilon(1e-12));
        }
    }
}

TEST_CASE("Equilibrium at given density refuses input that is not physical",
          "[thermodynamics][equilibrium]")
{
    Mixture mix(fromSpecies(GRAPHITE_AIR));
    const int ns = mix.nSpecies();
    const std::vector<double> xe = atoms(mix, {{"N", 4.}, {"O", 1.}, {"C", 2.}});
    const double NaN = std::numeric_limits<double>::quiet_NaN();
    const double Inf = std::numeric_limits<double>::infinity();

    auto refused = [&](double T, double rho, const std::vector<double>& elements) {
        std::vector<double> x(ns, 7.);
        double P = 7.;
        const std::pair<int, int> result = mix.equilibriumCompositionAtDensity(
            T, rho, elements.data(), x.data(), P);
        bool zero = (P == 0.);
        for (const double value : x)
            zero = zero && value == 0.;
        if (result.first < 0)
            CHECK(zero);
        return result.first == -1 && result.second == -1;
    };

    REQUIRE_FALSE(refused(2000., 0.1, xe));
    for (const double bad : {0., -1., NaN, Inf, -Inf}) {
        INFO("value " << bad);
        CHECK(refused(bad, 0.1, xe));
        CHECK(refused(2000., bad, xe));
    }
    std::vector<double> elements = xe;
    elements[mix.elementIndex("O")] = NaN;
    CHECK(refused(2000., 0.1, elements));
    CHECK(refused(2000., 0.1, std::vector<double>(mix.nElements(), 0.)));
    // A negative amount has no answer, as at given pressure
    elements = xe;
    elements[mix.elementIndex("C")] = -0.1;
    CHECK(refused(2000., 0.1, elements));
    // Negative amounts are not made positive by the scaling to a sum of one
    for (double& value : elements)
        value = -xe[&value - elements.data()];
    CHECK(refused(2000., 0.1, elements));

    // Carbon alone is fine, its vapour is C, C2 and C3.  The mixture is
    // still usable after the refusals.
    for (double& value : elements)
        value = 0.;
    elements[mix.elementIndex("C")] = 3.;
    CHECK_FALSE(refused(3000., 0.1, elements));
    CHECK_FALSE(refused(2000., 0.1, xe));
}

TEST_CASE("Cold air at given density follows the ideal gas law",
          "[thermodynamics][equilibrium]")
{
    // Calls that follow one another closely in temperature and pressure,
    // where the routine at given pressure would start from its last solution.
    Mixture mix(fromSpecies("N2 O2 NO N O"));
    const std::vector<double> xe = atoms(mix, {{"N", 0.79}, {"O", 0.21}});
    const double M = 0.79*mix.speciesMw(mix.speciesIndex("N2")) +
                     0.21*mix.speciesMw(mix.speciesIndex("O2"));
    std::vector<double> x(5), scaled(xe);
    for (double& value : scaled)
        value *= 3.;

    for (const double rho : {1.e-4, 2.e-4, 1.e-3, 1.1e-3, 5.e-3, 1.e-4}) {
        for (const double T : {300., 300.5, 301.}) {
            INFO("T = " << T << " K, rho = " << rho << " kg/m^3");
            double P, P3;
            REQUIRE(mix.equilibriumCompositionAtDensity(
                T, rho, xe.data(), x.data(), P).first >= 0);
            CHECK(std::abs(P/(rho*RU*T/M) - 1.) < 1.e-10);
            CHECK(std::abs(x[mix.speciesIndex("N2")] - 0.79) < 1.e-10);

            // Element fractions that do not sum to one are scaled
            REQUIRE(mix.equilibriumCompositionAtDensity(
                T, rho, scaled.data(), x.data(), P3).first >= 0);
            CHECK(std::abs(P3/P - 1.) < 1.e-12);
        }
    }
}

TEST_CASE("Equilibrium at given density with one species or no gas",
          "[thermodynamics][equilibrium]")
{
    const std::vector<double> one(1, 1.);
    std::vector<double> x(1, 7.);
    double P = -7.;

    // One gas species: the ideal gas law
    Mixture nitrogen(fromSpecies("N2"));
    REQUIRE(nitrogen.equilibriumCompositionAtDensity(
        300., 1.2, one.data(), x.data(), P).first == 0);
    CHECK(x[0] == 1.);
    CHECK(std::abs(P/(1.2*RU*300./nitrogen.speciesMw(0)) - 1.) < 1.e-12);

    // and input that is not physical is refused here too
    MultiPhaseEquilSolver solver(nitrogen);
    const double two = 2.;
    for (const double bad : {0., -1., std::numeric_limits<double>::infinity()}) {
        INFO("value " << bad);
        x[0] = P = 7.;
        CHECK(solver.equilibrateTV(bad, 1., &two, x.data(), P).first == -1);
        CHECK(x[0] == 0.);
        CHECK(P == 0.);
        x[0] = P = 7.;
        CHECK(solver.equilibrateTV(300., bad, &two, x.data(), P).first == -1);
        CHECK(x[0] == 0.);
        CHECK(P == 0.);
    }
    x[0] = P = 7.;
    CHECK(solver.equilibrateTV(-300., -0.5, &two, x.data(), P).first == -1);
    CHECK(x[0] == 0.);
    CHECK(P == 0.);
    REQUIRE(solver.equilibrateTV(300., 0.5, &two, x.data(), P).first == 0);
    CHECK(std::abs(P/(RU*300./0.5) - 1.) < 1.e-12);

    // One condensed species: no pressure
    Mixture graphite(fromSpecies("C(gr)"));
    REQUIRE(graphite.equilibriumCompositionAtDensity(
        300., 1.2, one.data(), x.data(), P).first == 0);
    CHECK(x[0] == 1.);
    CHECK(P == 0.);

    // Carbon without nitrogen where the only gas species is N2: no gas can
    // form, which is reported as a failure.
    Mixture both(fromSpecies("N2 C(gr)"));
    std::vector<double> carbon(both.nElements(), 0.), y(2, 7.);
    carbon[both.elementIndex("C")] = 1.;
    CHECK(both.equilibriumCompositionAtDensity(
        300., 1.2, carbon.data(), y.data(), P).first == -1);
    CHECK(P == 0.);
}

TEST_CASE("One species at given density needs the elements in its proportions",
          "[thermodynamics][equilibrium]")
{
    // Carbon dioxide alone at 1000 K and 1 kg/m^3.  With one atom of carbon
    // for two of oxygen it is an ideal gas of molar mass 12.011 + 2 x 15.9994
    // g/mol: 188,923.18 Pa with the gas constant of the library.
    Mixture mix(fromSpecies("CO2"));
    const double T = 1000., rho = 1.;
    const double ideal = rho/(0.012011 + 2.*0.0159994)*RU*T;
    std::vector<double> x(1, 7.);
    double P = -7.;
    REQUIRE(mix.equilibriumCompositionAtDensity(
        T, rho, atoms(mix, {{"C", 1.}, {"O", 2.}}).data(), x.data(), P).first == 0);
    CHECK(x[0] == 1.);
    CHECK(std::abs(P/ideal - 1.) < 1.e-12);
    CHECK(std::abs(P - 188923.18) < 0.01);

    // Other proportions are not carbon dioxide alone: no solution
    const std::vector<Parts> others = {
        {{"C", 1.}, {"O", 1.}}, {{"C", 1.}, {"O", 3.}}, {{"C", 2.}, {"O", 2.}},
        {{"C", 1.}}, {{"O", 1.}}};
    for (const Parts& parts : others) {
        INFO("first element " << parts[0].first << ", " << parts.size() << " given");
        x[0] = P = 7.;
        CHECK(mix.equilibriumCompositionAtDensity(
            T, rho, atoms(mix, parts).data(), x.data(), P).first == -1);
        CHECK(x[0] == 0.);
        CHECK(P == 0.);
    }

    // Rounding in the proportions passes, a part in a million does not
    for (const double sign : {1., -1.}) {
        x[0] = P = 7.;
        REQUIRE(mix.equilibriumCompositionAtDensity(T, rho,
            atoms(mix, {{"C", 1.}, {"O", 2.*(1. + sign*1.e-12)}}).data(),
            x.data(), P).first == 0);
        CHECK(x[0] == 1.);
        CHECK(std::abs(P/ideal - 1.) < 1.e-11);
        CHECK(mix.equilibriumCompositionAtDensity(T, rho,
            atoms(mix, {{"C", 1.}, {"O", 2.*(1. + sign*1.e-6)}}).data(),
            x.data(), P).first == -1);
        CHECK(x[0] == 0.);
        CHECK(P == 0.);
    }

    // The solver itself takes amounts in mol and a volume.  Large and small
    // amounts are judged alike: 2 mol of carbon with 4 mol of oxygen are
    // 2 mol of carbon dioxide, and with 2 mol of oxygen they are refused.
    MultiPhaseEquilSolver solver(mix);
    std::vector<double> moles(2);
    for (const double size : {1.e-12, 1., 1.e12}) {
        INFO("amounts times " << size);
        const double V = 3.*size;
        moles[mix.elementIndex("C")] = 2.*size;
        moles[mix.elementIndex("O")] = 4.*size;
        x[0] = P = 7.;
        REQUIRE(solver.equilibrateTV(T, V, moles.data(), x.data(), P).first == 0);
        CHECK(x[0] == 1.);
        CHECK(std::abs(P/(2.*size*RU*T/V) - 1.) < 1.e-12);
        moles[mix.elementIndex("O")] = 2.*size;
        CHECK(solver.equilibrateTV(T, V, moles.data(), x.data(), P).first == -1);
        CHECK(x[0] == 0.);
        CHECK(P == 0.);
    }

    // One solid species: no pressure, and the same rule for its elements
    Mixture carbide(fromSpecies("SiC(b)"));
    x[0] = P = 7.;
    REQUIRE(carbide.equilibriumCompositionAtDensity(T, rho,
        atoms(carbide, {{"Si", 1.}, {"C", 1.}}).data(), x.data(), P).first == 0);
    CHECK(x[0] == 1.);
    CHECK(P == 0.);
    x[0] = P = 7.;
    CHECK(carbide.equilibriumCompositionAtDensity(T, rho,
        atoms(carbide, {{"Si", 2.}, {"C", 1.}}).data(), x.data(), P).first == -1);
    CHECK(x[0] == 0.);
    CHECK(P == 0.);
}

TEST_CASE("Equilibrium at given density leaves the state of the mixture alone",
          "[thermodynamics][equilibrium]")
{
    // The call does not touch the state of the mixture.  It does replace
    // the solution that the solver holds, from which the routine at given
    // pressure starts when the state moved little: the answers of that
    // routine with calls at given density in between are those without, to
    // the accuracy of the solver.
    Mixture alone("air_11"), mixed("air_11");
    const int ns = alone.nSpecies();
    const std::vector<double> air = atoms(alone, {{"N", 0.79}, {"O", 0.21}});
    std::vector<double> xa(ns), xm(ns), other(ns);

    mixed.equilibrate(4000., ONEATM);
    const double T0 = mixed.T(), P0 = mixed.P();
    const std::vector<double> X0(mixed.X(), mixed.X()+ns);
    alone.equilibrate(4000., ONEATM);

    for (int k = 0; k < 400; ++k) {
        const double T = 3000. + 0.4*k + 2500.*(k/100);
        const double P = ONEATM*(1. + 0.01*(k % 7));
        REQUIRE(alone.equilibriumComposition(T, P, air.data(), xa.data()).first >= 0);

        // every other time close to the state that follows
        double pressure;
        const double Tv = (k % 2 ? T + 0.1 : 9000. - 10.*k);
        REQUIRE(mixed.equilibriumCompositionAtDensity(
            Tv, 1.e-3*(1 + k % 5), air.data(), other.data(),
            pressure).first >= 0);
        REQUIRE(mixed.equilibriumComposition(T, P, air.data(), xm.data()).first >= 0);

        INFO("call " << k << ", T = " << T << " K");
        for (int j = 0; j < ns; ++j)
            CHECK(std::abs(xa[j] - xm[j]) < 1.e-10);
    }

    CHECK(mixed.T() == T0);
    CHECK(mixed.P() == P0);
    for (int j = 0; j < ns; ++j)
        CHECK(mixed.X()[j] == X0[j]);
}

TEST_CASE("The solver keeps a solution at given volume as one at its pressure",
          "[thermodynamics][equilibrium]")
{
    Mixture mix(fromSpecies(GRAPHITE_AIR));
    const int ns = mix.nSpecies();
    const std::vector<double> xe = atoms(mix, {{"N", 4.}, {"O", 1.}, {"C", 5.}});
    MultiPhaseEquilSolver solver(mix);

    // One mole of atoms in a volume
    const double T = 2500., V = 0.5;
    std::vector<double> x(ns), again(ns), moles(solver.nPhases());
    double P;
    REQUIRE(solver.equilibrateTV(T, V, xe.data(), x.data(), P).first >= 0);
    CHECK(x[mix.speciesIndex("C(gr)")] > 0.);

    // The amount of gas that the solver holds fills the volume at P
    solver.phaseMoles(moles.data());
    CHECK(std::abs(moles[0]*RU*T/V/P - 1.) < 1.e-12);

    // A solve at that pressure from this solution gives it back
    REQUIRE(solver.equilibrate(T, P, xe.data(), again.data()).first >= 0);
    for (int j = 0; j < ns; ++j)
        CHECK(std::abs(again[j] - x[j]) < 1.e-10);

    // The solver is back at given pressure afterwards: another pressure
    // gives what a solver that never saw a volume gives.
    MultiPhaseEquilSolver fresh(mix);
    std::vector<double> reference(ns);
    REQUIRE(fresh.equilibrate(T, 3.*P, xe.data(), reference.data()).first >= 0);
    REQUIRE(solver.equilibrate(T, 3.*P, xe.data(), again.data()).first >= 0);
    for (int j = 0; j < ns; ++j)
        CHECK(std::abs(again[j] - reference[j]) < 1.e-10);

    // Twice the amounts in twice the volume: the same state
    std::vector<double> twice(xe);
    for (double& value : twice)
        value *= 2.;
    double P2;
    REQUIRE(solver.equilibrateTV(T, 2.*V, twice.data(), again.data(), P2).first >= 0);
    CHECK(std::abs(P2/P - 1.) < 1.e-9);
    for (int j = 0; j < ns; ++j)
        CHECK(std::abs(again[j] - x[j]) < 1.e-9);

    // A gas alone: the solver starts a solve at that pressure from the
    // solution it holds, which then needs no correction.
    Mixture air(fromSpecies("N2 O2 NO N O"));
    const std::vector<double> xa = atoms(air, {{"N", 0.79}, {"O", 0.21}});
    MultiPhaseEquilSolver gas(air);
    std::vector<double> y(5), y2(5);
    double Pa;
    REQUIRE(gas.equilibrateTV(4000., 30., xa.data(), y.data(), Pa).first >= 0);
    const std::pair<int, int> next = gas.equilibrate(4000., Pa, xa.data(), y2.data());
    CHECK(next.first >= 0);
    CHECK(next.second == 0);
    for (int j = 0; j < 5; ++j)
        CHECK(std::abs(y2[j] - y[j]) < 1.e-13);

    // Input that is not physical
    for (const double bad : {0., -1., std::numeric_limits<double>::quiet_NaN()}) {
        CHECK(solver.equilibrateTV(bad, V, xe.data(), again.data(), P2).first == -1);
        CHECK(solver.equilibrateTV(T, bad, xe.data(), again.data(), P2).first == -1);
        CHECK(P2 == 0.);
    }
}
