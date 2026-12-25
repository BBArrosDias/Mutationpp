#include "AutoRegistration.h"
#include "ElectronicPartitionTable.h"
#include "ThermoDB.h"
#include "mutation++.h"
#include <catch.hpp>
#include <cmath>
#include <limits>
#include <memory>
#include <vector>

using Mutation::Thermodynamics::ElectronicPartitionTable;
using Mutation::Thermodynamics::SpeciesListDescriptor;
using Mutation::Thermodynamics::ThermoDB;
using Mutation::Utilities::Config::Factory;

namespace {

// Every species in species.xml with more than one electronic level.
const char* const multiLevel =
    "Ar Ar+ C C+ C2 C2H C2H2 C3 C4 CH CN CN+ CO CO+ CO2 "
    "H H2 N N+ N2 N2+ NH NO NO+ O O+ O- O2 O2+ OH";

std::unique_ptr<ThermoDB> load(const char* name, const char* species)
{
    std::unique_ptr<ThermoDB> db(Factory<ThermoDB>::create(name, 0));
    REQUIRE(db->load(SpeciesListDescriptor(species)));
    return db;
}

struct Electronic {
    std::vector<double> cv, h, s;
    Electronic(ThermoDB& db, double t)
        : cv(db.species().size()), h(cv.size()), s(cv.size())
    {
        std::vector<double> total(cv.size());
        db.cp(t, t, t, t, t, nullptr, nullptr, nullptr, nullptr, cv.data());
        db.enthalpy(t, t, t, t, t, nullptr, nullptr, nullptr, nullptr, h.data(), nullptr);
        db.entropy(t, t, t, t, t, 1.e5, total.data(), nullptr, nullptr, nullptr, s.data());
    }
};

} // namespace

TEST_CASE("Consistent electronic table reproduces direct sums for all species",
          "[thermo][electronic]")
{
    const auto table = load("RRHO-Hermite", multiLevel);
    const auto direct = load("RRHO-Direct", multiLevel);
    const auto n = table->species().size();
    REQUIRE(n == 30);

    // From below the 50 K table limit to above the 50,000 K limit.
    const int points = 4000;
    for (int j = 0; j <= points; ++j) {
        const double t = 20.*std::pow(4000., double(j)/points);
        const Electronic a(*table, t), b(*direct, t);
        for (std::size_t i = 0; i < n; ++i) {
            const bool close =
                std::abs(a.cv[i]-b.cv[i]) <= 1.e-8 &&
                std::abs(a.h[i]-b.h[i]) <= 1.e-10 &&
                std::abs(a.s[i]-b.s[i]) <= 1.e-10 &&
                // Relative accuracy matters where only trace excitation
                // contributes to the vibronic mode. The bound includes
                // cancellation in the reference when excitation saturates.
                std::abs(a.cv[i]-b.cv[i]) <= 2.e-6*b.cv[i] + 1.e-14 &&
                a.cv[i] >= 0. && a.h[i] >= 0.;
            if (!close) {
                INFO(table->species()[i].name() << " at " << t << " K: Cv/R "
                     << a.cv[i] << " vs " << b.cv[i] << ", H/RT " << a.h[i]
                     << " vs " << b.h[i] << ", S/R " << a.s[i] << " vs " << b.s[i]);
                FAIL_CHECK("Electronic properties differ");
            }
        }
    }
}

TEST_CASE("Consistent electronic table is continuous and positive",
          "[thermo][electronic]")
{
    // Degeneracy and temperature in K. Low, moderate and very high first
    // levels, an unsorted list, a shifted origin, one level and no levels.
    typedef std::vector<ElectronicPartitionTable::Level> Levels;
    const std::vector<Levels> species = {
        Levels{{1., 0.}, {3., 23.6}, {5., 62.4}, {5., 14664.1}},
        Levels{{4., 0.}, {6., 27663.}, {4., 27676.}, {6., 41495.}},
        Levels{{8., 141000.}, {1., 0.}, {5., 134006.}},
        Levels{{2., 1000.}, {4., 7000.}},
        Levels{{3., 0.}},
        Levels{}};
    const int n = species.size();
    const ElectronicPartitionTable table(species);
    std::vector<ElectronicPartitionTable::Properties> a(n), b(n);
    const double inf = std::numeric_limits<double>::infinity();

    CHECK(table.firstInterpolated(0) == 0);
    for (int s = 1; s < 3; ++s) {
        INFO("species " << s);
        CHECK(table.firstInterpolated(s) > 0);
        CHECK(table.firstInterpolated(s) < table.nIntervals());
    }

    // Includes both table limits and every switch to the direct sum.
    for (int i = 0; i <= table.nIntervals(); ++i) {
        const double t = table.knot(i);
        // Straddle the knot, whose computed position is rounded.
        table.evaluate(t*(1.-1.e-14), a.data());
        table.evaluate(t*(1.+1.e-14), b.data());
        for (int s = 0; s < n; ++s) {
            INFO("knot " << i << ", T = " << t << ", species " << s);
            REQUIRE(std::abs(a[s].lnz-b[s].lnz) <= 1.e-12*(1.+std::abs(b[s].lnz)));
            REQUIRE(std::abs(a[s].energy-b[s].energy) <= 1.e-12*(1.+b[s].energy));
            REQUIRE(std::abs(a[s].cv-b[s].cv) <= 1.e-9);
        }
    }

    for (int i = 0; i < 100000; ++i) {
        const double t = 50.*std::pow(1000., (i+.5)/100000);
        table.evaluate(t, a.data());
        for (int s = 0; s < 4; ++s)
            if (!(a[s].cv > 0. && a[s].energy > 0.) && !(t < 200. && a[s].cv == 0.)) {
                INFO("T = " << t << ", species " << s << ", Cv/R = " << a[s].cv);
                FAIL_CHECK("Lost a positive heat capacity");
            }
        if (a[4].cv != 0. || a[4].energy != 0. || a[4].lnz != std::log(3.) ||
            a[5].cv != 0. || a[5].energy != 0. || a[5].lnz != 0.)
            FAIL_CHECK("Unexpected excitation at " << t);
    }

    // The shifted species keeps its energy origin.
    table.evaluate(300., a.data());
    CHECK(std::abs(a[3].energy*300. - 1000.) < 1.e-2);

    // Unphysical temperatures must not index the table.
    for (double t : {0., 1.e-300, 1.e300, inf, std::nan("")})
        table.evaluate(t, a.data());
    table.evaluate(1.e300, a.data());
    CHECK(std::abs(a[0].lnz - std::log(14.)) < 1.e-12);
}

TEST_CASE("Consistent electronic table satisfies thermodynamic identities",
          "[thermo][electronic][derivatives]")
{
    const auto db = load("RRHO-Hermite", multiLevel);
    const auto n = db->species().size();
    const double p = 1.e4;
    std::vector<double> cp(n), h(n), s(n), g(n);
    auto enthalpy = [&](double t) {
        std::vector<double> x(n);
        db->enthalpy(t, t, t, t, t, x.data(), nullptr, nullptr, nullptr, nullptr, nullptr);
        for (double& v : x) v *= t;
        return x;
    };
    auto entropy = [&](double t) {
        std::vector<double> x(n);
        db->entropy(t, t, t, t, t, p, x.data(), nullptr, nullptr, nullptr, nullptr);
        return x;
    };
    // The last two stencils straddle the table limits.
    for (double t : {120., 300., 789., 1500., 3878., 8000., 16004., 30000., 50., 50000.}) {
        db->cp(t, t, t, t, t, cp.data());
        db->gibbs(t, t, t, t, t, p, g.data(), nullptr, nullptr, nullptr, nullptr);
        h = enthalpy(t);
        s = entropy(t);
        for (double step : {1.e-4*t, 1.e-5*t}) {
            const auto hp = enthalpy(t+step), hm = enthalpy(t-step);
            const auto sp = entropy(t+step), sm = entropy(t-step);
            for (std::size_t i = 0; i < n; ++i) {
                INFO(db->species()[i].name() << " at " << t << " K, step " << step);
                // Formation enthalpies up to 2e5 K limit the enthalpy slope.
                CHECK(std::abs((hp[i]-hm[i])/(2.*step)-cp[i]) <= 1.e-7*cp[i] + 1.e-10*2.e5/step);
                CHECK(std::abs(t*(sp[i]-sm[i])/(2.*step)-cp[i]) <= 1.e-7*cp[i] + 1.e-9);
                CHECK(std::abs(g[i]-(h[i]/t-s[i])) <= 1.e-13*(std::abs(h[i]/t)+std::abs(s[i])));
            }
        }
    }
}

TEST_CASE("Consistent electronic table recovers temperatures from energy",
          "[thermo][electronic][state]")
{
    // The ChemNonEqTTv solver limits these inputs, independently of the
    // database. RRHO-Direct fails identically at Tv = 55 K, where the vibronic
    // energy is below the solver tolerance, and from twice the target
    // temperature at some states above 20,000 K.
    for (const char* model : {"ChemNonEq1T", "ChemNonEqTTv"}) {
        Mutation::MixtureOptions opts("air_11");
        opts.setThermodynamicDatabase("RRHO-Hermite");
        opts.setStateModel(model);
        Mutation::Mixture mix(opts);
        const int n = mix.nSpecies(), nt = mix.nEnergyEqns();
        std::vector<double> rho(n), e(n*nt);
        const double states[][2] = {
            {60., 200.}, {300., 300.}, {789., 650.}, {2071., 3878.},
            {9000., 4000.}, {6000., 12000.}, {16004.21355, 15000.}, {45000., 40000.}};
        for (const auto& target : states) {
            // Mostly molecules below 2000 K, dissociated and ionized above.
            const bool hot = target[0] > 2000.;
            for (double& r : rho) r = 0.;
            auto add = [&](const char* name, double c) {
                const int i = mix.speciesIndex(name);
                rho.at(i) = c*mix.speciesMw(i);
            };
            add("N2", hot ? .3 : .78);
            add("O2", hot ? .05 : .21);
            add("NO", .01);
            add("N", hot ? .4 : 1.e-12);
            add("O", hot ? .2 : 1.e-12);
            add("N+", hot ? .02 : 0.);
            add("e-", hot ? .02 : 0.);
            mix.setState(rho.data(), target, 1);
            mix.getEnergiesMass(e.data());
            std::vector<double> energy(nt, 0.);
            for (int j = 0; j < nt; ++j)
                for (int i = 0; i < n; ++i)
                    energy[j] += rho[i]*e[j*n+i];
            for (double factor : {.5, .9, 1.1, 1.5}) {
                const double guess[] = {factor*target[0], factor*target[1]};
                mix.setState(rho.data(), guess, 1);
                mix.setState(rho.data(), energy.data(), 0);
                INFO(model << ", T = " << target[0] << ", start factor " << factor);
                CHECK(std::abs(mix.T()/target[0]-1.) < 1.e-9);
                if (nt == 2)
                    CHECK(std::abs(mix.Tv()/target[1]-1.) < 1.e-6);
            }
        }
    }
}
