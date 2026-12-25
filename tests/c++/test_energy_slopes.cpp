#include "AutoRegistration.h"
#include "Configuration.h"
#include "Constants.h"
#include "ThermoDB.h"
#include "mutation++.h"
#include <catch.hpp>
#include <algorithm>
#include <cmath>
#include <memory>
#include <limits>
#include <vector>

TEST_CASE("NASA-9 nitrogen selects the upper polynomial at internal breakpoints",
          "[thermo][derivatives][nasa9]")
{
    using Mutation::Thermodynamics::SpeciesListDescriptor;
    using Mutation::Thermodynamics::ThermoDB;
    using Mutation::Utilities::Config::Factory;
    std::unique_ptr<ThermoDB> db(Factory<ThermoDB>::create("NASA-9", 0));
    REQUIRE(db->load(SpeciesListDescriptor("N2")));
    REQUIRE(db->species().size() == 1);
    auto cp = [&](double t) {
        double value;
        db->cp(t, t, t, t, t, &value);
        return value;
    };
    auto h = [&](double t) {
        double value;
        db->enthalpy(t, t, t, t, t, &value, nullptr, nullptr, nullptr, nullptr, nullptr);
        return value;
    };
    // Independent evaluations of both interval limits from the N2 coefficients
    // in data/thermo/nasa9.dat (40267651), in units of Cp/R and H/(RT).
    struct Boundary { double t, cpLeft, cpRight, hLeft, hRight; };
    const Boundary boundaries[] = {
        {1000., 3.932455561970, 3.932455570436, 2.581303600027, 2.581303600493},
        {6000., 4.619144166834, 4.619144462398, 4.127621824227, 4.127621659702}
    };
    for (const auto& b : boundaries) {
        INFO("T = " << b.t);
        const double left = std::nextafter(b.t, 0.);
        const double right = std::nextafter(b.t, std::numeric_limits<double>::infinity());
        // Resolve even the smallest tabulation jump while allowing rounding.
        CHECK(std::abs(cp(left)-b.cpLeft) < 2.e-11);
        CHECK(std::abs(h(left)-b.hLeft) < 2.e-11);
        for (double t : {b.t, right}) {
            CHECK(std::abs(cp(t)-b.cpRight) < 2.e-11);
            CHECK(std::abs(h(t)-b.hRight) < 2.e-11);
        }
        // Keep each derivative stencil strictly within its own interval.
        for (double sign : {-1., 1.}) {
            for (double fraction : {1.e-4, 1.e-5}) {
                const double step = fraction*b.t;
                const double t = b.t + sign*2.*step;
                const double slope = ((t+step)*h(t+step)-(t-step)*h(t-step))/(2.*step);
                CHECK(std::abs(slope-cp(t)) < 1.e-7);
            }
        }
    }
}

TEST_CASE("NASA-9 heat capacities are constant above the end of the fits",
          "[thermo][derivatives][nasa9]")
{
    using Mutation::Thermodynamics::SpeciesListDescriptor;
    using Mutation::Thermodynamics::ThermoDB;
    using Mutation::Utilities::Config::Factory;
    // The last fits of a group hold up to and including the temperature end.
    // Independent evaluation of the coefficients of one species there from
    // data/thermo/nasa9.dat (40267651) with 40 digits.
    struct Group { const char* list; double end; const char* name; double cp, h, s; };
    const Group groups[] = {
        {"e- N+ O+ NO+ N2+ O2+ N O NO N2 O2", 20000., "N2",
         7.273146750000, 5.906075710961, 42.770096566811},
        {"H2O C2H SiO SiO2 SiC TiO2 MoO2 MoO3", 6000., "H2O",
         7.523511413809, 1.324130120084, 39.498803872864},
        {"K2+", 3000., "K2+", 3.278625932000, 24.898371226511, 41.714449513430}
    };
    for (const Group& group : groups) {
        std::unique_ptr<ThermoDB> db(Factory<ThermoDB>::create("NASA-9", 0));
        REQUIRE(db->load(SpeciesListDescriptor(group.list)));
        const std::size_t n = db->species().size();
        std::size_t k = 0;
        while (k < n && db->species()[k].name() != group.name) ++k;
        REQUIRE(k < n);
        struct Values { std::vector<double> cp, h, s, g; };
        auto at = [&](double t) {
            const std::vector<double> zero(n);
            Values v {zero, zero, zero, zero};
            db->cp(t, t, t, t, t, v.cp.data());
            db->enthalpy(t, t, t, t, t, v.h.data(), nullptr, nullptr, nullptr, nullptr, nullptr);
            db->entropy(t, t, t, t, t, Mutation::ONEATM, v.s.data(), nullptr, nullptr, nullptr, nullptr);
            db->gibbs(t, t, t, t, t, Mutation::ONEATM, v.g.data(), nullptr, nullptr, nullptr, nullptr);
            return v;
        };
        const double end = group.end;
        const Values last = at(end);
        CHECK(std::abs(last.cp[k]-group.cp) < 2.e-11);
        CHECK(std::abs(last.h[k]-group.h) < 2.e-11);
        CHECK(std::abs(last.s[k]-group.s) < 2.e-11);

        const double next = std::nextafter(end, std::numeric_limits<double>::infinity());
        for (double t : {next, 1.25*end, 1.65*end, 2.5*end, 10.*end}) {
            const Values v = at(t);
            for (std::size_t i = 0; i < n; ++i) {
                INFO(db->species()[i].name() << " at " << t << " K");
                CHECK(std::abs(v.cp[i]-last.cp[i]) < 1.e-13);
                CHECK(std::abs(v.h[i]-(last.h[i]*end+last.cp[i]*(t-end))/t) < 1.e-11);
                CHECK(std::abs(v.s[i]-last.s[i]-last.cp[i]*std::log(t/end)) < 1.e-11);
                CHECK(std::abs(v.g[i]-(v.h[i]-v.s[i])) < 1.e-11);
                // The database still reports where its fits end.
                CHECK(db->speciesThermoValidAtT(i, end));
                CHECK_FALSE(db->speciesThermoValidAtT(i, t));
            }
        }
    }
}

TEST_CASE("NASA-9 gases above the end of their fits agree with summed levels",
          "[thermo][nasa9]")
{
    using Mutation::Thermodynamics::SpeciesListDescriptor;
    using Mutation::Thermodynamics::ThermoDB;
    using Mutation::Utilities::Config::Factory;
    // The fits of these gases end at 6000 K, where the databases differ by up to 10%
    for (const char* name : {"H2O", "HCN", "C2H"}) {
        std::unique_ptr<ThermoDB> fit(Factory<ThermoDB>::create("NASA-9", 0));
        std::unique_ptr<ThermoDB> levels(Factory<ThermoDB>::create("RRHO-Direct", 0));
        REQUIRE(fit->load(SpeciesListDescriptor(name)));
        REQUIRE(levels->load(SpeciesListDescriptor(name)));
        for (double t : {7000., 8000., 10000., 12000., 15000., 20000., 33000.}) {
            INFO(name << " at " << t << " K");
            double a, b;
            fit->cp(t, t, t, t, t, &a);
            levels->cp(t, t, t, t, t, &b);
            CHECK(std::abs(a/b-1.) < .11);
        }
    }
}

TEST_CASE("The energy of every NASA-9 gas rises with temperature above its fits",
          "[thermo][nasa9]")
{
    using Mutation::Thermodynamics::SpeciesListDescriptor;
    using Mutation::Thermodynamics::ThermoDB;
    using Mutation::Utilities::Config::Factory;
    std::unique_ptr<ThermoDB> db(Factory<ThermoDB>::create("NASA-9", 0));
    REQUIRE(db->load(SpeciesListDescriptor(
        "{gases with e-, Ag, Al, Ar, B, Ba, Be, Br, C, Ca, Cd, Cl, Co, Cr, Cs, Cu, "
        "D, F, Fe, Ga, Ge, H, He, Hg, I, In, K, Kr, Li, Mg, Mn, Mo, N, Na, Nb, Ne, "
        "Ni, O, P, Pb, Rb, Rn, S, Sc, Si, Sn, Sr, Ta, Ti, U, V, W, Xe, Zn, Zr}")));
    const std::size_t n = db->species().size();
    REQUIRE(n > 1000);
    std::vector<double> cp(n);
    for (double t : {6500., 10000., 15000., 20000., 33000., 60000.}) {
        db->cp(t, t, t, t, t, cp.data());
        for (std::size_t i = 0; i < n; ++i) {
            if (db->speciesThermoValidAtT(i, t)) continue;
            INFO(db->species()[i].name() << " at " << t << " K");
            // The specific heat at constant volume is Cp/R - 1
            CHECK(cp[i] > 1.);
        }
    }
}

TEST_CASE("NASA-7 heat capacities are constant above the end of the data",
          "[thermo][derivatives][nasa7]")
{
    using Mutation::Thermodynamics::SpeciesListDescriptor;
    using Mutation::Thermodynamics::ThermoDB;
    using Mutation::Utilities::Config::Factory;
    // The data of a group hold up to and including the temperature end.
    // Independent evaluation of the coefficients of one species there from
    // data/thermo/nasa7.dat (40267651) with 50 digits.
    struct Group { const char* list; double end; const char* name; double cp, h, s; };
    const Group groups[] = {
        {"e- N+ O+ NO+ N2+ O2+ N O NO N2 O2", 6000., "N2",
         4.60567383016, 4.127884450232, 35.23832938507},
        {"CCL BHF2", 5000., "CCL", 4.8533712975, 14.75092598542, 39.53353704208},
        {"CI", 3500., "CI", 4.817534222777, 23.90105084178, 40.51709215354},
        // Solid aluminium has one polynomial, with zeros for the other
        {"\"AL(cr) REF ELEME\"", 933.61, "AL(cr) REF ELEME",
         4.095711228604, 2.338472118963, 7.214393387829},
        // No upper range either, but a second polynomial which is kept there
        {"HgO(cr)", 1000., "HgO(cr)", 7.1457266, -6.358639101833, 16.08984343002}
    };
    for (const Group& group : groups) {
        INFO("Species: " << group.list);
        std::unique_ptr<ThermoDB> db(Factory<ThermoDB>::create("NASA-7", 0));
        REQUIRE(db->load(SpeciesListDescriptor(group.list)));
        const std::size_t n = db->species().size();
        std::size_t k = 0;
        while (k < n && db->species()[k].name() != group.name) ++k;
        REQUIRE(k < n);
        struct Values { std::vector<double> cp, h, s, g; };
        auto at = [&](double t) {
            const std::vector<double> zero(n);
            Values v {zero, zero, zero, zero};
            db->cp(t, t, t, t, t, v.cp.data());
            db->enthalpy(t, t, t, t, t, v.h.data(), nullptr, nullptr, nullptr, nullptr, nullptr);
            db->entropy(t, t, t, t, t, Mutation::ONEATM, v.s.data(), nullptr, nullptr, nullptr, nullptr);
            db->gibbs(t, t, t, t, t, Mutation::ONEATM, v.g.data(), nullptr, nullptr, nullptr, nullptr);
            return v;
        };
        const double end = group.end;
        const Values last = at(end);
        CHECK(std::abs(last.cp[k]-group.cp) < 2.e-11);
        CHECK(std::abs(last.h[k]-group.h) < 2.e-11);
        CHECK(std::abs(last.s[k]-group.s) < 2.e-11);

        const double next = std::nextafter(end, std::numeric_limits<double>::infinity());
        for (double t : {next, 1.25*end, 1.65*end, 2.5*end, 10.*end}) {
            const Values v = at(t);
            for (std::size_t i = 0; i < n; ++i) {
                INFO(db->species()[i].name() << " at " << t << " K");
                CHECK(v.cp[i] > 1.);
                CHECK(std::abs(v.cp[i]-last.cp[i]) < 1.e-13);
                CHECK(std::abs(v.h[i]-(last.h[i]*end+last.cp[i]*(t-end))/t) < 1.e-11);
                CHECK(std::abs(v.s[i]-last.s[i]-last.cp[i]*std::log(t/end)) < 1.e-11);
                CHECK(std::abs(v.g[i]-(v.h[i]-v.s[i])) < 1.e-11);
                // The database still reports where its data end.
                CHECK(db->speciesThermoValidAtT(i, end));
                CHECK_FALSE(db->speciesThermoValidAtT(i, t));
            }
        }
    }
}

TEST_CASE("NASA-7 entries with unusual temperature limits keep their data",
          "[thermo][nasa7]")
{
    using Mutation::Thermodynamics::SpeciesListDescriptor;
    using Mutation::Thermodynamics::ThermoDB;
    using Mutation::Utilities::Config::Factory;
    std::unique_ptr<ThermoDB> db(Factory<ThermoDB>::create("NASA-7", 0));
    REQUIRE(db->load(SpeciesListDescriptor(
        "\"AL(cr) REF ELEME\" \"S(L) REF ELEMENT\"")));
    REQUIRE(db->species().size() == 2);
    const std::size_t al = (db->species()[0].name() == "AL(cr) REF ELEME" ? 0 : 1);
    const std::size_t s = 1 - al;
    auto cp = [&](double t, std::size_t i) {
        double value[2];
        db->cp(t, t, t, t, t, value);
        return value[i];
    };
    auto h = [&](double t, std::size_t i) {
        double value[2];
        db->enthalpy(t, t, t, t, t, value, nullptr, nullptr, nullptr, nullptr, nullptr);
        return value[i];
    };
    // The one polynomial of solid aluminium is unchanged below its end
    CHECK(std::abs(cp(900., al)-3.999593131687) < 2.e-11);
    CHECK(std::abs(cp(933.60, al)-4.095682335305) < 2.e-11);
    CHECK(std::abs(h(933.60, al)-2.338453296934) < 2.e-11);

    // The line of liquid sulfur contains tabs. Until M1.39 its limits could
    // not be read: it was never valid and kept its upper polynomial at every
    // temperature, 0.6185439744 at 8000 K. Its limits are 388.36 and 5000 K,
    // so the heat capacity of 5000 K now holds above. The values at 1000 K
    // are the same as before.
    for (double t : {300., 8000.})
        CHECK_FALSE(db->speciesThermoValidAtT(s, t));
    for (double t : {1000., 5000.})
        CHECK(db->speciesThermoValidAtT(s, t));
    CHECK(std::abs(cp(1000., s)-3.7920187579) < 2.e-11);
    CHECK(std::abs(h(1000., s)-3.003112157047) < 2.e-11);
    CHECK(std::abs(cp(8000., s)-3.7965208875) < 2.e-11);
    CHECK(std::abs(h(8000., s)-3.708501504167) < 2.e-11);
}

TEST_CASE("NASA-7 gases keep their heat capacity above the end of their data",
          "[thermo][nasa7]")
{
    using Mutation::Thermodynamics::Element;
    using Mutation::Thermodynamics::SpeciesListDescriptor;
    using Mutation::Thermodynamics::ThermoDB;
    using Mutation::Utilities::Config::Factory;
    std::string elements;
    for (const Element& element : Element::database())
        elements += (elements.empty() ? "" : ", ") + element.name();
    std::unique_ptr<ThermoDB> db(Factory<ThermoDB>::create("NASA-7", 0));
    REQUIRE(db->load(SpeciesListDescriptor("{gases with " + elements + "}")));
    const std::size_t n = db->species().size();
    REQUIRE(n > 1800);

    // The end of the data of each gas
    std::vector<double> end(n, 0.);
    std::size_t found = 0;
    for (std::size_t i = 0; i < n; ++i)
        for (double t : {6000., 5000., 4000., 3500., 3000., 2500., 2000., 1500.})
            if (db->speciesThermoValidAtT(i, t) && !db->speciesThermoValidAtT(i, 1.0001*t)) {
                end[i] = t;
                ++found;
            }
    CHECK(found > n - 20);

    std::vector<double> last(n), cp(n);
    for (double t : {6000., 5000., 4000., 3500., 3000., 2500., 2000., 1500.}) {
        db->cp(t, t, t, t, t, cp.data());
        for (std::size_t i = 0; i < n; ++i)
            if (end[i] == t) last[i] = cp[i];
    }
    // Every gas has a heat capacity at the end of its data. Until M1.38
    // three had none, because their exponents are written with D.
    std::size_t unusable = 0;
    for (std::size_t i = 0; i < n; ++i)
        unusable += (end[i] > 0. && !(last[i] > 1.));
    CHECK(unusable == 0);

    for (double t : {6500., 10000., 15000., 20000., 33000., 60000.}) {
        db->cp(t, t, t, t, t, cp.data());
        for (std::size_t i = 0; i < n; ++i) {
            if (!(end[i] > 0.) || end[i] >= t || !(last[i] > 1.)) continue;
            INFO(db->species()[i].name() << " at " << t << " K");
            // The specific heat at constant volume is Cp/R - 1
            CHECK(cp[i] > 1.);
            CHECK(cp[i] == last[i]);
        }
    }
}

TEST_CASE("NASA-7 air recovers its temperature from its energy above 6000 K",
          "[thermo][nasa7][state]")
{
    struct Directory {
        std::string previous = Mutation::GlobalOptions::workingDirectory();
        Directory() { Mutation::GlobalOptions::workingDirectory(TEST_DATA_FOLDER); }
        ~Directory() { Mutation::GlobalOptions::workingDirectory(previous); }
    } directory;
    for (const char* name : {"air5_NASA-7_ChemNonEq1T", "air11_NASA-7_ChemNonEq1T"}) {
        Mutation::Mixture mix {Mutation::MixtureOptions(name)};
        std::vector<double> rho(mix.nSpecies());
        for (double t : {5000., 7000., 10000., 12000., 15000., 20000.}) {
            INFO(name << " at " << t << " K");
            mix.equilibrate(t, 1.e4);
            mix.densities(rho.data());
            double energy = mix.mixtureEnergyMass()*mix.density();
            CHECK(mix.mixtureFrozenCvMass() > 0.);
            double other = 3000.;
            mix.setState(rho.data(), &other, 1);
            mix.setState(rho.data(), &energy, 0);
            CHECK(std::abs(mix.T()/t-1.) < 1.e-8);
        }
    }
}

TEST_CASE("Air species energies differentiate to frozen heat capacities",
          "[thermo][air11][derivatives]")
{
    using Mutation::Thermodynamics::SpeciesListDescriptor;
    using Mutation::Thermodynamics::ThermoDB;
    using Mutation::Utilities::Config::Factory;

    for (const char* name : {"RRHO-Direct", "RRHO-Hermite", "NASA-9"}) {
        INFO("Database: " << name);
        std::unique_ptr<ThermoDB> db(Factory<ThermoDB>::create(name, 0));
        REQUIRE(db->load(SpeciesListDescriptor("e- N+ O+ NO+ N2+ O2+ N O NO N2 O2")));
        const auto n = db->species().size();
        REQUIRE(n == 11);
        std::vector<double> cp(n);
        auto energy = [&](double t) {
            std::vector<double> e(n);
            db->enthalpy(t, t, t, t, t, e.data(), nullptr, nullptr, nullptr, nullptr, nullptr);
            for (double& value : e)
                value = t * (value - 1.); // molar internal energy / R, in K
            return e;
        };

        // Stay inside NASA intervals. Both centered steps must agree, including
        // at high temperature where tabulated electronic moments lose slope accuracy.
        for (double t : {500., 5000., 8000., 16000.}) {
            INFO("T [K] = " << t);
            db->cp(t, t, t, t, t, cp.data());
            for (double h : {1.e-4*t, 1.e-5*t}) {
                const auto plus = energy(t+h);
                const auto minus = energy(t-h);
                for (std::size_t i = 0; i < n; ++i) {
                    INFO(db->species()[i].name() << ", step [K] = " << h);
                    REQUIRE(db->speciesThermoValidAtT(i, t-h));
                    REQUIRE(db->speciesThermoValidAtT(i, t+h));
                    const double cv = cp[i] - 1.;
                    const double slope = (plus[i]-minus[i])/(2*h);
                    REQUIRE(std::isfinite(cv));
                    REQUIRE(std::isfinite(slope));
                    REQUIRE(cv > 0.);
                    // Allow centered truncation and cancellation of formation energies.
                    CHECK(std::abs(slope-cv) <= 1.e-8 + 1.e-7*cv);
                }
            }
        }
    }
}
