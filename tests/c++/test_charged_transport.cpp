#include "mutation++.h"
#include <catch.hpp>
#include <Eigen/Dense>
#include <cmath>
#include <string>

using namespace Mutation;

TEST_CASE("Charged air transport from neutral startup through trace ionization",
          "[transport][electrons]")
{
    for (const char* model : {"ChemNonEq1T", "ChemNonEqTTv"}) {
        INFO(model);
        MixtureOptions options("air_11");
        options.setStateModel(model);
        Mixture air(options);
        const int n = air.nSpecies();
        const int n2 = air.speciesIndex("N2"), o2 = air.speciesIndex("O2");
        const int ion = air.speciesIndex("NO+"), electron = air.speciesIndex("e-");
        Eigen::VectorXd grad = Eigen::VectorXd::Zero(n), v(n), rho(n);
        grad[n2] = 1.;
        grad[o2] = -1.;
        const double T[] = {5000., 4000.}; // K, second entry used only for 2T
        double traceField = 0.;
        for (double f : {0., 1.e-30, 1.e-15, 1.e-10, 1.e-6, 1.e-3, 0.}) {
            INFO(f);
            // One mol/m³, equal number densities of electrons and NO+.
            rho.setZero();
            rho[n2] = (.79-2*f)*air.speciesMw(n2);
            rho[o2] = .21*air.speciesMw(o2);
            rho[ion] = f*air.speciesMw(ion);
            rho[electron] = f*air.speciesMw(electron);
            air.setState(rho.data(), T, 1);
            const Eigen::MatrixXd D = air.diffusionMatrix();
            REQUIRE(D.allFinite());
            const Eigen::Map<const Eigen::VectorXd> y(air.Y(), n);
            CHECK(std::abs(y.dot(D*grad)) < 1.e-12);
            double field = 0.;
            air.stefanMaxwell(grad.data(), v.data(), field);
            REQUIRE(v.allFinite());
            REQUIRE(std::isfinite(field));
            CHECK(std::abs(y.dot(v)) < 1.e-12);
            const double sigma = air.electricConductivity();
            REQUIRE(std::isfinite(sigma));
            if (f == 0.) {
                CHECK(field == 0.);
                CHECK(sigma == 0.);
            } else {
                CHECK(sigma > 0.);
                // Equal carrier concentrations imply equal velocities at zero current.
                CHECK(std::abs(v[ion]-v[electron]) < 1.e-11);
                if (f == 1.e-30) traceField = field;
                if (f <= 1.e-10)
                    CHECK(std::abs(field-traceField) < 1.e-7);
            }
        }
    }
}

TEST_CASE("Frozen conductivity agrees with separate modes after state changes",
          "[transport][electrons]")
{
    for (const char* name : {"air_5", "air_11", "Mars_19"}) {
        INFO(name);
        MixtureOptions opts(name);
        opts.setStateModel("ChemNonEqTTv");
        Mixture mix(opts);
        Eigen::VectorXd rho(mix.nSpecies());
        for (double Te : {4000., 9000., 4000.}) {
            mix.equilibrate(Te, Te == 4000. ? 101325. : 1200.);
            mix.densities(rho.data());
            const double T[] = {5000., Te};
            mix.setState(rho.data(), T, 1);
            double lambda[2];
            mix.frozenThermalConductivityVector(lambda);
            const double trans = mix.heavyThermalConductivity()
                               + mix.rotationalThermalConductivity();
            const double internal = mix.electronThermalConductivity()
                                  + mix.vibrationalThermalConductivity()
                                  + mix.electronicThermalConductivity();
            REQUIRE(std::isfinite(lambda[0]));
            REQUIRE(std::isfinite(lambda[1]));
            CHECK(lambda[0] > 0.);
            CHECK(lambda[1] > 0.);
            CHECK(std::abs(lambda[0]-trans) <= 1.e-14+1.e-12*trans);
            CHECK(std::abs(lambda[1]-internal) <= 1.e-14+1.e-12*internal);
        }
    }
}

TEST_CASE("Electron conductivity is isotropic without a magnetic field",
          "[transport][electrons]")
{
    Mixture air("air_11");
    air.equilibrate(9000., 101325.);
    REQUIRE(air.getBField() == 0.);
    for (int order : {2,3}) {
        const double sigma = air.electricConductivity(order);
        const Eigen::Vector3d tensor = air.electricConductivityB(order);
        REQUIRE(tensor.allFinite());
        REQUIRE(sigma > 0.);
        CHECK(std::abs(tensor[0]-sigma) < 1.e-11*sigma);
        CHECK(std::abs(tensor[1]-sigma) < 1.e-11*sigma);
        CHECK(std::abs(tensor[2]) < 1.e-11*sigma);
    }
}

TEST_CASE("Air transport stays finite on a heating and cooling trajectory",
          "[transport][electrons]")
{
    for (auto name : {"air_5", "air_11"}) for (auto model : {"ChemNonEq1T", "ChemNonEqTTv"}) {
        INFO(name);
        INFO(model);
        MixtureOptions options(name);
        options.setStateModel(model);
        Mixture mix(options);
        const int n = mix.nSpecies();
        const int a = mix.speciesIndex("N2"), b = mix.speciesIndex("O2");
        Eigen::VectorXd rho(n), v(n), grad(n), lambda(mix.nEnergyEqns());
        for (double p : {100., 101325.}) {
            INFO(p);
            for (double T : {300., 1500., 4000., 9000., 15000., 4000., 300.}) {
                INFO(T);
                mix.equilibrate(T,p);
                mix.densities(rho.data());
                // Set partial densities in kg/m³, with Tv = 0.8 T in 2T mode.
                const double temperatures[] = {T, .8*T};
                mix.setState(rho.data(),temperatures,1);
                const double mu = mix.viscosity();
                REQUIRE(std::isfinite(mu));
                CHECK(mu > 0.);
                mix.frozenThermalConductivityVector(lambda.data());
                REQUIRE(lambda.allFinite());
                CHECK(lambda.minCoeff() > 0.);
                REQUIRE(mix.diffusionMatrix().allFinite());
                grad.setZero();
                grad[a] = std::min(mix.X()[a],mix.X()[b]);
                grad[b] = -grad[a];
                double field = 0.;
                mix.stefanMaxwell(grad.data(),v.data(),field);
                REQUIRE(v.allFinite());
                REQUIRE(std::isfinite(field));
                double flux = 0., current = 0., magnitude = 0.;
                for (int j = 0; j < n; ++j) {
                    flux += mix.Y()[j]*v[j];
                    const double term = mix.X()[j]*mix.speciesCharge(j)*v[j]/Mutation::QE;
                    current += term;
                    magnitude += std::abs(term);
                }
                CHECK(std::abs(flux) <= 1.e-12);
                // Current divided by number density and elementary charge (m/s).
                CHECK(std::abs(current) <= 1.e-18+1.e-9*magnitude);
            }
        }
    }
}

TEST_CASE("Transport follows small electron density changes at constant temperature",
          "[transport][electrons]")
{
    MixtureOptions options("air_11");
    options.setStateModel("ChemNonEq1T");
    Mixture air(options);
    const int n = air.nSpecies();
    const int electron = air.speciesIndex("e-"), ion = air.speciesIndex("N+");
    const int atom = air.speciesIndex("N");

    struct State { double T, p, x; }; // K, Pa, electron mole fraction
    for (const State& s : {State{15415., 8174., .0714}, State{24891., 4.e5, .495}}) {
        INFO("T = " << s.T);
        auto density = [&](double change) {
            const double c = s.p/(RU*s.T); // mol/m³
            const double electrons = c*s.x*(1.+change);
            Eigen::VectorXd rho = Eigen::VectorXd::Zero(n);
            rho[electron] = electrons*air.speciesMw(electron);
            rho[ion] = electrons*air.speciesMw(ion);
            rho[atom] = c*(1.-2.*s.x)*air.speciesMw(atom);
            return rho;
        };
        auto properties = [&](const Eigen::VectorXd& rho, double T) {
            air.setState(rho.data(), &T, 1);
            return Eigen::Vector4d(air.frozenThermalConductivity(), air.viscosity(),
                air.electricConductivity(3), air.electronThermalDiffusionRatio(3));
        };
        for (double change : {1.e-6, 1.e-4, 1.e-3, 1.e-2}) {
            INFO("change = " << change);
            // Once directly after the unchanged state, once after a colder one
            const Eigen::Vector4d reference = properties(density(0.), s.T);
            const Eigen::Vector4d direct = properties(density(change), s.T);
            properties(density(0.), 9000.);
            const Eigen::Vector4d fresh = properties(density(change), s.T);
            for (int k = 0; k < 4; ++k) {
                INFO("property " << k);
                CHECK(direct[k] == fresh[k]);
                CHECK(direct[k] != reference[k]);
            }
        }
    }
}

TEST_CASE("Air 11 with no carriers matches Air 5 transport", "[transport][electrons]")
{
    Mixture neutral("air_5"), charged("air_11");
    const char* names[] = {"N", "O", "NO", "N2", "O2"};
    const double mole[] = {.04, .08, .02, .72, .14};
    const double T = 3500.;
    auto sample = [&](Mixture& m) {
        Eigen::VectorXd rho = Eigen::VectorXd::Zero(m.nSpecies());
        Eigen::VectorXd drive = rho, v = rho;
        for (int i = 0; i < 5; ++i) {
            const int j = m.speciesIndex(names[i]);
            rho[j] = mole[i]*m.speciesMw(j);
        }
        m.setState(rho.data(), &T, 1);
        drive[m.speciesIndex("N2")] = 1.;
        drive[m.speciesIndex("O2")] = -1.;
        double field = 0.;
        m.stefanMaxwell(drive.data(),v.data(),field);
        const Eigen::VectorXd fick = m.diffusionMatrix()*drive;
        Eigen::VectorXd result(12);
        result[0] = m.viscosity();
        result[1] = m.frozenThermalConductivity();
        for (int i = 0; i < 5; ++i) {
            result[i+2] = v[m.speciesIndex(names[i])];
            result[i+7] = fick[m.speciesIndex(names[i])];
        }
        return result;
    };
    const auto a = sample(neutral), b = sample(charged);
    REQUIRE(a.allFinite());
    REQUIRE(b.allFinite());
    for (int i = 0; i < a.size(); ++i) {
        INFO(i);
        CHECK(std::abs(a[i]-b[i]) < 1.e-12+1.e-9*std::abs(a[i]));
    }
}

TEST_CASE("Stefan Maxwell across a neutral to ionized 1T face",
          "[transport][air11]")
{
    MixtureOptions opts("air_11");
    opts.setStateModel("ChemNonEq1T");
    Mixture air(opts);
    const int n = air.nSpecies(), e = air.speciesIndex("e-");
    const int ion = air.speciesIndex("NO+");
    Eigen::VectorXd base = Eigen::VectorXd::Zero(n), delta = base;
    base[air.speciesIndex("N2")] = .79;
    base[air.speciesIndex("O2")] = .21;
    // Keep N:O and charge fixed as NO+ and electrons appear.
    delta[air.speciesIndex("N2")] = -1.29;
    delta[air.speciesIndex("O2")] = -.71;
    delta[e] = delta[ion] = 1.;
    const double T = 6000., p = 10000., dx = 1.e-4; // K, Pa, m
    for (double f : {1.e-25, 1.e-15, 1.e-9, 1.e-5, 1.e-3}) {
        INFO(f);
        Eigen::VectorXd drive = (f/dx)*delta, rho(n), v(n), reverse(n);
        for (double w : {0., .5, 1.}) {
            INFO(w);
            for (int j = 0; j < n; ++j)
                rho[j] = (base[j]+w*f*delta[j])*air.speciesMw(j)*p/(RU*T);
            air.setState(rho.data(), &T, 1);
            double field, opposite;
            air.stefanMaxwell(drive.data(), v.data(), field);
            drive *= -1.;
            air.stefanMaxwell(drive.data(), reverse.data(), opposite);
            drive *= -1.;
            REQUIRE(v.allFinite());
            REQUIRE(std::isfinite(field));
            CHECK((v+reverse).norm() <= 1.e-12*(1.+v.norm()));
            CHECK(std::abs(field+opposite) <= 1.e-12*(1.+std::abs(field)));
            CHECK(std::abs(rho.dot(v)) <= 1.e-12*rho.sum()+1.e-12*rho.dot(v.cwiseAbs()));
            if (w == 0.) {
                CHECK(field == 0.);
                CHECK(v[e] == 0.);
                CHECK(v[ion] == 0.);
            } else {
                CHECK(drive.dot(v) < 0.);
                CHECK(v[e] < 0.);
                CHECK(std::abs(v[e]-v[ion]) < 1.e-9*std::abs(v[e]));
            }
        }
    }
}

TEST_CASE("Direct binary mass flux remains finite at pure endpoints",
          "[transport][massflux]")
{
    for (const char* descriptor : {"N2 O2", "O2 N2"}) {
        MixtureOptions opts;
        opts.setStateModel("ChemNonEq1T");
        opts.setThermodynamicDatabase("RRHO");
        opts.setSpeciesDescriptor(descriptor);
        Mixture gas(opts);
        const int n = gas.speciesIndex("N2"), o = gas.speciesIndex("O2");
        const double pt[] = {101325., 1000.};
        for (double y : {0., 1.e-25, .23, .95, 1.}) {
            INFO(y);
            double Y[2], d[2], j[2], E;
            Y[o] = y;
            Y[n] = 1.-y;
            d[o] = 2.; // 1/m, isothermal and isobaric
            d[n] = -d[o];
            gas.setState(Y, pt, 2);
            gas.stefanMaxwellMassFluxes(d, j, E);
            const double D = gas.collisionDB().nDij()[1]/gas.numberDensity();
            // J_O2 = -rho D grad(Y_O2), with dY/dX = M_N2 M_O2 / Mbar².
            const double expected = -gas.density()*D*d[o]*gas.speciesMw(n)
                *gas.speciesMw(o)/std::pow(gas.mixtureMw(), 2);
            REQUIRE(expected < 0.);
            CHECK(std::abs(j[o]-expected) < 1.e-11*std::abs(expected));
            CHECK(std::abs(j[n]+expected) < 1.e-11*std::abs(expected));
            CHECK(E == 0.);
        }
    }
}

TEST_CASE("Direct ambipolar flux follows the three species solution",
          "[transport][massflux]")
{
    MixtureOptions opts;
    opts.setStateModel("ChemNonEq1T");
    opts.setThermodynamicDatabase("RRHO");
    opts.setSpeciesDescriptor("e- NO+ N2");
    Mixture gas(opts);
    const int e = gas.speciesIndex("e-"), i = gas.speciesIndex("NO+");
    const int n = gas.speciesIndex("N2");
    const double T = 6000., p = 10000., g = .1; // K, Pa, 1/m
    for (double f : {1.e-3, 1.e-15, 1.e-25, 1.e-50}) {
        INFO(f);
        double rho[3], d[3], j[3], E;
        rho[e] = f*gas.speciesMw(e)*p/(RU*T);
        rho[i] = f*gas.speciesMw(i)*p/(RU*T);
        rho[n] = (1.-2.*f)*gas.speciesMw(n)*p/(RU*T);
        d[e] = d[i] = g;
        d[n] = -2.*g;
        gas.setState(rho, &T, 1);
        gas.stefanMaxwellMassFluxes(d, j, E);
        // Zero current means equal carrier velocities. Adding their two
        // momentum equations eliminates the field and e-ion friction.
        const double De = gas.collisionDB().nDei()[n]/gas.numberDensity();
        const double Di = gas.collisionDB().nDij()[1]/gas.numberDensity();
        const double Da = 2./(1./De+1./Di);
        const double factor = -gas.density()*g*Da*gas.speciesMw(n)
                            / std::pow(gas.mixtureMw(), 2);
        // The field holds the electrons back: it points down their gradient.
        const double field = -(KB*T/QE)*(g/f)*(1.-Da/De);
        for (int k : {e, i})
            CHECK(std::abs(j[k]/gas.speciesMw(k)-factor) < 1.e-10*std::abs(factor));
        CHECK(std::abs(j[n]+j[e]+j[i]) < 1.e-12*std::abs(j[n]));
        CHECK(std::abs(E-field) < 1.e-10*std::abs(field));
    }
}

TEST_CASE("Air 11 direct flux agrees with velocity at populated faces",
          "[air11][transport][massflux]")
{
    MixtureOptions opts("air_11");
    opts.setStateModel("ChemNonEq1T");
    Mixture gas(opts);
    const int n = gas.nSpecies(), e = gas.speciesIndex("e-");
    const int ion = gas.speciesIndex("NO+");
    const int n2 = gas.speciesIndex("N2"), o2 = gas.speciesIndex("O2");
    const double T = 6000.;
    Eigen::VectorXd rho(n), d(n), flux(n), v(n);
    double E, ref;
    for (double f : {0., 1.e-25, 1.e-9, 1.e-3}) {
        INFO(f);
        rho.setZero();
        rho[e] = f*gas.speciesMw(e);
        rho[ion] = f*gas.speciesMw(ion);
        rho[n2] = (.79-1.29*f)*gas.speciesMw(n2);
        rho[o2] = (.21-.71*f)*gas.speciesMw(o2);
        gas.setState(rho.data(), &T, 1);
        d.setZero();
        gas.stefanMaxwellMassFluxes(d.data(), flux.data(), E);
        CHECK(flux.isZero(0.));
        CHECK(E == 0.);
        d[n2] = 1.;
        d[o2] = -1.;
        for (bool carriers : {false, true}) {
            if (carriers) {
                d[e] = d[ion] = 1.;
                d[n2] = -1.;
                if (f == 0.) {
                    REQUIRE_THROWS_AS(gas.stefanMaxwellMassFluxes(
                        d.data(), flux.data(), E), Error);
                    continue;
                }
            }
            gas.stefanMaxwellMassFluxes(d.data(), flux.data(), E);
            gas.stefanMaxwell(d.data(), v.data(), ref);
            REQUIRE(flux.allFinite());
            CHECK(std::abs(flux.sum()) < 1.e-11*flux.norm());
            CHECK((flux-rho.cwiseProduct(v)).norm() < 1.e-9*flux.norm());
            CHECK(std::abs(E-ref) < 1.e-9*(1.+std::abs(ref)));
            CHECK(std::abs(flux[e]/gas.speciesMw(e)-flux[ion]/gas.speciesMw(ion))
                  <= 1.e-10*std::abs(flux[ion]/gas.speciesMw(ion)));
        }
    }
}

/*
 * The same gas with and without its charged species.  Up to 2000 K the
 * equilibrium mole fractions of the charged species stay below 2e-10, so the
 * heat carried by reactions and by thermal diffusion cannot depend on them:
 * the three conductivities of the two mixtures must agree to a part in a
 * million of the frozen conductivity.  The temperatures cross the point where
 * the charged fractions pass the 1e-16 that the thermal diffusion ratios take
 * as the least amount of a species (700 to 1500 K, depending on the pressure).
 */
TEST_CASE("Equilibrium conductivity of a cold gas with ions equals the neutral gas's", "[transport][electrons]")
{
    const char* const gases[][2] = {
        {"air_11", "N O NO N2 O2"},
        {"Mars_19", "C N O C2 N2 O2 CN CO NO CO2"}
    };

    for (const auto& gas : gases) {
        Mixture ionized(gas[0]);
        MixtureOptions options(gas[0]);
        options.setSpeciesDescriptor(gas[1]);
        options.setMechanism("none");
        Mixture neutral(options);
        REQUIRE(ionized.hasElectrons());
        REQUIRE_FALSE(neutral.hasElectrons());

        for (double P : {10., 1000., 101325., 1.e6}) {       // Pa
            for (double T = 200.; T < 2050.; T += 100.) {    // K
                INFO(gas[0] << " at " << T << " K and " << P << " Pa");
                ionized.equilibrate(T, P);
                neutral.equilibrate(T, P);

                double charged = 0.;
                for (int i = 0; i < ionized.nSpecies(); ++i)
                    if (ionized.speciesCharge(i) != 0.)
                        charged = std::max(charged, ionized.X()[i]);
                REQUIRE(charged < 2.e-10);

                const double soret = ionized.soretThermalConductivity();
                const double reactive = ionized.reactiveThermalConductivity();
                const double total = ionized.equilibriumThermalConductivity();
                REQUIRE(std::isfinite(soret));
                REQUIRE(std::isfinite(reactive));
                REQUIRE(std::isfinite(total));

                // W/(m K)
                const double scale = 1.e-6*neutral.frozenThermalConductivity();
                CHECK(std::abs(soret -
                    neutral.soretThermalConductivity()) < scale);
                CHECK(std::abs(reactive -
                    neutral.reactiveThermalConductivity()) < scale);
                CHECK(std::abs(total -
                    neutral.equilibriumThermalConductivity()) < scale);
            }
        }
    }
}

/*
 * Characterization.  Soret, reactive and equilibrium thermal conductivity in
 * W/(m K) of the library as it was before the solve for mixtures with
 * electrons changed (commit 4026765, Release, RRHO data of that commit):
 * equilibrate(T, P), then the three calls, printed with 13 digits.  These are
 * the cold rows, the ones that solve had made unbounded.  They hold no
 * electrons to speak of (mole fraction below 1e-16).
 */
TEST_CASE("Equilibrium conductivities of gases with ions keep the values of the original library", "[transport][electrons]")
{
    struct Row { const char* gas; double T, soret, reactive, total; };
    const double P = 1000.;  // Pa
    const Row rows[] = {
        {"air_11",    200.,  2.460978116781e-07,  3.865328238646e-06, 2.320378205138e-02},
        {"air_11",    300.,  3.014070327137e-07, -5.747539852992e-08, 2.846954771945e-02},
        {"air_11",   1000.,  3.822182793467e-07,  5.859058367451e-05, 7.497233663943e-02},
        {"Mars_19",   300.,  2.060384764335e-12, -2.137948643049e-06, 1.904194608804e-02},
        {"Mars_19",  1500., -1.156255712468e-05,  9.284368776790e-03, 1.083672337156e-01}
    };

    for (const Row& row : rows) {
        INFO(row.gas << " at " << row.T << " K");
        Mixture mix(row.gas);
        mix.equilibrate(row.T, P);
        const double scale = 1.e-10*row.total;
        CHECK(std::abs(mix.soretThermalConductivity() - row.soret) < scale);
        CHECK(std::abs(mix.reactiveThermalConductivity() - row.reactive) < scale);
        CHECK(std::abs(mix.equilibriumThermalConductivity() - row.total) < scale);
    }
}

/*
 * Scoggins (2017), Eq. 4.54 and 4.55: in equilibrium the driving force of
 * species j per temperature gradient is dx_j/dT + (k_j^h + k_j^e)/T, with the
 * thermal diffusion ratios of the heavy species and of the electrons, and
 *
 *   reactive = - sum_i rho_i h_i V_i,   Soret = - p sum_i (k_i^h + k_i^e) V_i
 *
 * in W/(m K), with the velocities V_i per temperature gradient of the
 * Stefan-Maxwell system with the ambipolar field.  The original library left
 * k^e out of both places.  Here the two sums are formed from the public
 * functions, with k^e and without.
 */
TEST_CASE("Equilibrium conductivities hold the electron thermal diffusion ratios", "[transport][electrons]")
{
    for (const char* gas : {"air_11", "Mars_19"}) {
        Mixture mix(gas);
        const int ns = mix.nSpecies();
        Eigen::ArrayXd dx(ns), kh(ns), ke(ns), h(ns);
        Eigen::VectorXd d(ns), v(ns);

        for (double P : {1000., ONEATM}) {
            for (double T : {10000., 12000., 15000.}) {
                INFO(gas << " at " << T << " K and " << P << " Pa");
                mix.equilibrate(T, P);
                mix.dXidT(dx.data());
                mix.heavyThermalDiffusionRatios(kh.data());
                mix.electronThermalDiffusionRatios(ke.data());
                mix.speciesHOverRT(h.data());
                REQUIRE(ke[0] > 1.e-3);

                double sums[2][2];
                for (int with = 0; with < 2; ++with) {
                    const Eigen::ArrayXd k = (with ? (kh + ke).eval() : kh);
                    d = (dx + k/T).matrix();
                    double field;
                    mix.stefanMaxwell(d.data(), v.data(), field);
                    double reactive = 0., soret = 0.;
                    for (int i = 0; i < ns; ++i) {
                        reactive -= mix.density()*mix.Y()[i]*h[i]*RU*T
                            / mix.speciesMw(i)*v[i];
                        soret -= P*k[i]*v[i];
                    }
                    sums[with][0] = reactive;
                    sums[with][1] = soret;
                }

                const double reactive = mix.reactiveThermalConductivity();
                const double soret = mix.soretThermalConductivity();
                const double scale = 1.e-8*mix.equilibriumThermalConductivity();
                INFO("reactive " << reactive << ", sum with k^e "
                    << sums[1][0] << ", without " << sums[0][0]
                    << "; Soret " << soret << ", sum with k^e " << sums[1][1]
                    << ", without " << sums[0][1] << " W/(m K)");
                CHECK(std::abs(reactive - sums[1][0]) < scale);
                CHECK(std::abs(soret - sums[1][1]) < scale);
                // The term is seen: the sums without it are farther away
                CHECK(std::abs(reactive - sums[0][0]) > 100.*scale);
                CHECK(std::abs(soret - sums[0][1]) > 100.*scale);
            }
        }
    }

    // Recorded values of the rows with electrons, W/(m K): equilibrate(T, P)
    // at 1000 Pa, then the three calls, printed with 13 digits (Release, the
    // change that added k^e on commit 9ec75da).  The original library
    // (commit 4026765), without k^e, gave for the same rows
    //   air_11   2000 K  -2.710938919115e-04  4.227627250074e-02  1.718434886973e-01
    //   air_11   6000 K  -2.254702340438e-02  2.295822644982e+00  2.710996406580e+00
    //   air_11  12000 K   4.080343415817e-03  2.811414142551e+00  3.446697896945e+00
    //   Mars_19  8000 K   2.435422197136e-03  1.692191971260e+00  2.288583018371e+00
    struct Row { const char* gas; double T, soret, reactive, total; };
    const Row rows[] = {
        {"air_11",   2000., -2.710938992934e-04,  4.227627249329e-02, 1.718434886825e-01},
        {"air_11",   6000., -2.260758066887e-02,  2.295759598746e+00, 2.710872803079e+00},
        {"air_11",  12000.,  3.746422829618e-03,  2.811007306133e+00, 3.445957139942e+00},
        {"Mars_19",  8000.,  2.556805645436e-03,  1.691455609575e+00, 2.287968040134e+00}
    };
    for (const Row& row : rows) {
        INFO(row.gas << " at " << row.T << " K");
        Mixture mix(row.gas);
        mix.equilibrate(row.T, 1000.);
        const double scale = 1.e-10*row.total;
        CHECK(std::abs(mix.soretThermalConductivity() - row.soret) < scale);
        CHECK(std::abs(mix.reactiveThermalConductivity() - row.reactive) < scale);
        CHECK(std::abs(mix.equilibriumThermalConductivity() - row.total) < scale);
    }
}

/*
 * The diffusion matrix "Exact" of a gas with electrons.  Its velocities
 * V = -D d' must solve the Stefan-Maxwell equations of Magin (2004), Eq. 1.64,
 * and Scoggins (2017), Eq. 2.86 and 2.87 with Tables A.1 and A.2, without
 * electric field:
 *
 *   heavy i:   sum_j x_i x_j/D_ij (V_j - V_i)
 *              + Te/Th x_i x_e/D_ie (V_e - Te/Th V_i) = d'_i
 *   electron:  sum_j x_e x_j/D_ej (Te/Th V_j - V_e) = Th/Te d'_e
 *
 * with no net mass flux.  With the field E of the same equations the driving
 * force is d' - kappa E, so the matrix must also give the velocities of
 * Mixture::stefanMaxwell() with the field that function returns.  The
 * original library inverted the block of the heavy species alone and left
 * the row of the electron unset.
 */
TEST_CASE("Exact diffusion matrix with electrons solves the Stefan-Maxwell equations of the theses", "[transport][electrons]")
{
    MixtureOptions options("air_11");
    options.setStateModel("ChemNonEqTTv");
    Mixture mix(options);
    mix.setDiffusionMatrixAlgo("Exact");
    REQUIRE(mix.speciesIndex("e-") == 0);
    const int ns = mix.nSpecies();
    Mixture equilibrium("air_11");

    for (double composition : {9000., 14000.}) {
        equilibrium.equilibrate(composition, 1.e4);
        Eigen::VectorXd rho(ns);
        for (int i = 0; i < ns; ++i)
            rho[i] = equilibrium.density()*equilibrium.Y()[i];

        for (double ratio : {1., 0.5, 2.}) {   // Te/Th
            const double T[] = {composition/ratio, composition};
            INFO("composition of " << composition << " K, Th = " << T[0]
                << " K, Te = " << T[1] << " K");
            mix.setState(rho.data(), T, 1);
            const Eigen::ArrayXd x = Eigen::Map<const Eigen::ArrayXd>(mix.X(), ns);
            const Eigen::ArrayXd y = Eigen::Map<const Eigen::ArrayXd>(mix.Y(), ns);
            const double n = mix.numberDensity();

            // Driving forces of the size of the mole fractions, sum zero
            Eigen::VectorXd d(ns);
            for (int i = 0; i < ns; ++i)
                d[i] = x[i]*(1. + 0.3*i - 0.05*i*i);
            d.array() -= x*d.sum();
            REQUIRE(std::abs(d.sum()) < 1.e-14);

            const Eigen::MatrixXd D = mix.diffusionMatrix();
            REQUIRE(D.allFinite());
            const Eigen::VectorXd v = -D*d;

            // Binary coefficients n D_ij of the heavy pairs and n D_ie
            const Eigen::ArrayXd packed = mix.collisionDB().nDij();
            const Eigen::ArrayXd nDei = mix.collisionDB().nDei();
            Eigen::MatrixXd nDij = Eigen::MatrixXd::Zero(ns, ns);
            for (int j = 1, k = 1; j < ns; ++j, ++k)
                for (int i = j+1; i < ns; ++i, ++k)
                    nDij(i,j) = nDij(j,i) = packed[k];

            const double size = d.cwiseAbs().maxCoeff();
            double electron = 0.;
            for (int i = 1; i < ns; ++i) {
                double friction = ratio*x[i]*x[0]*n/nDei[i]*(v[0]-ratio*v[i]);
                for (int j = 1; j < ns; ++j)
                    if (j != i)
                        friction += x[i]*x[j]*n/nDij(i,j)*(v[j]-v[i]);
                INFO(mix.speciesName(i) << ": friction " << friction
                    << ", driving force " << d[i]);
                CHECK(std::abs(friction - d[i]) <= 1.e-9*size);
                electron += x[0]*x[i]*n/nDei[i]*(ratio*v[i]-v[0]);
            }
            INFO("electron: friction " << electron << ", driving force "
                << d[0]/ratio);
            CHECK(std::abs(electron - d[0]/ratio) <= 1.e-9*size);
            CHECK(std::abs((y*v.array()).sum()) <=
                1.e-10*v.cwiseAbs().maxCoeff());

            // The solve with the ambipolar field
            Eigen::VectorXd ambipolar(ns);
            double field;
            mix.stefanMaxwell(d.data(), ambipolar.data(), field);
            REQUIRE(field != 0.);
            Eigen::ArrayXd q(ns), M(ns);
            for (int i = 0; i < ns; ++i) {
                q[i] = mix.speciesCharge(i);
                M[i] = mix.speciesMw(i);
            }
            const Eigen::ArrayXd kappa =
                x*(q - M*(q*x).sum()/(M*x).sum())/(KB*T[0]);
            const Eigen::VectorXd withField =
                -D*(d - (kappa*field).matrix());
            INFO("with the field: matrix " << withField.transpose()
                << "\nsolve " << ambipolar.transpose());
            // The field holds back electrons that would run a million times
            // faster, so the difference of the two terms loses digits.
            CHECK((withField - ambipolar).cwiseAbs().maxCoeff() <=
                1.e-5*ambipolar.cwiseAbs().maxCoeff());
        }
    }

    // Without electrons the matrix is the one of the original library, which
    // gives the velocities of the Stefan-Maxwell solve
    Mixture neutral("air_5");
    neutral.setDiffusionMatrixAlgo("Exact");
    neutral.equilibrate(6000., ONEATM);
    Eigen::VectorXd d(neutral.nSpecies()), v(neutral.nSpecies());
    neutral.dXidT(d.data());
    double field;
    neutral.stefanMaxwell(d.data(), v.data(), field);
    const Eigen::VectorXd matrix = -neutral.diffusionMatrix()*d;
    CHECK((matrix - v).cwiseAbs().maxCoeff() <=
        1.e-10*v.cwiseAbs().maxCoeff());
}

/*
 * Fluxes of the elements and of heat of a gas in equilibrium, per unit
 * gradient (Mixture::equilDiffFluxFacsT, P and Z).  Scoggins (2017), Eq. 4.51
 * and 4.52: with the driving forces d_j per unit gradient,
 *
 *   V_i = - sum_j D_ij (d_j - kappa_j E),  kappa_j = (x_j q_j - y_j q)/(kB T),
 *   E = sum_i n_i q_i sum_j D_ij d_j / sum_i n_i q_i sum_j D_ij kappa_j,
 *
 * so that no electric current flows.  The original library left the field
 * out, and the electrons ran free.  Here the fluxes are rebuilt from the
 * diffusion matrix and the driving forces with these equations:
 * element k in kg/(m2 s), heat in W/m2, per unit gradient.  For the
 * temperature d_j = dx_j/dT + (k_j^h + k_j^e)/T, with the thermal diffusion
 * ratios of the heavy species and of the electrons; the original library
 * left k^e out.
 */
namespace {

struct EquilibriumFluxes {
    Eigen::VectorXd withField, withoutField;  // elements, then heat
    double field;                             // per unit gradient
};

EquilibriumFluxes equilibriumFluxes(Mixture& mix, const Eigen::VectorXd& d)
{
    const int ns = mix.nSpecies(), ne = mix.nElements();
    const double T = mix.T();
    const Eigen::ArrayXd x = Eigen::Map<const Eigen::ArrayXd>(mix.X(), ns);
    const Eigen::ArrayXd y = Eigen::Map<const Eigen::ArrayXd>(mix.Y(), ns);
    const Eigen::MatrixXd D = mix.diffusionMatrix();
    Eigen::ArrayXd q(ns), h(ns);
    for (int i = 0; i < ns; ++i)
        q[i] = mix.speciesCharge(i);
    mix.speciesHOverRT(h.data());

    const Eigen::VectorXd kappa = ((x*q - y*(x*q).sum())/(KB*T)).matrix();
    const double denominator = (x*q*(D*kappa).array()).sum();
    EquilibriumFluxes result;
    result.field = (denominator != 0. ?
        (x*q*(D*d).array()).sum()/denominator : 0.);

    for (int with = 0; with < 2; ++with) {
        const Eigen::VectorXd v =
            -D*(with ? (d - kappa*result.field).eval() : d);
        Eigen::VectorXd F = Eigen::VectorXd::Zero(ne+1);
        for (int i = 0; i < ns; ++i) {
            const double moles = mix.density()*y[i]/mix.speciesMw(i)*v[i];
            for (int k = 0; k < ne; ++k)
                F[k] += mix.elementMatrix()(i,k)*mix.atomicMass(k)*moles;
            F[ne] += h[i]*RU*T*moles;
        }
        (with ? result.withField : result.withoutField) = F;
    }
    return result;
}

} // namespace

TEST_CASE("Equilibrium fluxes of a gas with electrons carry no electric current", "[transport][electrons]")
{
    for (const char* gas : {"air_11", "Mars_19"}) {
        Mixture mix(gas);
        const int ns = mix.nSpecies(), ne = mix.nElements();
        const int electron = mix.elementIndex("e-");
        REQUIRE(electron >= 0);
        Eigen::VectorXd d(ns), k(ns), ke(ns), F(ne+1), Z(ne*(ne+1));

        for (double P : {1000., ONEATM}) {
            for (double T : {6000., 10000., 15000.}) {
                mix.equilibrate(T, P);
                const Eigen::ArrayXd x =
                    Eigen::Map<const Eigen::ArrayXd>(mix.X(), ns);
                const Eigen::ArrayXd y =
                    Eigen::Map<const Eigen::ArrayXd>(mix.Y(), ns);

                for (int direction = 0; direction < 2; ++direction) {
                    INFO(gas << " at " << T << " K and " << P << " Pa, "
                        << (direction ? "pressure" : "temperature")
                        << " gradient");
                    // The driving forces of the two functions.  The one of
                    // the temperature holds the thermal diffusion ratios of
                    // the heavy species and of the electrons.
                    double withoutElectronRatios = 0.;
                    if (direction == 0) {
                        mix.equilDiffFluxFacsT(F.data());
                        mix.dXidT(d.data());
                        mix.heavyThermalDiffusionRatios(k.data());
                        mix.electronThermalDiffusionRatios(ke.data());
                        d += k/T;
                        withoutElectronRatios =
                            equilibriumFluxes(mix, d).withField[ne];
                        d += ke/T;
                    } else {
                        mix.equilDiffFluxFacsP(F.data());
                        mix.dXidP(d.data());
                        d.array() += (x - y)/P;
                    }
                    const EquilibriumFluxes rebuilt = equilibriumFluxes(mix, d);
                    REQUIRE(rebuilt.field != 0.);

                    INFO("library " << F.transpose() << "\nwith field "
                        << rebuilt.withField.transpose() << "\nwithout "
                        << rebuilt.withoutField.transpose());
                    const double free = std::abs(rebuilt.withoutField[electron]);
                    for (int e = 0; e < ne; ++e) {
                        if (e == electron) {
                            // No current: the electrons that would run free
                            // are held to the last digits
                            CHECK(std::abs(F[e]) <= 1.e-9*free);
                        } else {
                            CHECK(std::abs(F[e] - rebuilt.withField[e]) <=
                                1.e-8*std::abs(rebuilt.withField[e]));
                        }
                    }
                    CHECK(std::abs(F[ne] - rebuilt.withField[ne]) <=
                        1.e-8*std::abs(rebuilt.withField[ne]));
                    // The field is seen in the heat carried
                    CHECK(std::abs(F[ne] - rebuilt.withoutField[ne]) >
                        1.e-3*std::abs(rebuilt.withField[ne]));
                    // and so are the ratios of the electrons, less
                    if (direction == 0) {
                        INFO("heat without the electron ratios "
                            << withoutElectronRatios);
                        CHECK(std::abs(F[ne] - withoutElectronRatios) >
                            1.e-6*std::abs(F[ne]));
                    }
                }

                // Gradients of the element fractions: no current either.
                // Moles of charge against the moles of the other elements.
                mix.equilDiffFluxFacsZ(Z.data());
                for (int l = 0; l < ne; ++l) {
                    INFO(gas << " at " << T << " K and " << P
                        << " Pa, gradient of element " << mix.elementName(l));
                    double others = 0.;
                    for (int e = 0; e < ne; ++e)
                        if (e != electron)
                            others += std::abs(Z[l*(ne+1)+e])/mix.atomicMass(e);
                    CHECK(std::abs(Z[l*(ne+1)+electron])/mix.atomicMass(electron)
                        <= 1.e-8*others);
                }
            }
        }
    }

    // A gas without electrons has no field: the fluxes are those of the
    // diffusion matrix alone, as in the original library
    Mixture neutral("air_5");
    const int ns = neutral.nSpecies(), ne = neutral.nElements();
    neutral.equilibrate(6000., ONEATM);
    Eigen::VectorXd d(ns), k(ns), F(ne+1);
    neutral.equilDiffFluxFacsT(F.data());
    neutral.dXidT(d.data());
    neutral.heavyThermalDiffusionRatios(k.data());
    d += k/6000.;
    const EquilibriumFluxes rebuilt = equilibriumFluxes(neutral, d);
    CHECK(rebuilt.field == 0.);
    CHECK((F - rebuilt.withoutField).cwiseAbs().maxCoeff() <=
        1.e-12*rebuilt.withoutField.cwiseAbs().maxCoeff());
}

/**
 * The Butler-Brokaw formula forms every species from the elements and takes
 * each element as the gas species of its name.  For a list without one of
 * them the function wrote outside its arrays.  It now reports an error.  The
 * values are those of the function before the check (commit 6d710f9), air in
 * equilibrium at one atmosphere.
 */
TEST_CASE("Butler-Brokaw conductivity needs every element among the gas species", "[transport]")
{
    struct Row { const char* mixture; double T, value; };
    const Row rows [] = {
        {"air_5",  3000.0, 3.0225419518e-01},
        {"air_5",  6000.0, 1.7290903393e+00},
        {"air_11", 3000.0, 3.0225553498e-01},
        {"air_11", 6000.0, 1.7326159765e+00}
    };
    for (const Row& row : rows) {
        INFO(row.mixture << " at " << row.T << " K");
        MixtureOptions opts(row.mixture);
        opts.setStateModel("Equil");
        Mixture mix(opts);
        mix.equilibrate(row.T, ONEATM);
        CHECK(mix.butlerBrokawThermalConductivity() ==
            Approx(row.value).epsilon(1.0e-8));
    }

    // No atoms; no gaseous carbon beside graphite
    for (const char* list : {"NO N2 O2", "N O NO N2 O2 C(gr)"}) {
        INFO(list);
        MixtureOptions opts;
        opts.setSpeciesDescriptor(list);
        opts.setThermodynamicDatabase("NASA-9");
        opts.setStateModel("Equil");
        Mixture mix(opts);
        mix.equilibrate(3000.0, ONEATM);
        try {
            mix.butlerBrokawThermalConductivity();
            FAIL("the list was accepted");
        } catch (const Error& e) {
            CHECK(std::string(e.what()).find("Every element") !=
                std::string::npos);
        }
        CHECK(std::isfinite(mix.frozenThermalConductivity()));
    }

    // Atoms alone react with nothing
    MixtureOptions opts;
    opts.setSpeciesDescriptor("N O");
    opts.setThermodynamicDatabase("NASA-9");
    opts.setStateModel("Equil");
    Mixture mix(opts);
    mix.equilibrate(3000.0, ONEATM);
    CHECK(mix.butlerBrokawThermalConductivity() == 0.0);
}

/**
 * With two temperatures the driving force of species i is
 * d_i = (grad p_i - Y_i grad p)/(n k Th), where p_i = n_i k Th for a heavy
 * species and p_e = n_e k Te.  With r = Te/Th the equations of the theses of
 * Magin (2004), Eq. 1.59, and Scoggins (2017), Tables A.1 and A.2, read
 *
 *   heavy i:   sum_j F_ij (V_j - V_i) + F_ie (V_e - r V_i) = d_i - kappa_i E
 *   electrons:                      sum_j F_ej (r V_j - V_e) = d_e - kappa_e E
 *
 *   F_ij = X_i X_j/D_ij,  F_ej = r X_e X_j/D_ej,
 *   kappa_i = (X_i q_i - Y_i sum_j X_j q_j)/(k Th).
 *
 * Magin derives them for weak thermal nonequilibrium.
 */
TEST_CASE("Stefan Maxwell solves the equations of Magin with two temperatures",
          "[transport][electrons]")
{
    MixtureOptions opts("air_11");
    opts.setStateModel("ChemNonEqTTv");
    Mixture air(opts);
    const int n = air.nSpecies(), e = air.speciesIndex("e-");
    REQUIRE(e == 0);
    Eigen::VectorXd ions = Eigen::VectorXd::Zero(n), neutrals = ions, mw(n), q(n);
    ions[air.speciesIndex("N+")] = .4;
    ions[air.speciesIndex("O+")] = .3;
    ions[air.speciesIndex("NO+")] = .2;
    ions[air.speciesIndex("N2+")] = .06;
    ions[air.speciesIndex("O2+")] = .04;
    neutrals[air.speciesIndex("N")] = .4;
    neutrals[air.speciesIndex("O")] = .2;
    neutrals[air.speciesIndex("NO")] = .03;
    neutrals[air.speciesIndex("N2")] = .35;
    neutrals[air.speciesIndex("O2")] = .02;
    for (int i = 0; i < n; ++i) {
        mw[i] = air.speciesMw(i);
        q[i] = air.speciesCharge(i);
    }

    const double p = 5000.; // Pa
    for (double f : {1.e-6, 1.e-3, .05, .3}) {
        for (double Th : {4000., 12000.}) {
            for (double Te : {4000., 7000., 12000.}) {
                INFO("X_e " << f << ", Th " << Th << " K, Te " << Te << " K");
                Eigen::VectorXd x = f*ions + (1.-2.*f)*neutrals;
                x[e] = f;
                const double nd = p/(KB*(Th + f*(Te-Th)));
                Eigen::VectorXd rho = nd/NA*x.cwiseProduct(mw), v(n);
                const Eigen::VectorXd y = rho/rho.sum();
                double T[2] = {Th, Te}, field;
                air.setState(rho.data(), T, 1);

                // Friction of each pair
                const Eigen::ArrayXd nDei = air.collisionDB().nDei();
                const Eigen::ArrayXd nDij = air.collisionDB().nDij();
                Eigen::MatrixXd F = Eigen::MatrixXd::Zero(n, n);
                for (int j = 1; j < n; ++j)
                    F(0,j) = F(j,0) = Te/Th*x[0]*x[j]*nd/nDei[j];
                for (int i = 1, k = 1; i < n; ++i, ++k)
                    for (int j = i+1; j < n; ++j, ++k)
                        F(i,j) = F(j,i) = x[i]*x[j]*nd/nDij[k];
                const Eigen::VectorXd kappa =
                    (x.cwiseProduct(q) - y*x.dot(q))/(KB*Th);

                // Each species has a gradient of its own; the major neutral
                // species closes the sum
                Eigen::VectorXd drive(n);
                for (int i = 0; i < n; ++i)
                    drive[i] = x[i]*(i == e ? Te/Th : 1.)*(10.*(i%4) - 13.);
                const int major = air.speciesIndex("N");
                drive[major] -= drive.sum();
                air.stefanMaxwell(drive.data(), v.data(), field);
                for (int i = 0; i < n; ++i) {
                    INFO(air.speciesName(i));
                    double friction = 0., size = std::abs(drive[i]) +
                        std::abs(kappa[i]*field);
                    for (int j = 0; j < n; ++j) {
                        // The factor r is on the heavy velocity of a pair
                        const double vi = (j == e && i != e ? Te/Th*v[i] : v[i]);
                        const double vj = (i == e && j != e ? Te/Th*v[j] : v[j]);
                        friction += F(i,j)*(vj-vi);
                        size += std::abs(F(i,j)*(vj-vi));
                    }
                    CHECK(std::abs(friction - drive[i] + kappa[i]*field) <
                        1.e-9*size);
                }
                CHECK(std::abs(y.dot(v)) < 1.e-12*y.dot(v.cwiseAbs()));

                // The batch gives the same numbers
                Eigen::VectorXd batch(n);
                double batch_field;
                air.stefanMaxwellBatch(
                    1, drive.data(), batch.data(), &batch_field);
                CHECK((batch-v).norm() < 1.e-12*v.norm());
                CHECK(std::abs(batch_field-field) < 1.e-12*std::abs(field));

                // Gas at rest under gravity g: grad p_i = -rho_i g + n_i q_i E.
                // Every species has its own scale height, none may move, and
                // the field keeps the gas neutral.
                const double g = 1.e6; // m/s^2
                Eigen::VectorXd temperature = Eigen::VectorXd::Constant(n, Th);
                temperature[e] = Te;
                const double rest =
                    g/NA*(q.array()*x.array()*mw.array()/temperature.array()).sum()
                    / (q.array().square()*x.array()/temperature.array()).sum();
                const Eigen::VectorXd dp =
                    nd*(x.cwiseProduct(q)*rest - x.cwiseProduct(mw)*g/NA);
                const double scale = v.cwiseAbs().maxCoeff()
                    / drive.cwiseAbs().maxCoeff();
                drive = (dp - y*dp.sum())/(nd*KB*Th);
                air.stefanMaxwell(drive.data(), v.data(), field);
                CHECK(v.cwiseAbs().maxCoeff() <
                    1.e-9*scale*drive.cwiseAbs().maxCoeff());
                CHECK(std::abs(field-rest) < 1.e-9*std::abs(rest));
            }
        }
    }
}

/**
 * One ion, its electron and one neutral gas at uniform temperatures and
 * pressure, solved by hand from the equations of the test above.  Without a
 * current the ion and the electron move together, and the sum of their two
 * equations has no field and no friction between them.  In a weakly ionized
 * gas the ion flux is 1 + Te/Th times the ion's own diffusion.
 */
TEST_CASE("Ambipolar diffusion with two temperatures",
          "[transport][electrons]")
{
    MixtureOptions opts;
    opts.setStateModel("ChemNonEqTTv");
    opts.setThermodynamicDatabase("RRHO");
    opts.setSpeciesDescriptor("e- N2+ N2");
    Mixture gas(opts);
    const double p = 1000., gradient = -.1; // Pa, 1/m
    for (double f : {1.e-8, 1.e-3, .1, .4}) {
        for (double Th : {3000., 10000.}) {
            for (double Te : {1500., 3000., 9000., 20000.}) {
                INFO("X_ion " << f << ", Th " << Th << " K, Te " << Te << " K");
                const double ratio = Te/Th, theta = 1. + f*(ratio-1.);
                const double nd = p/(KB*Th*theta);
                double rho[3], T[2] = {Th, Te}, d[3], v[3], field;
                const double x[3] = {f, f, 1.-2.*f};
                for (int i = 0; i < 3; ++i)
                    rho[i] = x[i]*gas.speciesMw(i)*nd/NA;
                gas.setState(rho, T, 1);

                // p_i/p is X_i/theta, and X_e Te/Th/theta for the electron
                d[1] = gradient/theta;
                d[0] = ratio*d[1];
                d[2] = -(d[0]+d[1]);
                gas.stefanMaxwell(d, v, field);

                // The order of the pairs in nDij is 11, 12, 22
                const double Di = gas.collisionDB().nDij()[1]/nd;
                const double De = gas.collisionDB().nDei()[2]/nd;
                const double Dei = gas.collisionDB().nDei()[1]/nd;
                // The neutral gas moves with -recoil times this velocity
                const double yn = rho[2]/(rho[0]+rho[1]+rho[2]);
                const double recoil = (1.-yn)/yn;
                const double velocity = -(1.+ratio)*d[1] / (f*x[2]*
                    ((1.+recoil)/Di + ratio*(1.+ratio*recoil)/De));
                CHECK(std::abs(v[0]-velocity) < 1.e-9*std::abs(velocity));
                CHECK(std::abs(v[1]-velocity) < 1.e-9*std::abs(velocity));

                // Equation of the electron
                const double drag = ratio*f*(x[2]/De*(ratio*v[2]-v[0]) +
                    x[1]/Dei*(ratio*v[1]-v[0]));
                const double balance = (drag-d[0])*KB*Th/(f*QE);
                CHECK(std::abs(field-balance) < 1.e-9*std::abs(balance));

                if (f == 1.e-8) {
                    const double own = -Di*gradient/f;
                    const double electrons = (Di/Th)/(De/Te);
                    CHECK(std::abs(v[1]*(1.+electrons)/own/(1.+ratio)-1.) <
                        1.e-7);
                }
            }
        }
    }
}
