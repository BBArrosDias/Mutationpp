/*
 * Electron transport when the electrons and the heavy particles have
 * different temperatures.
 *
 * Reference: T. Magin, PhD thesis (2004).
 *   Eq. 4.11a   sigma_e(1) = 4/25 (xe qe)^2 / (kB^2 Te) / L00
 *   Eq. 4.11b   sigma_e(2) = 4/25 (xe qe)^2 / (kB^2 Te) / (L00 - L01^2/L11)
 *   Eq. C.10a-f L^pq = 64 xe/(75 kB) sqrt(me/(2 pi kB Te)) Lt^pq, where Lt^pq
 *               holds mole fractions and collision integrals only
 *   Eq. B.6b    n D_ej = 3/16 sqrt(2 pi kB Te/me) / Q11_ej, with the number
 *               density n of the mixture
 *   Eq. C.10g   xe/D_e = sum over the heavy species of xe x_j / D_ej
 * None of these holds the pressure or the heavy temperature.  With fixed
 * number densities and a fixed electron temperature the electron properties
 * therefore do not change with the heavy temperature.
 */

#include "mutation++.h"
#include <catch.hpp>
#include <Eigen/Dense>
#include <cmath>
#include <string>
#include <vector>

using namespace Mutation;

namespace {

// Partial densities in kg/m^3 with the composition of equilibrium at (T, P).
Eigen::VectorXd equilibriumDensities(const char* name, double T, double P)
{
    MixtureOptions options(name);
    options.setStateModel("Equil");
    Mixture equil(options);
    equil.setState(&P, &T, 1);
    Eigen::VectorXd rho(equil.nSpecies());
    for (int i = 0; i < equil.nSpecies(); ++i)
        rho[i] = equil.X()[i]*equil.numberDensity()*equil.speciesMw(i)/NA;
    return rho;
}

// Lt^pq of Eq. C.10a to C.10f, typed here from the thesis.
Eigen::Matrix3d reducedMatrix(Mixture& mix)
{
    const Eigen::ArrayXd Q11 = mix.collisionDB().Q11ei();
    const Eigen::ArrayXd Q12 = mix.collisionDB().Q12ei();
    const Eigen::ArrayXd Q13 = mix.collisionDB().Q13ei();
    const Eigen::ArrayXd Q14 = mix.collisionDB().Q14ei();
    const Eigen::ArrayXd Q15 = mix.collisionDB().Q15ei();
    const double Q22 = mix.collisionDB().Q22ee();
    const double Q23 = mix.collisionDB().Q23ee();
    const double Q24 = mix.collisionDB().Q24ee();
    const double xe = mix.X()[0];
    const double root2 = std::sqrt(2.);

    Eigen::Matrix3d L = Eigen::Matrix3d::Zero();
    for (int j = 1; j < mix.nSpecies(); ++j) {
        const double x = mix.X()[j];
        L(0,0) += x*Q11[j];
        L(0,1) += x*(5./2.*Q11[j] - 3.*Q12[j]);
        L(1,1) += x*(25./4.*Q11[j] - 15.*Q12[j] + 12.*Q13[j]);
        L(0,2) += x*(35./8.*Q11[j] - 21./2.*Q12[j] + 6.*Q13[j]);
        L(1,2) += x*(175./16.*Q11[j] - 315./8.*Q12[j] + 57.*Q13[j]
            - 30.*Q14[j]);
        L(2,2) += x*(1225./64.*Q11[j] - 735./8.*Q12[j] + 399./2.*Q13[j]
            - 210.*Q14[j] + 90.*Q15[j]);
    }
    L(1,1) += xe*root2*Q22;
    L(1,2) += xe*root2*(7./4.*Q22 - 2.*Q23);
    L(2,2) += xe*root2*(77./16.*Q22 - 7.*Q23 + 5.*Q24);
    L(1,0) = L(0,1);
    L(2,0) = L(0,2);
    L(2,1) = L(1,2);
    return L;
}

struct Property {
    std::string name;
    Eigen::VectorXd value;
};

Eigen::VectorXd one(double x) { return Eigen::VectorXd::Constant(1, x); }

Eigen::VectorXd flat(const Eigen::MatrixXd& m)
{
    return Eigen::Map<const Eigen::VectorXd>(m.data(), m.size());
}

// Every electron property that needs no property of the heavy particles.
std::vector<Property> electronProperties(Mixture& mix)
{
    std::vector<Property> p;
    for (int order = 1; order <= 3; ++order) {
        const std::string o = ", order " + std::to_string(order);
        p.push_back({"conductivity" + o, one(mix.electricConductivity(order))});
        p.push_back({"diffusion coefficient" + o,
            one(mix.electronDiffusionCoefficient(order))});
        p.push_back({"conductivity with field" + o,
            flat(mix.electricConductivityB(order))});
        p.push_back({"diffusion coefficient with field" + o,
            flat(mix.electronDiffusionCoefficientB(order))});
        p.push_back({"alpha" + o, flat(mix.alpha(order))});
        p.push_back({"alpha with field" + o, flat(mix.alphaB(order))});
        if (order == 1)
            continue;
        p.push_back({"heat conductivity" + o,
            one(mix.electronThermalConductivity(order))});
        p.push_back({"heat conductivity with field" + o,
            flat(mix.electronThermalConductivityB(order))});
        // The ratio holds x_e Te/Th (Magin, Eq. 1.58g).  Without Te/Th it
        // is a property of the electrons alone.
        const double back = mix.T()/mix.Te();
        p.push_back({"thermal diffusion ratio" + o,
            one(back*mix.electronThermalDiffusionRatio(order))});
        p.push_back({"thermal diffusion ratio with field" + o,
            flat(back*mix.electronThermalDiffusionRatioB(order))});
        p.push_back({"second thermal diffusion ratios" + o,
            flat(mix.electronThermalDiffusionRatios2(order))});
        p.push_back({"second thermal diffusion ratios with field" + o,
            flat(mix.electronThermalDiffusionRatios2B(order))});
    }
    return p;
}

// Largest difference, relative to the largest entry of the reference.
double gap(const Eigen::VectorXd& value, const Eigen::VectorXd& reference)
{
    return (value - reference).cwiseAbs().maxCoeff()
        / reference.cwiseAbs().maxCoeff();
}

struct Case {
    double T;   // K, temperature of the equilibrium composition
    double P;   // Pa, pressure of the equilibrium composition
    double Te;  // K, electron temperature of the test
};

// Mole fraction of electrons 0.026 and 0.43.
const Case cases[] = {{9000., 10000., 9000.}, {14000., 10000., 12000.}};

// K.  A negative entry stands for the electron temperature.
const double heavyTemperatures[] = {-1., 6000., 3000., 1000., 20000.};

} // namespace

TEST_CASE("Electric conductivity with two temperatures follows Magin Eq. 4.11",
          "[transport][electrons]")
{
    MixtureOptions options("air_11");
    options.setStateModel("ChemNonEqTTv");
    Mixture mix(options);
    REQUIRE(mix.speciesIndex("e-") == 0);
    const double me = mix.speciesMw(0)/NA;

    for (const Case& c : cases) {
        const Eigen::VectorXd rho = equilibriumDensities("air_11", c.T, c.P);
        // Number density from the input alone.
        double n = 0.;
        for (int i = 0; i < mix.nSpecies(); ++i)
            n += rho[i]*NA/mix.speciesMw(i);

        for (double heavy : heavyTemperatures) {
            const double T[] = {heavy < 0. ? c.Te : heavy, c.Te};
            INFO("composition of " << c.T << " K, Th = " << T[0]
                << " K, Te = " << T[1] << " K");
            mix.setState(rho.data(), T, 1);
            const double xe = mix.X()[0];
            REQUIRE(xe > 0.01);

            const Eigen::Matrix3d Lt = reducedMatrix(mix);
            const double factor =
                64.*xe/(75.*KB)*std::sqrt(me/(TWOPI*KB*c.Te));
            const double front = 4./25.*(xe*QE)*(xe*QE)/(KB*KB*c.Te);

            // Eq. 4.11a and 4.11b.
            const double L00 = factor*Lt(0,0), L01 = factor*Lt(0,1);
            const double L11 = factor*Lt(1,1);
            const double sigma1 = front/L00;
            const double sigma2 = front/(L00 - L01*L01/L11);
            // The third order inverts the 3x3 matrix of Eq. C.10 in the same
            // way.
            const double sigma3 = front*Lt.inverse()(0,0)/factor;

            INFO("formula: " << sigma1 << ", " << sigma2 << ", " << sigma3
                << " S/m; library: " << mix.electricConductivity(1) << ", "
                << mix.electricConductivity(2) << ", "
                << mix.electricConductivity(3) << " S/m");
            CHECK(std::abs(mix.electricConductivity(1) - sigma1)
                <= 1.e-10*sigma1);
            CHECK(std::abs(mix.electricConductivity(2) - sigma2)
                <= 1.e-10*sigma2);
            CHECK(std::abs(mix.electricConductivity(3) - sigma3)
                <= 1.e-10*sigma3);
            CHECK(sigma1 < sigma2);

            // Eq. B.6b and C.10g.
            double sum = 0.;
            const Eigen::ArrayXd Q11 = mix.collisionDB().Q11ei();
            for (int j = 1; j < mix.nSpecies(); ++j)
                sum += mix.X()[j]*Q11[j]
                    / (3./(16.*n)*std::sqrt(TWOPI*KB*c.Te/me));
            INFO("diffusion coefficient: formula " << 1./sum << ", library "
                << mix.electronDiffusionCoefficient(1) << " m^2/s");
            CHECK(std::abs(mix.electronDiffusionCoefficient(1)*sum - 1.)
                <= 1.e-10);
        }
    }
}

/*
 * Second-order correction of the friction between electrons and a heavy
 * species in the Stefan-Maxwell system, Magin (2004), Eq. 1.63b with the
 * coefficients of Eq. 1.57g:
 *
 *   phi_ie(2) = 25/4 n kB D_ie/(x_i x_e) Th/Te
 *               Lambda01_ee Lambda01_ie/Lambda11_ee
 *
 * with D_ie of Eq. B.6b, Lambda01_ie of Eq. C.8a and the electron matrices of
 * Eq. C.10.  Eq. C.9b prints it without Th/Te; the two are equal for one
 * temperature.  The number is dimensionless.  With heavy species at rest the
 * friction of the electrons gives the electric conductivity of Eq. 4.11:
 * sigma(2)/sigma(1) = sum x_j Q11_ej / sum x_j Q11_ej (1 + phi_je).
 */
TEST_CASE("Second-order electron correction of Stefan-Maxwell follows Magin Eq. 1.63b",
          "[transport][electrons]")
{
    MixtureOptions options("air_11");
    options.setStateModel("ChemNonEqTTv");
    Mixture mix(options);
    REQUIRE(mix.speciesIndex("e-") == 0);
    const double me = mix.speciesMw(0)/NA;
    const int ns = mix.nSpecies();

    for (const Case& c : cases) {
        const Eigen::VectorXd rho = equilibriumDensities("air_11", c.T, c.P);
        double n = 0.;
        for (int i = 0; i < ns; ++i)
            n += rho[i]*NA/mix.speciesMw(i);

        for (double heavy : heavyTemperatures) {
            const double T[] = {heavy < 0. ? c.Te : heavy, c.Te};
            INFO("composition of " << c.T << " K, Th = " << T[0]
                << " K, Te = " << T[1] << " K");
            mix.setState(rho.data(), T, 1);
            const double xe = mix.X()[0];

            const Eigen::Matrix3d Lt = reducedMatrix(mix);
            const double factor =
                64.*xe/(75.*KB)*std::sqrt(me/(TWOPI*KB*c.Te));
            const double L01ee = factor*Lt(0,1), L11ee = factor*Lt(1,1);
            const Eigen::ArrayXd Q11 = mix.collisionDB().Q11ei();
            const Eigen::ArrayXd Q12 = mix.collisionDB().Q12ei();

            Eigen::ArrayXd phi;
            mix.smCorrectionsElectron(2, phi);
            REQUIRE(phi.size() == ns);
            REQUIRE(phi.allFinite());

            double plain = 0., corrected = 0.;
            for (int i = 1; i < ns; ++i) {
                const double xi = mix.X()[i];
                const double Die = 3./(16.*n)*std::sqrt(TWOPI*KB*c.Te/me)/Q11[i];
                const double L01ie =
                    -factor*xi*T[1]/T[0]*(2.5*Q11[i]-3.*Q12[i]);
                const double expected =
                    25./4.*n*KB*Die/(xi*xe)*T[0]/T[1]*L01ee*L01ie/L11ee;
                INFO(mix.speciesName(i) << ": formula " << expected
                    << ", library " << phi[i]);
                CHECK(std::abs(phi[i]-expected) <= 1.e-10*std::abs(expected));
                plain += xi*Q11[i];
                corrected += xi*Q11[i]*(1.+phi[i]);
            }

            const double ratio =
                mix.electricConductivity(2)/mix.electricConductivity(1);
            CHECK(std::abs(ratio*corrected/plain - 1.) <= 1.e-10);

            // First order has no correction
            mix.smCorrectionsElectron(1, phi);
            CHECK((phi == 0.).all());
        }
    }
}

/*
 * Electron thermal diffusion ratios of every species, Magin (2004), Eq. 1.58g
 * with the coefficients of Eq. 1.57g; Scoggins (2017), Eq. 2.98 and 2.99:
 *
 *   k_i(2) = 5/2 Te/Th x_e Lambda01_ie/Lambda11_ee
 *   k_i(3) = 5/2 Te/Th x_e (Lambda01_ie Lambda22_ee - Lambda02_ie Lambda12_ee)
 *            / (Lambda11_ee Lambda22_ee - Lambda12_ee^2)
 *
 * with the matrices of Magin, Eq. C.8a, C.8b and C.10; for the electron the
 * matrices with index ie are those with ee.  The forces that the ratios stand
 * for sum to zero: sum over the heavy species + Te/Th k_e = 0.
 */
TEST_CASE("Electron thermal diffusion ratios follow Magin Eq. 1.58g",
          "[transport][electrons]")
{
    MixtureOptions options("air_11");
    options.setStateModel("ChemNonEqTTv");
    Mixture mix(options);
    REQUIRE(mix.speciesIndex("e-") == 0);
    const int ns = mix.nSpecies();

    for (const Case& c : cases) {
        const Eigen::VectorXd rho = equilibriumDensities("air_11", c.T, c.P);
        for (double heavy : heavyTemperatures) {
            const double T[] = {heavy < 0. ? c.Te : heavy, c.Te};
            INFO("composition of " << c.T << " K, Th = " << T[0]
                << " K, Te = " << T[1] << " K");
            mix.setState(rho.data(), T, 1);
            const double xe = mix.X()[0], theta = T[1]/T[0];

            // The common factor of the matrices cancels in the ratios
            const Eigen::Matrix3d L = reducedMatrix(mix);
            const Eigen::ArrayXd Q11 = mix.collisionDB().Q11ei();
            const Eigen::ArrayXd Q12 = mix.collisionDB().Q12ei();
            const Eigen::ArrayXd Q13 = mix.collisionDB().Q13ei();

            Eigen::VectorXd k1(ns), k2(ns), k3(ns);
            mix.electronThermalDiffusionRatios(k1.data(), 1);
            mix.electronThermalDiffusionRatios(k2.data(), 2);
            mix.electronThermalDiffusionRatios(k3.data());
            CHECK((k1.array() == 0.).all());
            REQUIRE(k2.allFinite());
            REQUIRE(k3.allFinite());

            const double det = L(1,1)*L(2,2) - L(1,2)*L(1,2);
            for (int i = 0; i < ns; ++i) {
                const double xi = mix.X()[i];
                const double L01 = (i == 0 ? L(0,1) :
                    -xi*theta*(2.5*Q11[i]-3.*Q12[i]));
                const double L02 = (i == 0 ? L(0,2) :
                    -xi*theta*(35./8.*Q11[i]-10.5*Q12[i]+6.*Q13[i]));
                const double second = 2.5*theta*xe*L01/L(1,1);
                const double third =
                    2.5*theta*xe*(L01*L(2,2)-L02*L(1,2))/det;
                INFO(mix.speciesName(i) << ": formula " << second << ", "
                    << third << "; library " << k2[i] << ", " << k3[i]);
                CHECK(std::abs(k2[i]-second) <=
                    1.e-10*std::abs(second) + 1.e-300);
                CHECK(std::abs(k3[i]-third) <=
                    1.e-10*std::abs(third) + 1.e-300);
            }

            // In these ionized states the electrons are pushed down their
            // temperature gradient
            CHECK(k3[0] > 0.);
            CHECK(std::abs(k2.tail(ns-1).sum() + theta*k2[0]) <=
                1.e-12*theta*std::abs(k2[0]));
            CHECK(std::abs(k3.tail(ns-1).sum() + theta*k3[0]) <=
                1.e-12*theta*std::abs(k3[0]));
            // The single number is the entry of the electron
            CHECK(std::abs(mix.electronThermalDiffusionRatio(2) - k2[0]) <=
                1.e-12*k2[0]);
            CHECK(std::abs(mix.electronThermalDiffusionRatio() - k3[0]) <=
                1.e-12*k3[0]);
        }
    }

    // No electrons, no electron thermal diffusion
    Mixture neutral("air_5");
    neutral.equilibrate(5000., 10000.);
    Eigen::VectorXd k = Eigen::VectorXd::Ones(neutral.nSpecies());
    neutral.electronThermalDiffusionRatios(k.data());
    CHECK((k.array() == 0.).all());
}

/*
 * Second-order correction of the friction between two heavy species, Magin
 * (2004), Eq. 1.63a.  It has two parts: one from the matrices of the heavy
 * species, which the library has always had, and one from those of the
 * electrons, with the coefficients of Eq. 1.57g:
 *
 *   25/4 n kB D_ij/(x_i x_j) Lambda01_ie Lambda01_je/Lambda11_ee
 *
 * with Lambda01_ie of Eq. C.8a and Lambda11_ee of Eq. C.10.  The original
 * library left the second part out.  The first part is formed here as the
 * library forms it (Scoggins 2017, Table A.1), so the test is one of the
 * second part.
 */
TEST_CASE("Second-order heavy correction of Stefan-Maxwell holds the electron part of Magin Eq. 1.63a",
          "[transport][electrons]")
{
    MixtureOptions options("air_11");
    options.setStateModel("ChemNonEqTTv");
    Mixture mix(options);
    REQUIRE(mix.speciesIndex("e-") == 0);
    const int ns = mix.nSpecies(), nh = ns-1;
    const double me = mix.speciesMw(0)/NA;

    for (const Case& c : cases) {
        const Eigen::VectorXd rho = equilibriumDensities("air_11", c.T, c.P);
        for (double heavy : heavyTemperatures) {
            const double T[] = {heavy < 0. ? c.Te : heavy, c.Te};
            INFO("composition of " << c.T << " K, Th = " << T[0]
                << " K, Te = " << T[1] << " K");
            mix.setState(rho.data(), T, 1);
            Eigen::ArrayXd x = Eigen::Map<const Eigen::ArrayXd>(mix.X(), ns);
            const double xe = x[0], theta = T[1]/T[0];

            // Part of the heavy species, as in the library
            const Eigen::ArrayXd mi = mix.collisionDB().mass();
            const Eigen::ArrayXd Ast = mix.collisionDB().Astij();
            const Eigen::ArrayXd Bst = mix.collisionDB().Bstij();
            const Eigen::ArrayXd Cst = mix.collisionDB().Cstij();
            const Eigen::ArrayXd nDij = mix.collisionDB().nDij();
            const Eigen::ArrayXd etai = mix.collisionDB().etai();
            Eigen::MatrixXd L01 = Eigen::MatrixXd::Zero(nh,nh);
            Eigen::MatrixXd G = Eigen::MatrixXd::Zero(nh,nh);
            G.diagonal().array() = 4./(15.*KB)*(x*x*mi).tail(nh)/etai;
            for (int j = 0, s = 1; j < nh; ++j, ++s) {
                for (int i = j+1; i < nh; ++i, ++s) {
                    const double a = mi[i+1]/(mi[i+1]+mi[j+1]), b = 1.-a;
                    double f = x[i+1]*x[j+1]/(mi[i+1]+mi[j+1])
                        *(12.*Cst[s]-10.)/(25.*KB*nDij[s]);
                    L01(i,j) = f*mi[i+1];
                    L01(j,i) = f*mi[j+1];
                    L01(i,i) -= L01(j,i);
                    L01(j,j) -= L01(i,j);
                    f = x[i+1]*x[j+1]/(nDij[s]*25.*KB);
                    G(i,j) = G(j,i) = f*a*b*(16.*Ast[s]+12.*Bst[s]-55.);
                    G(i,i) += f*(a*(30.*a+16.*b*Ast[s])+b*b*(25.-12.*Bst[s]));
                    G(j,j) += f*(b*(30.*b+16.*a*Ast[s])+a*a*(25.-12.*Bst[s]));
                }
            }
            const Eigen::MatrixXd beta = G.ldlt().solve(L01.transpose());

            // Matrices of the electrons, Eq. C.8a and C.10
            const Eigen::Matrix3d Lt = reducedMatrix(mix);
            const double factor =
                64.*xe/(75.*KB)*std::sqrt(me/(TWOPI*KB*c.Te));
            const Eigen::ArrayXd Q11 = mix.collisionDB().Q11ei();
            const Eigen::ArrayXd Q12 = mix.collisionDB().Q12ei();
            const double L11ee = factor*Lt(1,1);

            Eigen::ArrayXd phi;
            mix.smCorrectionsHeavy(2, phi);
            REQUIRE(phi.allFinite());
            double largest = 0.;
            for (int j = 0, s = 1; j < nh; ++j, ++s) {
                for (int i = j+1; i < nh; ++i, ++s) {
                    const double heavyPart = 6.25*KB*nDij[s]/(x[i+1]*x[j+1])
                        *beta.col(j).dot(L01.row(i));
                    const double Li =
                        -factor*x[i+1]*theta*(2.5*Q11[i+1]-3.*Q12[i+1]);
                    const double Lj =
                        -factor*x[j+1]*theta*(2.5*Q11[j+1]-3.*Q12[j+1]);
                    const double electronPart =
                        6.25*KB*nDij[s]/(x[i+1]*x[j+1])*Li*Lj/L11ee;
                    INFO(mix.speciesName(i+1) << "-" << mix.speciesName(j+1)
                        << ": heavy part " << heavyPart << ", electron part "
                        << electronPart << ", library " << phi[s]);
                    // The library adds 1e-16 to every mole fraction, which
                    // is seen in the seventh digit for the traces of O2
                    CHECK(std::abs(phi[s]-heavyPart-electronPart) <=
                        1.e-6*(std::abs(heavyPart)+std::abs(electronPart)));
                    largest = std::max(largest, std::abs(electronPart));
                }
            }
            // The part is there to be seen
            CHECK(largest > 1.e-6);

            mix.smCorrectionsHeavy(1, phi);
            CHECK((phi == 0.).all());
        }
    }
}

TEST_CASE("Electron properties do not depend on the heavy temperature",
          "[transport][electrons]")
{
    MixtureOptions options("air_11");
    options.setStateModel("ChemNonEqTTv");
    Mixture mix(options);

    for (double B : {0., 0.5}) {   // T
        mix.setBField(B);
        for (const Case& c : cases) {
            const Eigen::VectorXd rho =
                equilibriumDensities("air_11", c.T, c.P);
            double T[] = {c.Te, c.Te};
            mix.setState(rho.data(), T, 1);
            const std::vector<Property> reference = electronProperties(mix);

            for (double heavy : heavyTemperatures) {
                if (heavy < 0.)
                    continue;
                T[0] = heavy;
                mix.setState(rho.data(), T, 1);
                const std::vector<Property> now = electronProperties(mix);
                REQUIRE(now.size() == reference.size());
                for (std::size_t k = 0; k < now.size(); ++k) {
                    INFO(now[k].name << ", B = " << B << " T, composition of "
                        << c.T << " K, Th = " << heavy << " K, Te = " << c.Te
                        << " K: " << now[k].value.transpose() << " against "
                        << reference[k].value.transpose());
                    REQUIRE(now[k].value.allFinite());
                    CHECK(gap(now[k].value, reference[k].value) <= 1.e-10);
                }
            }
        }
    }
}

TEST_CASE("Electron properties along the magnetic field equal those without",
          "[transport][electrons]")
{
    MixtureOptions options("air_11");
    options.setStateModel("ChemNonEqTTv");
    Mixture mix(options);

    for (double B : {0., 0.5}) {   // T
        mix.setBField(B);
        for (const Case& c : cases) {
            const Eigen::VectorXd rho =
                equilibriumDensities("air_11", c.T, c.P);
            for (double heavy : heavyTemperatures) {
                const double T[] = {heavy < 0. ? c.Te : heavy, c.Te};
                INFO("B = " << B << " T, composition of " << c.T
                    << " K, Th = " << T[0] << " K, Te = " << T[1] << " K");
                mix.setState(rho.data(), T, 1);

                for (int order = 2; order <= 3; ++order) {
                    INFO("order " << order);
                    // The plain heat conductivity never held the pressure.
                    const double plain =
                        mix.electronThermalConductivity(order);
                    const Eigen::Vector3d field =
                        mix.electronThermalConductivityB(order);
                    INFO("heat conductivity " << plain << ", along the field "
                        << field[0] << " W/(m K)");
                    CHECK(std::abs(field[0] - plain) <= 1.e-10*plain);
                    if (B == 0.) {
                        CHECK(std::abs(field[1] - plain) <= 1.e-10*plain);
                        CHECK(field[2] == 0.);
                    }
                }

                // The first-order alpha coefficients are the shares of the
                // heavy species in the friction on the electrons.
                const Eigen::VectorXd alpha = mix.alpha(1);
                INFO("sum of alpha " << alpha.sum());
                CHECK(std::abs(alpha.sum() - 1.) <= 1.e-12);
                CHECK(alpha.minCoeff() >= 0.);
            }
        }
    }
}

TEST_CASE("Electron properties with equal temperatures match one temperature",
          "[transport][electrons]")
{
    MixtureOptions one("air_11");
    one.setStateModel("ChemNonEq1T");
    Mixture single(one);
    MixtureOptions two("air_11");
    two.setStateModel("ChemNonEqTTv");
    Mixture pair(two);

    for (double B : {0., 0.5}) {   // T
        single.setBField(B);
        pair.setBField(B);
        for (const Case& c : cases) {
            const Eigen::VectorXd rho =
                equilibriumDensities("air_11", c.T, c.P);
            const double T[] = {c.Te, c.Te};
            single.setState(rho.data(), T, 1);
            pair.setState(rho.data(), T, 1);
            const std::vector<Property> a = electronProperties(single);
            const std::vector<Property> b = electronProperties(pair);
            REQUIRE(a.size() == b.size());
            for (std::size_t k = 0; k < a.size(); ++k) {
                INFO(a[k].name << ", B = " << B << " T, composition of "
                    << c.T << " K, T = " << c.Te << " K");
                CHECK(gap(b[k].value, a[k].value) <= 1.e-12);
            }
        }
    }
}
