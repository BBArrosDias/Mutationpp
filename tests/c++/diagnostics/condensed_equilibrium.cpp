// Standalone M1 reproducer. Run one case per process with a timeout.
// See docs/oxidation-dev/m1-m2-coupled.md for build and input details.
#include "mutation++.h"
#include <Eigen/Core>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>

int main(int argc, char** argv)
{
    using namespace Mutation::Thermodynamics;
    const std::string mode = argc == 2 ? argv[1] : "";
    const bool nitrogen = mode == "stability" || mode == "control";
    if (!nitrogen && mode != "retry" && mode != "redistribute") {
        std::cerr << "Choose control, stability, retry or redistribute\n";
        return 2;
    }

    const double T = mode == "retry" ? 1300. : nitrogen ? 1600. : 1900.;
    const double P = mode == "redistribute" || mode == "control" ? 1000. : 101325.;
    std::string species = "C O Si CO CO2 O2 SiO SiO2 ";
    if (nitrogen)
        species += "N2 ";
    Thermodynamics gas(species + "C(gr) SiC(b) SiO2(b-crt)", "NASA-9", "ChemNonEq1T");
    Eigen::VectorXd z(gas.nElements()), x(gas.nSpecies());
    z[gas.elementIndex("C")] = mode == "redistribute" ? 2. : 1.;
    z[gas.elementIndex("Si")] = 1.;
    z[gas.elementIndex("O")] = nitrogen ? 2. : 1.;
    if (nitrogen)
        z[gas.elementIndex("N")] = 2.;
    z /= z.sum();

    const auto stats = gas.equilibriumComposition(T, P, z.data(), x.data(), GLOBAL);
    if (stats.first < 0 || stats.second < 0 || !x.allFinite() ||
        x.minCoeff() < 0. || std::abs(x.sum() - 1.) > 1.e-10)
        return 1;
    Eigen::VectorXd atoms = gas.elementMatrix().transpose() * x;
    atoms /= atoms.sum();
    const double error = (atoms - z).cwiseAbs().maxCoeff();
    std::cout << std::setprecision(12) << "steps " << stats.first
              << " Newton " << stats.second << " element error " << error << '\n';
    if (!std::isfinite(error) || error > 1.e-10)
        return 1;

    // SiO2(s) + 3 C(gr) -> SiC(s) + 2 CO(g). Pure condensed activities are 1.
    // speciesGOverRT already includes pressure, leaving the gas mixing term.
    Eigen::VectorXd g(x.size());
    gas.speciesGOverRT(T, P, g.data());
    const int co = gas.speciesIndex("CO");
    const int c = gas.speciesIndex("C(gr)");
    const int sic = gas.speciesIndex("SiC(b)");
    const int silica = gas.speciesIndex("SiO2(b-crt)");
    if (mode == "retry") {
        // With no gas, a gas-phase CO fraction is undefined. Test the
        // gas stability inequality and the unique solid atom balance.
        Eigen::VectorXd lambda(z.size());
        gas.elementPotentials(lambda.data());
        const Eigen::VectorXd q = gas.elementMatrix()*lambda-g;
        const double vapor = q.head(gas.nGas()).array().exp().sum();
        std::cout << "Gas stability sum " << vapor << '\n';
        return q.allFinite() && vapor <= 1.+1.e-8 &&
            q.tail(3).cwiseAbs().maxCoeff() < 1.e-8 &&
            x.head(gas.nGas()).isZero(0.) &&
            (x.tail(3).array()-1./3.).abs().maxCoeff() < 1.e-10 ? 0 : 1;
    }
    const double yCO = x[co] / x.head(gas.nGas()).sum();
    const double delta = g[sic] + 2.*(g[co] + std::log(yCO)) - 3.*g[c] - g[silica];
    std::cout << "C(gr) " << x[c] << " SiC " << x[sic] << " silica " << x[silica]
              << " gas CO fraction " << yCO << " deltaG/RT " << delta << '\n';
    // A direction consuming only present reactants must not lower G.
    if (!std::isfinite(delta) || (x[c] > 0. && x[silica] > 0. && delta < -1.e-8)
        || (x[sic] > 0. && yCO > 0. && delta > 1.e-8))
        return 1;
    return 0;
}
