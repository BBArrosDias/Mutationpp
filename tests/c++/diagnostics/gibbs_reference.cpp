// Standalone ideal-gas / pure-solid reference for the M1 carbon and mineral grids.
// Uses only species data and stoichiometry from Mutation++ for the reference.
#include "mutation++.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

using Eigen::MatrixXd;
using Eigen::VectorXd;
using Mutation::Thermodynamics::Thermodynamics;

namespace {

// Maximize b.lambda subject to A.lambda <= g for solids and
// sum(exp(A.lambda-g)) <= 1 for the gas. Redundant individual gas
// inequalities improve conditioning far from the gas boundary.
VectorXd interior(const MatrixXd& A, const VectorXd& g, const VectorXd& b, int ng)
{
    VectorXd l = VectorXd::Constant(b.size(), -150.);
    auto objective = [&](const VectorXd& x, double t) {
        const VectorXd slack = g-A*x;
        const double h = 1.-(-slack.head(ng)).array().exp().sum();
        if (slack.minCoeff() <= 0. || h <= 0.)
            return HUGE_VAL;
        return -b.dot(x)-t*(slack.array().log().sum()+std::log(h));
    };
    const auto B = A.topRows(ng);
    for (double t = 1.; t >= 1.e-10; t *= .1) {
        for (int iter = 0; iter < 80; ++iter) {
            const VectorXd s = g-A*l;
            const VectorXd y = (-s.head(ng)).array().exp();
            const double h = 1.-y.sum();
            const VectorXd v = B.transpose()*y/h;
            const VectorXd grad = t*(A.transpose()*s.cwiseInverse()+v)-b;
            const MatrixXd H = t*(A.transpose()*s.array().square().inverse().matrix().asDiagonal()*A
                + B.transpose()*y.asDiagonal()*B/h + v*v.transpose());
            const VectorXd step = H.ldlt().solve(-grad);
            if (!step.allFinite() || -grad.dot(step) < 1.e-16)
                break;
            double a = 1.;
            const double initial = objective(l,t);
            while (a > 1.e-14 && objective(l+a*step,t) > initial+.01*a*grad.dot(step))
                a *= .5;
            if (a <= 1.e-14)
                break;
            l += a*step;
        }
    }
    return l;
}

// Enumerate phase subsets, solve the active constraints and atom balances,
// then certify by primal feasibility and complementary dual inequalities.
// Phase zero denotes the gas. Its amount may vanish.
VectorXd reference(const MatrixXd& A, const VectorXd& g, const VectorXd& b,
                   int ng, double& gap, double& closure)
{
    const int ne = b.size(), ns = g.size(), np = ns-ng+1;
    const auto B = A.topRows(ng);
    const VectorXd seed = interior(A,g,b,ng);
    for (int mask = 1; mask < (1<<np); ++mask) {
        std::vector<int> phases;
        for (int j = 0; j < np; ++j)
            if (mask & (1<<j)) phases.push_back(j);
        const int n = phases.size();
        if (n > ne) continue;
        VectorXd l = seed, amounts = VectorXd::Zero(n);
        MatrixXd D(ne,n);
        VectorXd c(n);
        for (int iter = 0; iter < 30; ++iter) {
            const VectorXd q = A*l-g;
            const VectorXd y = q.head(ng).array().exp();
            if (!y.allFinite()) break;
            for (int i = 0; i < n; ++i) {
                const int j = ng+phases[i]-1;
                if (phases[i]) {
                    D.col(i) = A.row(j).transpose();
                    c[i] = q[j];
                } else {
                    D.col(i) = B.transpose()*y;
                    c[i] = y.sum()-1.;
                }
            }
            if (iter == 0) amounts = D.colPivHouseholderQr().solve(b);
            VectorXd r(ne+n);
            r << D*amounts-b, c;
            if (!r.allFinite()) break;
            if (r.cwiseAbs().maxCoeff() < 1.e-13) {
                if (amounts.minCoeff() < -1.e-12 || y.sum() > 1.+1.e-10 ||
                    (ns > ng && q.tail(ns-ng).maxCoeff() > 1.e-10)) break;
                VectorXd x = VectorXd::Zero(ns);
                for (int i = 0; i < n; ++i) {
                    const double a = std::max(0., amounts[i]);
                    if (phases[i]) x[ng+phases[i]-1] = a;
                    else x.head(ng) = a*y;
                }
                closure = (A.transpose()*x-b).cwiseAbs().maxCoeff();
                double G = x.dot(g);
                const double gas = x.head(ng).sum();
                for (int j = 0; j < ng; ++j)
                    if (x[j] > 0.) G += x[j]*std::log(x[j]/gas);
                gap = std::abs(G-b.dot(l));
                if (closure < 1.e-11 && gap < 1.e-9) return x/x.sum();
                break;
            }
            MatrixXd J = MatrixXd::Zero(ne+n,ne+n);
            if (mask & 1)
                J.topLeftCorner(ne,ne) = amounts[0]*B.transpose()*y.asDiagonal()*B;
            J.topRightCorner(ne,n) = D;
            J.bottomLeftCorner(n,ne) = D.transpose();
            const VectorXd dl = J.colPivHouseholderQr().solve(-r);
            if (!dl.allFinite() || dl.head(ne).norm() > 100.) break;
            l += dl.head(ne);
            amounts += dl.tail(n);
        }
    }
    throw std::runtime_error("No certified reference");
}

} // namespace

int mineralGrid()
{
    const std::string gases = "Mg MgO Si SiO SiO2 O O2 Fe FeO ";
    const std::string sets[] = {
        "MgO(cr) Mg2SiO4(cr) MgSiO3(III) SiO2(b-crt) Fe(c) Fe3O4(cr),above Fe2O3(cr),above",
        "Fe2O3(cr),above Fe3O4(cr),above Fe(c) SiO2(b-crt) MgSiO3(III) Mg2SiO4(cr) MgO(cr)",
        "MgSiO3(III) Mg2SiO4(cr) Fe2O3(cr),above",
        "MgO(cr) SiO2(b-crt) Fe(c)"};
    std::cout << std::setprecision(16)
              << "set Mg Si Fe O K Pa steps Newton gas gap closure max_dx\n";
    int failures = 0;
    for (int k = 0; k < 4; ++k) {
        Thermodynamics m(gases+sets[k], "NASA-9", "ChemNonEq1T");
        VectorXd b(m.nElements()), g(m.nSpecies()), x(m.nSpecies());
        for (int T : {1300,1500,1600}) for (int O : {6,9,10,12,16}) {
            b[m.elementIndex("Mg")] = 3;
            b[m.elementIndex("Si")] = 2;
            b[m.elementIndex("Fe")] = 2;
            b[m.elementIndex("O")] = O;
            b /= b.sum();
            for (int j = 0; j < m.nSpecies(); ++j)
                if (!m.speciesThermoValidAtT(j,T)) return 2;
            m.speciesGOverRT(T,100000.,g.data());
            double gap, closure;
            const auto ref = reference(m.elementMatrix(),g,b,m.nGas(),gap,closure);
            const auto stats = m.equilibriumComposition(T,100000.,b.data(),x.data());
            const double error = (ref-x).cwiseAbs().maxCoeff();
            std::cout << k << " 3 2 2 " << O << ' ' << T << " 100000 "
                      << stats.first << ' ' << stats.second << ' ' << ref.head(m.nGas()).sum()
                      << ' ' << gap << ' ' << closure << ' ' << error << '\n';
            if (stats.first < 0 || stats.second < 0 || !x.allFinite() || error > 1.e-8)
                ++failures;
        }
    }
    return failures ? 1 : 0;
}

int main(int argc, char** argv)
{
    if (argc == 2 && std::string(argv[1]) == "--minerals") return mineralGrid();
    if (argc != 1) return 2;
    const std::string sets[] = {"", " C(gr)", " C(gr) SiC(b)",
        " C(gr) SiC(b) SiO2(b-crt)", " SiO2(b-crt) SiC(b) C(gr)"};
    std::cout << std::setprecision(16)
              << "set N C O K Pa steps Newton gas graphite SiC silica gap closure max_dx\n";
    int failures = 0;
    for (int k = 0; k < 5; ++k)
    for (int N : {0,2}) {
        const std::string gases = "C O Si CO CO2 O2 SiO SiO2";
        Thermodynamics m(gases+(N ? " N2" : "")+sets[k], "NASA-9", "ChemNonEq1T");
        for (int C : {1,2}) for (int O : {1,2,4})
        for (int T : {1300,1600,1900}) for (int P : {1000,101325}) {
            VectorXd b(m.nElements()), g(m.nSpecies()), x(m.nSpecies());
            b[m.elementIndex("C")] = C;
            b[m.elementIndex("O")] = O;
            b[m.elementIndex("Si")] = 1;
            if (N) b[m.elementIndex("N")] = N;
            b /= b.sum();
            m.speciesGOverRT(T,P,g.data());
            double gap, closure;
            VectorXd ref;
            try {
                ref = reference(m.elementMatrix(),g,b,m.nGas(),gap,closure);
            } catch (const std::runtime_error&) {
                std::cerr << "Uncertified " << k << ' ' << N << ' ' << C
                          << ' ' << O << ' ' << T << ' ' << P << '\n';
                ++failures;
                continue;
            }
            const auto stats = m.equilibriumComposition(T,P,b.data(),x.data());
            std::cout << k << ' ' << N << ' ' << C << ' ' << O << ' ' << T << ' ' << P
                      << ' ' << stats.first << ' ' << stats.second << ' ' << ref.head(m.nGas()).sum();
            for (auto name : {"C(gr)", "SiC(b)", "SiO2(b-crt)"}) {
                const int j = m.speciesIndex(name);
                std::cout << ' ' << (j < 0 ? 0. : ref[j]);
            }
            std::cout << ' ' << gap << ' ' << closure << ' ';
            if (stats.first < 0 || stats.second < 0) {
                std::cout << "NA";
                ++failures;
            } else {
                const double error = (ref-x).cwiseAbs().maxCoeff();
                std::cout << error;
                if (!x.allFinite() || error > 1.e-8) ++failures;
            }
            std::cout << '\n';
        }
    }
    return failures ? 1 : 0;
}
