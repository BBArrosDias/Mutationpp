/*
 * Input for which there is no equilibrium, and the linear program that gives
 * the equilibrium solver its first guess.  Every call must end.  A call that
 * cannot be solved gives the failure result of the solver: a negative number
 * of iterations and mole fractions that are all zero.
 */

#include "mutation++.h"
#include "lp.h"
#include <catch.hpp>
#include <cmath>
#include <cstring>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

using namespace Mutation;

namespace {

const double NaN = std::numeric_limits<double>::quiet_NaN();
const double Inf = std::numeric_limits<double>::infinity();

// Collects what is written to the screen while it exists.
struct Screen {
    std::ostringstream text;
    std::streambuf* const former;
    Screen() : former(std::cout.rdbuf(text.rdbuf())) {}
    ~Screen() { std::cout.rdbuf(former); }
};

// A mixture with the element mole fractions and the state of a valid case.
struct Gas {
    Mixture mix;
    std::vector<double> elements;
    double T, P; // K, Pa

    Gas(const MixtureOptions& options, const char* const* names,
        const double* fractions, int count, double T, double P)
        : mix(options), elements(mix.nElements(), 0.), T(T), P(P)
    {
        for (int i = 0; i < count; ++i)
            elements.at(mix.elementIndex(names[i])) = fractions[i];
    }

    std::pair<int, int> solve(
        double temperature, double pressure, const std::vector<double>& z,
        std::vector<double>& x)
    {
        return mix.equilibriumComposition(
            temperature, pressure, z.data(), x.data());
    }
};

// Ionized air, neutral air, and a gas in contact with three solids.
Gas makeGas(const int which)
{
    static const char* const air[] = {"N", "O"};
    static const double airFractions[] = {0.79, 0.21};
    static const char* const ceramic[] = {"C", "O", "Si", "N"};
    static const double ceramicFractions[] = {1./6, 2./6, 1./6, 2./6};
    if (which == 0)
        return Gas(MixtureOptions("air_11"), air, airFractions, 2, 9000., 1.e4);
    if (which == 1)
        return Gas(MixtureOptions("air_5"), air, airFractions, 2, 3000., 1.e5);
    MixtureOptions options;
    options.setSpeciesDescriptor(
        "C O Si CO CO2 O2 SiO SiO2 N2 C(gr) SiC(b) SiO2(b-crt)");
    options.setThermodynamicDatabase("NASA-9");
    options.setStateModel("ChemNonEq1T");
    return Gas(options, ceramic, ceramicFractions, 4, 1600., 101325.);
}

// The call is refused without a word and the next valid call is not harmed.
void checkRefused(
    Gas& gas, double T, double P, const std::vector<double>& z,
    const std::vector<double>& reference)
{
    const int ns = gas.mix.nSpecies();
    std::vector<double> x(ns, 7.);
    std::string written;
    std::pair<int, int> result;
    {
        Screen screen;
        result = gas.solve(T, P, z, x);
        written = screen.text.str();
    }
    CHECK(result.first < 0);
    CHECK(result.second < 0);
    CHECK(written == "");
    for (int j = 0; j < ns; ++j)
        CHECK(x[j] == 0.);

    CHECK(gas.solve(gas.T, gas.P, gas.elements, x).first >= 0);
    for (int j = 0; j < ns; ++j)
        CHECK(x[j] == reference[j]);
}

// Klee-Minty problem with n unknowns:
//   maximize sum_j 2^(n-j) x_j
//   with 2 sum_{j<i} 2^(i-j) x_j + x_i <= 5^i for i = 1..n, and x >= 0.
// The solution is x_n = 5^n with all other x zero.  With the rule of the
// largest coefficient the simplex method visits all 2^n corners, so it needs
// 2^n - 1 exchanges.
std::vector<double> kleeMinty(const int n)
{
    std::vector<double> tableau((n+2)*(n+1), 0.);
    for (int j = 1; j <= n; ++j)
        tableau[j] = std::pow(2., n-j);
    for (int i = 1; i <= n; ++i) {
        tableau[i*(n+1)] = std::pow(5., i);
        for (int j = 1; j < i; ++j)
            tableau[i*(n+1)+j] = -2.*std::pow(2., i-j);
        tableau[i*(n+1)+i] = -1.;
    }
    return tableau;
}

int solveKleeMinty(std::vector<double>& tableau, const int n, double& last)
{
    std::vector<int> right(n), left(n);
    const int result = Numerics::simplex(
        tableau.data(), n, n, n, 0, right.data(), left.data(), 1.e-9);
    last = 0.;
    for (int i = 0; i < n; ++i)
        if (left[i] == n-1)
            last = tableau[(i+1)*(n+1)];
    return result;
}

} // namespace

TEST_CASE("Equilibrium refuses a temperature or pressure that is not positive and finite",
          "[equilibrium]")
{
    for (int which = 0; which < 3; ++which) {
        Gas gas = makeGas(which), fresh = makeGas(which);
        INFO(gas.mix.nSpecies() << " species");
        std::vector<double> reference(gas.mix.nSpecies());
        REQUIRE(fresh.solve(gas.T, gas.P, gas.elements, reference).first >= 0);

        const double bad[][2] = {
            {-100., gas.P}, {0., gas.P}, {NaN, gas.P}, {Inf, gas.P},
            {-Inf, gas.P}, {gas.T, -1.e5}, {gas.T, 0.}, {gas.T, NaN},
            {gas.T, Inf}, {gas.T, -Inf}, {NaN, NaN}, {-1., -1.}};
        for (const auto& state : bad) {
            INFO("T = " << state[0] << " K, P = " << state[1] << " Pa");
            checkRefused(gas, state[0], state[1], gas.elements, reference);
        }
    }
}

TEST_CASE("Equilibrium refuses element fractions that are not finite",
          "[equilibrium]")
{
    for (int which = 0; which < 3; ++which) {
        Gas gas = makeGas(which), fresh = makeGas(which);
        INFO(gas.mix.nSpecies() << " species");
        std::vector<double> reference(gas.mix.nSpecies());
        REQUIRE(fresh.solve(gas.T, gas.P, gas.elements, reference).first >= 0);

        const double bad[] = {NaN, Inf, -Inf};
        for (int i = 0; i < gas.mix.nElements(); ++i) {
            for (const double value : bad) {
                INFO(gas.mix.elementName(i) << " = " << value);
                std::vector<double> z = gas.elements;
                z[i] = value;
                checkRefused(gas, gas.T, gas.P, z, reference);
            }
        }
    }
}

TEST_CASE("Equilibrium ends for extreme temperatures and pressures",
          "[equilibrium]")
{
    // These are positive and finite, so they reach the solver.  Whatever it
    // answers, it must end, give finite numbers and leave the next call alone.
    for (int which = 0; which < 3; ++which) {
        Gas gas = makeGas(which), fresh = makeGas(which);
        const int ns = gas.mix.nSpecies();
        INFO(ns << " species");
        std::vector<double> reference(ns), x(ns);
        REQUIRE(fresh.solve(gas.T, gas.P, gas.elements, reference).first >= 0);

        const double extreme[][2] = {
            {1.e300, gas.P}, {1.e-300, gas.P}, {1., gas.P}, {1.e6, gas.P},
            {gas.T, 1.e300}, {gas.T, 1.e-300}};
        for (const auto& state : extreme) {
            INFO("T = " << state[0] << " K, P = " << state[1] << " Pa");
            std::pair<int, int> result;
            {
                Screen screen; // the solver may report that it found no start
                result = gas.solve(state[0], state[1], gas.elements, x);
            }
            double sum = 0.;
            for (int j = 0; j < ns; ++j) {
                CHECK(std::isfinite(x[j]));
                CHECK(x[j] >= 0.);
                sum += x[j];
            }
            if (result.first < 0)
                CHECK(sum == 0.);
            else
                CHECK(std::abs(sum - 1.) < 1.e-10);

            CHECK(gas.solve(gas.T, gas.P, gas.elements, x).first >= 0);
            for (int j = 0; j < ns; ++j)
                CHECK(std::abs(x[j] - reference[j]) <=
                      1.e-14 + 1.e-9*reference[j]);
        }
    }
}

TEST_CASE("The linear program refuses a tableau that is not finite",
          "[numerics]")
{
    const int n = 4;
    const double bad[] = {NaN, Inf, -Inf};
    double last;

    // The untouched problem is solved.
    std::vector<double> tableau = kleeMinty(n);
    REQUIRE(solveKleeMinty(tableau, n, last) == 0);
    CHECK(tableau[0] == 625.);
    CHECK(last == 625.);

    // One bad number in the objective or in a constraint is refused at once:
    // the tableau comes back as it was.
    for (int k = 0; k < (n+1)*(n+1); ++k) {
        for (const double value : bad) {
            INFO("entry " << k << " = " << value);
            tableau = kleeMinty(n);
            tableau[k] = value;
            const std::vector<double> given = tableau;
            CHECK(solveKleeMinty(tableau, n, last) == -2);
            CHECK(std::memcmp(tableau.data(), given.data(),
                              (n+1)*(n+1)*sizeof(double)) == 0);
        }
    }
}

TEST_CASE("The linear program ends at its limit of exchanges", "[numerics]")
{
    // The limit is 50 (m + n) = 100 n exchanges and the problem needs
    // 2^n - 1: 511 of 900 for n = 9, and 1023 of 1000 for n = 10.
    double last;
    for (int n = 2; n <= 9; ++n) {
        INFO("n = " << n);
        std::vector<double> tableau = kleeMinty(n);
        CHECK(solveKleeMinty(tableau, n, last) == 0);
        CHECK(tableau[0] == std::pow(5., n));
        CHECK(last == std::pow(5., n));
    }
    for (int n = 10; n <= 14; ++n) {
        INFO("n = " << n);
        std::vector<double> tableau = kleeMinty(n);
        CHECK(solveKleeMinty(tableau, n, last) == -3);
    }
}

TEST_CASE("The limit of exchanges also ends the search for a first solution",
          "[numerics]")
{
    // The same problem with one more constraint, sum_j 2^(n-j) x_j = 5^n.
    // Only the solution meets it, so the search for a first point that meets
    // all constraints walks the same 2^n - 1 corners.  Here m = n + 1 and
    // the limit is 50 (2 n + 1): 550 for n = 5, 1050 for n = 10, 1150 for
    // n = 11.
    for (int n = 2; n <= 14; ++n) {
        INFO("n = " << n);
        const int m = n + 1;
        const std::vector<double> plain = kleeMinty(n);
        std::vector<double> tableau((m+2)*(n+1), 0.);
        for (int k = 0; k < (n+1)*(n+1); ++k)
            tableau[k] = plain[k];
        tableau[m*(n+1)] = std::pow(5., n);
        for (int j = 1; j <= n; ++j)
            tableau[m*(n+1)+j] = -std::pow(2., n-j);

        std::vector<int> right(n), left(m);
        const int result = Numerics::simplex(
            tableau.data(), m, n, n, 0, right.data(), left.data(), 1.e-9);
        if (n <= 9) {
            CHECK(result == 0);
            CHECK(tableau[0] == std::pow(5., n));
        } else if (n >= 11)
            CHECK(result == -3);
    }
}

TEST_CASE("The linear program tells an impossible problem from an unbounded one",
          "[numerics]")
{
    // maximize x1 + x2 with x1 + x2 <= 4 and x1 + x2 >= 6: no solution.
    // Rows: objective, the <= constraint, the >= constraint, work space.
    double none[] = {0., 1., 1.,  4., -1., -1.,  6., -1., -1.,  0., 0., 0.};
    int right[2], left[2];
    CHECK(Numerics::simplex(none, 2, 2, 1, 1, right, left, 1.e-9) == -1);

    // maximize x1 + x2 with x1 - x2 <= 4: unbounded.
    double open[] = {0., 1., 1.,  4., -1., 1.,  0., 0., 0.};
    CHECK(Numerics::simplex(open, 1, 2, 1, 0, right, left, 1.e-9) == 1);

    // maximize x1 + x2 with x1 + 2 x2 <= 4 and x1 - x2 = 1: x = (2, 1).
    double fine[] = {0., 1., 1.,  4., -1., -2.,  1., -1., 1.,  0., 0., 0.};
    REQUIRE(Numerics::simplex(fine, 2, 2, 1, 0, right, left, 1.e-9) == 0);
    CHECK(std::abs(fine[0] - 3.) < 1.e-14);
    double x[2] = {0., 0.};
    for (int i = 0; i < 2; ++i)
        if (left[i] < 2)
            x[left[i]] = fine[3*(i+1)];
    CHECK(std::abs(x[0] - 2.) < 1.e-14);
    CHECK(std::abs(x[1] - 1.) < 1.e-14);
}
