/**
 * @file ElectronicPartitionTable.h
 *
 * @brief Derivative-consistent interpolation of electronic partition functions.
 */

/*
 * Copyright 2014-2020 von Karman Institute for Fluid Dynamics (VKI)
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


#ifndef THERMO_ELECTRONIC_PARTITION_TABLE_H
#define THERMO_ELECTRONIC_PARTITION_TABLE_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace Mutation {
    namespace Thermodynamics {

/**
 * Electronic partition function, energy and heat capacity of a set of species
 * at one temperature. Internal to the experimental RRHO-Hermite database.
 *
 * With x = ln(T) and f(x) = ln(Z/g0), the energy is E/(RT) = f' and the heat
 * capacity is Cv/R = f' + f''. Each species stores one quintic in x per
 * interval, matching f, f' and f'' from direct sums at both ends. All three
 * properties come from that single polynomial, so Cv is the exact temperature
 * derivative of the interpolated energy and S/R = f + f' is consistent.
 *
 * An interval is used only if
 *  - the Bernstein coefficients of E/(RT) and Cv/R are all positive, which
 *    bounds both above zero everywhere in the interval, and
 *  - sampled interior values agree with direct sums to maxRelativeError.
 * Below the first interval failing either test (counting down from the highest
 * temperature) and outside the table range, the direct sum is evaluated. The
 * polynomials match the direct sums at every knot, so this switch introduces
 * no jump in energy or heat capacity beyond rounding.
 */
class ElectronicPartitionTable
{
public:

    struct Level {
        double g;     ///< degeneracy
        double theta; ///< characteristic temperature in K
    };

    struct Properties {
        double lnz;    ///< ln(Z), including the ground degeneracy
        double energy; ///< E/(RT)
        double cv;     ///< Cv/R
    };

    static constexpr double maxRelativeError() { return 1.0e-6; }

    /**
     * @param species electronic levels of each species, in any order. The
     *                energy origin is kept if the lowest level is not at zero. A
     *                species without levels returns zero for all properties.
     */
    explicit ElectronicPartitionTable(
        std::vector<std::vector<Level>> species, int intervals = 1024,
        double low = 50.0, double high = 50000.0)
        : m_low(low), m_high(high), m_intervals(intervals),
          m_h(std::log(high/low)/intervals), m_species(species.size())
    {
        for (std::size_t s = 0; s < species.size(); ++s) {
            Electronic& e = m_species[s];
            e.levels.swap(species[s]);
            std::sort(e.levels.begin(), e.levels.end(),
                [](const Level& a, const Level& b) { return a.theta < b.theta; });
            // Measure levels from the lowest and merge those degenerate with it.
            if (!e.levels.empty())
                e.origin = e.levels.front().theta;
            for (Level& level : e.levels)
                level.theta -= e.origin;
            std::size_t ground = 0;
            while (ground < e.levels.size() && e.levels[ground].theta == 0.0)
                e.g0 += e.levels[ground++].g;
            e.levels.erase(e.levels.begin(), e.levels.begin()+ground);
            e.lng0 = e.g0 > 0.0 ? std::log(e.g0) : 0.0;
            if (!e.levels.empty() && e.g0 > 0.0)
                e.column = m_columns++;
        }

        m_coefficients.resize(std::size_t(m_intervals)*m_columns);
        for (Electronic& e : m_species)
            if (e.column >= 0)
                fit(e);
    }

    /// Evaluates every species, in the order given to the constructor.
    void evaluate(double T, Properties* const p) const
    {
        // Written so that NaN also takes the direct path.
        const bool inside = T >= m_low && T < m_high;
        int interval = -1;
        double u = 0.0;
        if (inside && m_columns > 0) {
            u = std::log(T/m_low)/m_h;
            interval = std::min(int(u), m_intervals-1);
            u -= interval;
        }

        for (std::size_t s = 0; s < m_species.size(); ++s) {
            const Electronic& e = m_species[s];
            if (e.column < 0)
                p[s] = {0.0, 0.0, 0.0};
            else if (interval >= e.first)
                p[s] = polynomial(row(interval)[e.column], u);
            else
                p[s] = direct(e, T);
            p[s].lnz += e.lng0;
            if (e.origin != 0.0) {
                p[s].lnz -= e.origin/T;
                p[s].energy += e.origin/T;
            }
        }
    }

    int nIntervals() const { return m_intervals; }

    /// Temperature of knot i in K, from 0 to nIntervals().
    double knot(int i) const { return m_low*std::exp(i*m_h); }

    /// First interval of a species which uses the polynomial. Equals
    /// nIntervals() if every interval uses the direct sum.
    int firstInterpolated(int species) const { return m_species[species].first; }

private:

    typedef std::array<double, 6> Quintic;

    struct Electronic {
        std::vector<Level> levels; // excited levels, ascending
        double origin = 0.0; // lowest level in K
        double g0 = 0.0;
        double lng0 = 0.0;
        int column = -1;
        int first = 0;
    };

    Quintic* row(int i) { return &m_coefficients[std::size_t(i)*m_columns]; }
    const Quintic* row(int i) const {
        return &m_coefficients[std::size_t(i)*m_columns];
    }

    /// Direct sum of ln(Z/g0) and its derivatives. Relative accuracy is kept
    /// even when the excited population is far below machine precision.
    static Properties direct(const Electronic& e, double T)
    {
        double w0 = 0.0, w1 = 0.0, w2 = 0.0;
        for (const Level& level : e.levels) {
            // Remaining levels are negligible relative to the first one.
            if (level.theta - e.levels.front().theta > 60.0*T)
                break;
            const double x = level.theta/T;
            const double w = level.g*std::exp(-x);
            if (w == 0.0)
                break;
            w0 += w;
            w1 += w*x;
            w2 += w*x*x;
        }
        const double z = e.g0 + w0;
        const double mean = w1/z;
        return {std::log1p(w0/e.g0), mean, w2/z - mean*mean};
    }

    Properties polynomial(const Quintic& c, double u) const
    {
        const double f = c[0]+u*(c[1]+u*(c[2]+u*(c[3]+u*(c[4]+u*c[5]))));
        const double p = (c[1]+u*(2.*c[2]+u*(3.*c[3]+u*(4.*c[4]+u*5.*c[5]))))/m_h;
        const double q = (2.*c[2]+u*(6.*c[3]+u*(12.*c[4]+u*20.*c[5])))/(m_h*m_h);
        return {f, p, p+q};
    }

    /// True if the quartic a(u) is certainly positive for all u in [0,1].
    static bool certainlyPositive(const std::array<double, 5>& a)
    {
        // Bernstein coefficients bound the polynomial by convexity.
        return a[0] > 0.0 && a[0]+a[1]/4. > 0.0 &&
            a[0]+a[1]/2.+a[2]/6. > 0.0 &&
            a[0]+.75*a[1]+a[2]/2.+a[3]/4. > 0.0 &&
            a[0]+a[1]+a[2]+a[3]+a[4] > 0.0;
    }

    bool acceptable(const Electronic& e, const Quintic& c, int i) const
    {
        const double h = m_h;
        const std::array<double, 5> p{{
            c[1]/h, 2.*c[2]/h, 3.*c[3]/h, 4.*c[4]/h, 5.*c[5]/h}};
        const std::array<double, 5> cv{{
            p[0]+2.*c[2]/(h*h), p[1]+6.*c[3]/(h*h), p[2]+12.*c[4]/(h*h),
            p[3]+20.*c[5]/(h*h), p[4]}};
        if (!certainlyPositive(p) || !certainlyPositive(cv))
            return false;
        for (double u : {.25, .5, .75}) {
            const Properties a = polynomial(c, u);
            const Properties b = direct(e, m_low*std::exp((i+u)*h));
            const double tol = maxRelativeError();
            // Negated to reject NaN.
            if (!(std::abs(a.energy-b.energy) <= tol*b.energy &&
                  std::abs(a.cv-b.cv) <= tol*b.cv))
                return false;
        }
        return true;
    }

    void fit(Electronic& e)
    {
        const double h = m_h;
        Properties right = direct(e, knot(m_intervals));
        e.first = m_intervals;
        for (int i = m_intervals-1; i >= 0; --i) {
            const Properties left = direct(e, knot(i));
            const double b = h*left.energy;
            const double c = .5*h*h*(left.cv-left.energy);
            const double d = right.lnz-left.lnz-b-c;
            const double s = h*right.energy-b-2.*c;
            const double k = h*h*(right.cv-right.energy)-2.*c;
            const Quintic q{{left.lnz, b, c,
                10.*d-4.*s+.5*k, -15.*d+7.*s-k, 6.*d-3.*s+.5*k}};
            if (!acceptable(e, q, i))
                break;
            row(i)[e.column] = q;
            e.first = i;
            right = left;
        }
    }

private:

    double m_low;
    double m_high;
    int m_intervals;
    double m_h;
    int m_columns = 0;
    std::vector<Electronic> m_species;
    std::vector<Quintic> m_coefficients; // [interval][column]

}; // class ElectronicPartitionTable

    } // namespace Thermodynamics
} // namespace Mutation

#endif // THERMO_ELECTRONIC_PARTITION_TABLE_H
