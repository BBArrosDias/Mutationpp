/**
 * @file Nasa7Polynomial.cpp
 *
 * @brief Implementation of Nasa7Polynomial class.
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

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>

#include "Nasa7Polynomial.h"
#include "Utilities.h"

using namespace std;

namespace Mutation {
    namespace Thermodynamics {

namespace {

/**
 * Returns the columns of a line from start, counted from zero, over the given
 * width. A line which ends before them gives what is there.
 */
std::string columns(
    const std::string& line, const std::size_t start, const std::size_t width)
{
    return (start < line.size() ? line.substr(start, width) : std::string());
}

/**
 * Reads a coefficient as a Fortran formatted read does, which is what defines
 * the NASA-7 format. Blanks are ignored, the exponent may be written with D
 * and its letter may be missing: 1.5D+01, 1.5E 01 and 1.5+01 are all 15.
 */
double fortranReal(const std::string& field)
{
    std::string number;
    for (std::size_t i = 0; i < field.size(); ++i) {
        const char c = field[i];
        if (c != ' ' && c != '\t')
            number += (c == 'D' || c == 'd' ? 'E' : c);
    }

    // A sign inside the mantissa starts an exponent without its letter
    for (std::size_t i = 1; i < number.size(); ++i) {
        if (number[i] == 'E' || number[i] == 'e')
            break;
        if (number[i] == '+' || number[i] == '-') {
            number.insert(i, 1, 'E');
            break;
        }
    }

    return std::atof(number.c_str());
}

} // anonymous namespace

std::string Nasa7Polynomial::expandTabs(const std::string& line)
{
    if (line.find('\t') == std::string::npos)
        return line;

    std::string expanded;
    for (std::size_t i = 0; i < line.size(); ++i) {
        if (line[i] == '\t')
            expanded.append(8 - expanded.size() % 8, ' ');
        else
            expanded += line[i];
    }
    return expanded;
}

Nasa7Polynomial::Nasa7Polynomial(const Nasa7Polynomial &to_copy)
{
    *this = to_copy;
}

Nasa7Polynomial &Nasa7Polynomial::operator=(const Nasa7Polynomial &to_copy)
{
    // Avoid self-assignment
    if (&to_copy != this) {    
        for (int i = 0; i < m_nr+1; i++)
            mp_tbounds[i] = to_copy.mp_tbounds[i];

        for (int i = 0; i < m_nr; ++i)
            for (int j = 0; j < m_nc; ++j)
                mp_coefficients[i][j] = to_copy.mp_coefficients[i][j];
    }
    
    // Enable cascading assignment
    return *this;
}

void Nasa7Polynomial::cp(const double *const p_params, double &cp) const
{
    int index = tRange(p_params[0]);
    
    cp = mp_coefficients[index][0] +
         mp_coefficients[index][1] * p_params[0] +
         mp_coefficients[index][2] * p_params[1] +
         mp_coefficients[index][3] * p_params[2] +
         mp_coefficients[index][4] * p_params[3];
}

void Nasa7Polynomial::enthalpy(const double *const p_params, double &h) const
{
    int index = tRange(p_params[0]);
    
    h = mp_coefficients[index][0] +
        mp_coefficients[index][1] * p_params[1] +
        mp_coefficients[index][2] * p_params[2] +
        mp_coefficients[index][3] * p_params[3] +
        mp_coefficients[index][4] * p_params[4] +
        mp_coefficients[index][5] * p_params[5];
}

void Nasa7Polynomial::entropy(const double *const p_params, double &s) const
{
    int index = tRange(p_params[1]);
    
    s = mp_coefficients[index][0] * p_params[0] +
        mp_coefficients[index][1] * p_params[1] +
        mp_coefficients[index][2] * p_params[2] +
        mp_coefficients[index][3] * p_params[3] +
        mp_coefficients[index][4] * p_params[4] +
        mp_coefficients[index][6];
}

void Nasa7Polynomial::gibbs(const double *const p_params, double &g) const
{
    int index = tRange(p_params[0]);
    
    g = mp_coefficients[index][0] * p_params[1] +
        mp_coefficients[index][1] * p_params[2] +
        mp_coefficients[index][2] * p_params[3] +
        mp_coefficients[index][3] * p_params[4] +
        mp_coefficients[index][4] * p_params[5] +
        mp_coefficients[index][5] * p_params[6] -
        mp_coefficients[index][6];
}

void Nasa7Polynomial::setConstantCpRange()
{
    const double infinity = std::numeric_limits<double>::infinity();
    const double T = mp_tbounds[2];
    
    // An entry whose temperature limits cannot be used keeps its polynomials
    mp_tbounds[3] = infinity;
    if (!(T > mp_tbounds[0]))
        return;
    
    double params[7], cp, h, s;
    computeParams(T, params, CP);
    this->cp(params, cp);
    computeParams(T, params, ENTHALPY);
    enthalpy(params, h);
    computeParams(T, params, ENTROPY);
    entropy(params, s);
    
    // Cp/Ru = a1, H/Ru/T = a1 + a6/T, S/Ru = a1 ln(T) + a7
    std::fill(mp_coefficients[2], mp_coefficients[2]+m_nc, 0.0);
    mp_coefficients[2][0] = cp;
    mp_coefficients[2][5] = (h - cp) * T;
    mp_coefficients[2][6] = s - cp * std::log(T);
    mp_tbounds[3] = T;
}

void Nasa7Polynomial::computeParams(const double &T, double *const params, 
    const ThermoFunction func)
{
    double T2, T3, T4;
    
    T2 = T*T;
    T3 = T2*T;
    T4 = T3*T;
    
    if (func == CP) {
        params[0] = T;
        params[1] = T2;
        params[2] = T3;
        params[3] = T4;
    }
    
    if (func == ENTHALPY) {
        params[0] = T;
        params[1] = T*0.5;
        params[2] = T2/3.0;
        params[3] = T3*0.25;
        params[4] = T4*0.2;
        params[5] = 1.0/T;
    }
    
    if (func == ENTROPY) {
        params[0] = log(T);
        params[1] = T;
        params[2] = T2*0.5;
        params[3] = T3/3.0;
        params[4] = T4*0.25;
    }
    
    if (func == GIBBS) {
        params[0] = T;
        params[1] = 1.0-log(T);
        params[2] = -T/2.0;
        params[3] = -T2/6.0;
        params[4] = -T3/12.0;
        params[5] = -T4/20.0;
        params[6] = 1.0/T;
    }
}

void Nasa7Polynomial::useSinglePolynomial()
{
    const double infinity = std::numeric_limits<double>::infinity();
    const double* const p_lower = mp_coefficients[0];
    const double* const p_upper = mp_coefficients[1];
    const bool no_lower = (std::count(p_lower, p_lower+m_nc, 0.0) == m_nc);
    const bool no_upper = (std::count(p_upper, p_upper+m_nc, 0.0) == m_nc);

    // The common temperature of such an entry says nothing. It may equal the
    // low or the high temperature or lie between them.
    if (no_upper && !no_lower)
        mp_tbounds[1] = infinity;
    else if (no_lower && !no_upper)
        mp_tbounds[1] = -infinity;
}

std::istream &operator>>(istream &in, Nasa7Polynomial &n7)
{
    // An entry has four lines
    std::string line[4];
    for (int i = 0; i < 4; ++i) {
        std::getline(in, line[i]);
        line[i] = Nasa7Polynomial::expandTabs(line[i]);
    }

    // First line: the low, high and common temperature in columns 46-55,
    // 56-65 and 66-75
    n7.mp_tbounds[0] = atof(columns(line[0], 45, 10).c_str());
    n7.mp_tbounds[2] = atof(columns(line[0], 55, 10).c_str());
    n7.mp_tbounds[1] = atof(columns(line[0], 65, 10).c_str());

    // Next lines: seven coefficients of the upper range and then seven of the
    // lower range, five on a line in fields of 15 columns
    for (int i = 0; i < 14; ++i) {
        const double coefficient =
            fortranReal(columns(line[1 + i/5], 15*(i%5), 15));
        if (i < 7)
            n7.mp_coefficients[1][i] = coefficient;
        else
            n7.mp_coefficients[0][i-7] = coefficient;
    }

    n7.useSinglePolynomial();
    n7.setConstantCpRange();

    return in;
}

    } // namespace Thermodynamics
} // namespace Mutation

