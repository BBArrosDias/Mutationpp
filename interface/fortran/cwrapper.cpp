/**
 * @file cwrapper.cpp
 *
 * @brief Implements the C-wrapper to the Mutation++ library.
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

#include "cwrapper.h"
#include "mutation++.h"

#include <exception>
#include <iostream>
#include <limits>
#include <memory>
#include <string>

#include <Eigen/Dense>

#ifdef _GNU_SOURCE
#include <fenv.h>
#endif

using namespace std;
using namespace Mutation::Thermodynamics;

Mutation::Mixture* p_mix;
double* p_work_species;
double* p_work_element;
//RealVector work_species;

//==============================================================================
std::string char_to_string(F_STRING str, F_STRLEN length)
{
    std::string string(str, length);
    string.erase(0, string.find_first_not_of(' '));
    string.erase(string.find_last_not_of(' ')+1);
    return string;
}

//==============================================================================
void string_to_char(std::string string, F_STRING str, F_STRLEN length)
{
    for (int i = 0; i < length; ++i)
        if (i < string.length())
            str[i] = string[i];
        else
            str[i] = ' ';
}

//==============================================================================
namespace {

// How an error leaves the wrapper.  By default the program ends, as it always
// did.  In the other mode the routine returns to Fortran and the error is kept
// until the caller clears it.
const int ERRORS_STOP = 0;
const int ERRORS_RETURN = 1;

int g_error_mode = ERRORS_STOP;
int g_error_count = 0;       // failed calls since the last clear
std::string g_error_message; // routine and text of the first of them

// Result of a failed function that returns a real number.
const double NOT_A_NUMBER = std::numeric_limits<double>::quiet_NaN();

// Puts a message on one line, because a Fortran string has no line breaks.
std::string one_line(const std::string& text)
{
    std::string line;
    for (const char c : text) {
        const bool space = (c == ' ' || c == '\n' || c == '\t' || c == '\r');
        if (!space)
            line += c;
        else if (!line.empty() && line.back() != ' ')
            line += ' ';
    }
    if (!line.empty() && line.back() == ' ')
        line.pop_back();
    return line;
}

// Deals with the error that is being caught.  Call it in a catch block only.
void failed(const char* const routine) noexcept
{
    // Same message and exit code as an error that nobody catches.
    if (g_error_mode != ERRORS_RETURN)
        std::terminate();

    const bool first = (g_error_count == 0);
    if (g_error_count < std::numeric_limits<int>::max())
        ++g_error_count;
    if (!first)
        return;

    try {
        std::string text;
        try {
            throw;
        } catch (const std::exception& error) {
            text = error.what();
        } catch (...) {
            text = "unknown error";
        }
        g_error_message = std::string(routine) + ": " + one_line(text);
    } catch (...) {
        // No memory for the text.  The count still reports the failure.
    }
}

// Kept out of line, so that a routine pays one comparison for the check.
[[noreturn]] void no_mixture(const char* const routine)
{
    throw Mutation::Error("no mixture")
        << routine << " was called before mpp_initialize.";
}

// Every routine that uses the mixture runs through one of these two, so that
// no C++ exception and no null pointer reaches the Fortran caller.
template <typename Body>
void guard(const char* const routine, Body body) noexcept
{
    try {
        if (p_mix == NULL)
            no_mixture(routine);
        body();
    } catch (...) {
        failed(routine);
    }
}

// The same for a function.  After an error it returns the given value.
template <typename Result, typename Body>
Result guard(const char* const routine, Result after_error, Body body) noexcept
{
    try {
        if (p_mix == NULL)
            no_mixture(routine);
        return body();
    } catch (...) {
        failed(routine);
        return after_error;
    }
}

// Builds the mixture and publishes it only after everything has succeeded.
void create(
    F_STRING mixture, F_STRING state_model, F_STRLEN mixture_length,
    F_STRLEN state_length)
{
//#ifdef _GNU_SOURCE
//    // Enable floating point exception handling
//    feenableexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW);
//#endif

    Mutation::MixtureOptions opts(char_to_string(mixture, mixture_length));
    opts.setStateModel(char_to_string(state_model, state_length));
    auto mix = std::make_unique<Mutation::Mixture>(opts);
    std::unique_ptr<double[]> species(new double[mix->nSpecies()]);
    std::unique_ptr<double[]> elements(new double[mix->nElements()]);
    NAME_MANGLE(destroy)();
    p_mix = mix.release();
    p_work_species = species.release();
    p_work_element = elements.release();
}

} // namespace

//==============================================================================
void NAME_MANGLE(initialize)(
    F_STRING mixture, F_STRING state_model, F_STRLEN mixture_length,
    F_STRLEN state_length)
{
    try {
        create(mixture, state_model, mixture_length, state_length);
    } catch (...) {
        failed("mpp_initialize");
    }
}

int NAME_MANGLE(initialize_status)(
    F_STRING mixture, F_STRING state_model, F_STRLEN mixture_length,
    F_STRLEN state_length)
{
    if (!mixture || !state_model || mixture_length <= 0 || state_length <= 0)
        return -1;
    try {
        create(mixture, state_model, mixture_length, state_length);
        return 0;
    } catch (...) {
        return -1;
    }
}

//==============================================================================
void NAME_MANGLE(destroy)()
{
    delete p_mix;
    delete [] p_work_species;
    delete [] p_work_element;

    p_mix = NULL;
    p_work_species = NULL;
    p_work_element = NULL;
}

//==============================================================================
void NAME_MANGLE(set_error_mode)(const int* const mode)
{
    try {
        if (*mode != ERRORS_STOP && *mode != ERRORS_RETURN)
            throw Mutation::InvalidInputError("error mode", *mode)
                << "The mode is 0, an error ends the program, or 1, the "
                << "routine returns and the error is kept.";
        g_error_mode = *mode;
    } catch (...) {
        failed("mpp_set_error_mode");
    }
}

//==============================================================================
int NAME_MANGLE(error_mode)()
{
    return g_error_mode;
}

//==============================================================================
int NAME_MANGLE(error_count)()
{
    return g_error_count;
}

//==============================================================================
void NAME_MANGLE(error_message)(F_STRING message, F_STRLEN message_length)
{
    const F_STRLEN size = static_cast<F_STRLEN>(g_error_message.size());
    for (F_STRLEN i = 0; i < message_length; ++i)
        message[i] = (i < size ? g_error_message[i] : ' ');
}

//==============================================================================
void NAME_MANGLE(clear_error)()
{
    g_error_count = 0;
    g_error_message.clear();
}

//==============================================================================
int NAME_MANGLE(nelements)()
{
    return guard("mpp_nelements", 0, [] { return p_mix->nElements(); });
}

//==============================================================================
int NAME_MANGLE(nspecies)()
{
    return guard("mpp_nspecies", 0, [] { return p_mix->nSpecies(); });
}

//==============================================================================
int NAME_MANGLE(nreactions)()
{
    return guard("mpp_nreactions", 0, [] { return p_mix->nReactions(); });
}

//==============================================================================
int NAME_MANGLE(n_mass_eqns)()
{
    return guard("mpp_n_mass_eqns", 0, [] { return p_mix->nMassEqns(); });
}

//==============================================================================
int NAME_MANGLE(n_energy_eqns)()
{
    return guard("mpp_n_energy_eqns", 0, [] { return p_mix->nEnergyEqns(); });
}

//==============================================================================
int NAME_MANGLE(element_index)(F_STRING element, F_STRLEN element_length)
{
    return guard("mpp_element_index", 0, [=] {
        return p_mix->elementIndex(char_to_string(element, element_length)) + 1;
    });
}

//==============================================================================
int NAME_MANGLE(species_index)(F_STRING species, F_STRLEN species_length)
{
    return guard("mpp_species_index", 0, [=] {
        return p_mix->speciesIndex(char_to_string(species, species_length)) + 1;
    });
}

//==============================================================================
void NAME_MANGLE(species_name)(int* index, F_STRING species, F_STRLEN species_length)
{
    guard("mpp_species_name", [=] {
        if (*index < 1 || *index > p_mix->nSpecies())
            throw Mutation::InvalidInputError("species index", *index)
                << "The mixture has species 1 to " << p_mix->nSpecies() << ".";
        string_to_char(p_mix->speciesName(*index-1), species, species_length);
    });
}

//==============================================================================
int NAME_MANGLE(has_electrons)()
{
    // An integer, because a Fortran logical is not a C++ bool.
    return guard("mpp_has_electrons", 0, [] {
        return p_mix->hasElectrons() ? 1 : 0;
    });
}

//==============================================================================
double NAME_MANGLE(mixture_mw)()
{
    return guard("mpp_mixture_mw", NOT_A_NUMBER, [] {
        return p_mix->mixtureMw();
    });
}

//==============================================================================
double NAME_MANGLE(mixture_t)()
{
    return guard("mpp_mixture_t", NOT_A_NUMBER, [] { return p_mix->T(); });
}

//==============================================================================
void NAME_MANGLE(species_mw)(double* const mw)
{
    guard("mpp_species_mw", [=] {
        for (int i = 0; i < p_mix->nSpecies(); ++i)
            mw[i] = p_mix->speciesMw(i);
    });
}

//==============================================================================
void NAME_MANGLE(convert_x_to_y)(
    const double *const species_x, double *const species_y)
{
    guard("mpp_convert_x_to_y", [=] {
        p_mix->convert<X_TO_Y>(species_x, species_y);
    });
}

//==============================================================================
void NAME_MANGLE(convert_xe_to_ye)(
    const double* const element_x, double* const element_y)
{
    guard("mpp_convert_xe_to_ye", [=] {
        p_mix->convert<XE_TO_YE>(element_x, element_y);
    });
}

//==============================================================================
void NAME_MANGLE(convert_rho_to_x)(
    const double* species_rho, double* species_x)
{
    guard("mpp_convert_rho_to_x", [=] {
        p_mix->convert<RHO_TO_X>(species_rho, species_x);
    });
}

//==============================================================================
void NAME_MANGLE(element_moles)(
    const double *const species_N, double *const element_N)
{
    guard("mpp_element_moles", [=] {
        p_mix->elementMoles(species_N, element_N);
    });
}

//==============================================================================
double NAME_MANGLE(number_density)()
{
    return guard("mpp_number_density", NOT_A_NUMBER, [] {
        return p_mix->numberDensity();
    });
}

//==============================================================================
double NAME_MANGLE(pressure)()
{
    return guard("mpp_pressure", NOT_A_NUMBER, [] { return p_mix->P(); });
}

//==============================================================================
double NAME_MANGLE(density)()
{
    return guard("mpp_density", NOT_A_NUMBER, [] { return p_mix->density(); });
}

//==============================================================================
void NAME_MANGLE(density_tpx)(double* T, double* P, const double* const X, double* rho)
{
    guard("mpp_density_tpx", [=] { *rho = p_mix->density(*T, *P, X); });
}

//==============================================================================
void NAME_MANGLE(species_densities)(double* const rhoi)
{
    guard("mpp_species_densities", [=] {
        double rho = p_mix->density();
        for (int i = 0; i < p_mix->nSpecies(); ++i)
            rhoi[i] = rho * p_mix->Y()[i];
    });
}

//==============================================================================
void NAME_MANGLE(equilibrium_composition)(double* T, double* P, double* X)
{
    guard("mpp_equilibrium_composition", [=] {
        p_mix->equilibriumComposition(*T, *P, X);
    });
}

//==============================================================================
void NAME_MANGLE(pyro_equilibrium_composition)(double* T, double* P, double* el, double* X)
{
    guard("mpp_pyro_equilibrium_composition", [=] {
        p_mix->equilibriumComposition(*T, *P, el, X);
    });
}

//==============================================================================
int NAME_MANGLE(equilibrium_composition_at_density)(
    const double* const T, const double* const rho, const double* const Xe,
    double* const X, double* const P)
{
    return guard("mpp_equilibrium_composition_at_density", -1, [=] {
        // Solved in the work array, so that an error leaves X and P alone.
        double pressure = 0.0;
        const bool found = p_mix->equilibriumCompositionAtDensity(
            *T, *rho, Xe, p_work_species, pressure).first >= 0;
        std::copy(p_work_species, p_work_species+p_mix->nSpecies(), X);
        *P = pressure;
        return found ? 1 : 0;
    });
}

//==============================================================================
void NAME_MANGLE(set_state)(double* v1, double* v2, int* vars)
{
    guard("mpp_set_state", [=] { p_mix->setState(v1, v2, *vars); });
}

//==============================================================================
int NAME_MANGLE(set_state_status)(const double* v1, const double* v2, const int* vars)
{
    if (!p_mix || !v1 || !v2 || !vars)
        return -1;
    try {
        const auto result = p_mix->setStateWithStatus(v1, v2, *vars);
        return result == Mutation::Thermodynamics::Thermodynamics::StateUpdate::Clipped
            ? 1 : 0;
    } catch (...) {
        // Never unwind through the Fortran caller.
        return -1;
    }
}

//==============================================================================
void NAME_MANGLE(x)(double *const X)
{
    guard("mpp_x", [=] {
        std::copy(p_mix->X(), p_mix->X()+p_mix->nSpecies(), X);
    });
}

//==============================================================================
void NAME_MANGLE(y)(double *const Y)
{
    guard("mpp_y", [=] {
        std::copy(p_mix->Y(), p_mix->Y()+p_mix->nSpecies(), Y);
    });
}

//==============================================================================
void NAME_MANGLE(get_temperatures)(double* const T)
{
    guard("mpp_get_temperatures", [=] { p_mix->getTemperatures(T); });
}

//==============================================================================
void NAME_MANGLE(species_cp_mass)(double* const cp)
{
    guard("mpp_species_cp_mass", [=] { p_mix->getCpsMass(cp); });
}

//==============================================================================
void NAME_MANGLE(species_cv_mass)(double* const cv)
{
    guard("mpp_species_cv_mass", [=] { p_mix->getCvsMass(cv); });
}

//==============================================================================
double NAME_MANGLE(mixture_frozen_cp_mass)()
{
    return guard("mpp_mixture_frozen_cp_mass", NOT_A_NUMBER, [] {
        return p_mix->mixtureFrozenCpMass();
    });
}

//==============================================================================
double NAME_MANGLE(mixture_frozen_cv_mass)()
{
    return guard("mpp_mixture_frozen_cv_mass", NOT_A_NUMBER, [] {
        return p_mix->mixtureFrozenCvMass();
    });
}

//==============================================================================
double NAME_MANGLE(mixture_frozen_gamma)()
{
    return guard("mpp_mixture_frozen_gamma", NOT_A_NUMBER, [] {
        return p_mix->mixtureFrozenGamma();
    });
}

//==============================================================================
double NAME_MANGLE(mixture_frozen_sound_speed)()
{
    return guard("mpp_mixture_frozen_sound_speed", NOT_A_NUMBER, [] {
        return p_mix->frozenSoundSpeed();
    });
}

//==============================================================================
void NAME_MANGLE(species_e_mass)(double* const e)
{
    guard("mpp_species_e_mass", [=] { p_mix->getEnergiesMass(e); });
}

//==============================================================================
void NAME_MANGLE(species_h_mass)(double *const h)
{
    guard("mpp_species_h_mass", [=] { p_mix->getEnthalpiesMass(h); });
}

//==============================================================================
void NAME_MANGLE(species_s_mass)(double *const s)
{
    guard("mpp_species_s_mass", [=] {
        p_mix->speciesSOverR(s);
        for (int i = 0; i < p_mix->nSpecies(); ++i)
            s[i] *= Mutation::RU / p_mix->speciesMw(i);
    });
}

//==============================================================================
double NAME_MANGLE(mixture_h_mass)()
{
    return guard("mpp_mixture_h_mass", NOT_A_NUMBER, [] {
        return p_mix->mixtureHMass();
    });
}

//==============================================================================
double NAME_MANGLE(mixture_e_mass)()
{
    return guard("mpp_mixture_e_mass", NOT_A_NUMBER, [] {
        return p_mix->mixtureEnergyMass();
    });
}

//==============================================================================
void NAME_MANGLE(net_production_rates)(double* const wdot)
{
    guard("mpp_net_production_rates", [=] { p_mix->netProductionRates(wdot); });
}

//==============================================================================
void NAME_MANGLE(species_jacobian_rho)(double* const j)
{
    guard("mpp_species_jacobian_rho", [=] { p_mix->jacobianRho(j); });
}

//==============================================================================
int NAME_MANGLE(ncollision_pairs)()
{
    return guard("mpp_ncollision_pairs", 0, [] {
        return p_mix->nCollisionPairs();
    });
}

//==============================================================================
double NAME_MANGLE(viscosity)()
{
    return guard("mpp_viscosity", NOT_A_NUMBER, [] {
        return p_mix->viscosity();
    });
}

//==============================================================================
void NAME_MANGLE(frozen_thermal_conductivity)(double* const lambda)
{
    guard("mpp_frozen_thermal_conductivity", [=] {
        p_mix->frozenThermalConductivityVector(lambda);
    });
}

//==============================================================================
void NAME_MANGLE(heavy_thermal_diffusion_ratios) (double* const pk)
{
    guard("mpp_heavy_thermal_diffusion_ratios", [=] {
        p_mix->heavyThermalDiffusionRatios(pk);
    });
}

//==============================================================================
double NAME_MANGLE(electron_thermal_diffusion_ratios)()
{
    return guard("mpp_electron_thermal_diffusion_ratios", NOT_A_NUMBER, [] {
        return p_mix->electronThermalDiffusionRatio();
    });
}

//==============================================================================
double NAME_MANGLE(equilibrium_thermal_conductivity)()
{
    return guard("mpp_equilibrium_thermal_conductivity", NOT_A_NUMBER, [] {
        return p_mix->equilibriumThermalConductivity();
    });
}

//==============================================================================
double NAME_MANGLE(heavy_thermal_conductivity)()
{
    return guard("mpp_heavy_thermal_conductivity", NOT_A_NUMBER, [] {
        return p_mix->heavyThermalConductivity();
    });
}

//==============================================================================
double NAME_MANGLE(rotational_thermal_conductivity)()
{
    return guard("mpp_rotational_thermal_conductivity", NOT_A_NUMBER, [] {
        return p_mix->rotationalThermalConductivity();
    });
}

//==============================================================================
double NAME_MANGLE(vibrational_thermal_conductivity)()
{
    return guard("mpp_vibrational_thermal_conductivity", NOT_A_NUMBER, [] {
        return p_mix->vibrationalThermalConductivity();
    });
}

//==============================================================================
double NAME_MANGLE(electronic_thermal_conductivity)()
{
    return guard("mpp_electronic_thermal_conductivity", NOT_A_NUMBER, [] {
        return p_mix->electronicThermalConductivity();
    });
}

//==============================================================================
double NAME_MANGLE(electron_thermal_conductivity)()
{
    return guard("mpp_electron_thermal_conductivity", NOT_A_NUMBER, [] {
        return p_mix->electronThermalConductivity();
    });
}

//==============================================================================
double NAME_MANGLE(internal_thermal_conductivity)(const double* const T)
{
    return guard("mpp_internal_thermal_conductivity", NOT_A_NUMBER, [=] {
        return p_mix->internalThermalConductivity(*T);
    });
}

//==============================================================================
double NAME_MANGLE(reactive_thermal_conductivity)()
{
    return guard("mpp_reactive_thermal_conductivity", NOT_A_NUMBER, [] {
        return p_mix->reactiveThermalConductivity();
    });
}

//==============================================================================
void NAME_MANGLE(average_diffusion_coeffs)(double *const p_Di)
{
    guard("mpp_average_diffusion_coeffs", [=] {
        p_mix->averageDiffusionCoeffs(p_Di);
    });
}

//==============================================================================
void NAME_MANGLE(stefan_maxwell)
    (const double* const p_dp, double* const p_V, double* const p_E)
{
    guard("mpp_stefan_maxwell", [=] { p_mix->stefanMaxwell(p_dp, p_V, *p_E); });
}

int NAME_MANGLE(stefan_maxwell_batch)(const int* ns, const int* columns,
    const double* drives, double* velocities, double* fields)
{
    try {
        if (!p_mix || !ns || !columns || *ns != p_mix->nGas())
            return -1;
        p_mix->stefanMaxwellBatch(*columns, drives, velocities, fields);
        return 0;
    } catch (...) {
        return -1;
    }
}

//==============================================================================
void NAME_MANGLE(diffusion_matrix)(double* const p_Dij)
{
    guard("mpp_diffusion_matrix", [=] {
        Eigen::Map<Eigen::MatrixXd>(p_Dij, p_mix->nSpecies(), p_mix->nSpecies()) =
            p_mix->diffusionMatrix().transpose();
    });
}

//==============================================================================
double NAME_MANGLE(sigma)()
{
    return guard("mpp_sigma", NOT_A_NUMBER, [] {
        return p_mix->electricConductivity();
    });
}

//==============================================================================
void NAME_MANGLE(surface_mass_balance)
    (const double *const p_Yke, const double *const p_Ykg, const double* const T,
     const double* const P, const double* const Bg, double* const Bc,
     double* const hw, double *const p_Xs)
{
    guard("mpp_surface_mass_balance", [=] {
        p_mix->surfaceMassBalance(p_Yke, p_Ykg, *T, *P, *Bg, *Bc, *hw, p_Xs);
    });
}

//==============================================================================
void NAME_MANGLE(surface_mass_balance_general)
    (const double *const p_Yke, const double *const p_Ykg,  const double *const p_Ykc,
     const double* const T, const double* const P, const double* const Bg,
     double* const Bc, double* const hw, double *const p_Xs)
{
    guard("mpp_surface_mass_balance_general", [=] {
        p_mix->surfaceMassBalance(p_Yke, p_Ykg, *T, *P, *Bg, *Bc, *hw, p_Xs, p_Ykc);
    });
}

//==============================================================================
int NAME_MANGLE(surface_mass_balance_elements)
    (const double *const p_Yke, const double *const p_Ykg,  const double *const p_Ykc,
     const double* const T, const double* const P, const double* const Bg,
     double* const Bc, double* const hw, double* const p_Bk, double *const p_Xs)
{
    return guard("mpp_surface_mass_balance_elements", -1, [=] {
        return p_mix->surfaceMassBalanceElements(
            p_Yke, p_Ykg, *T, *P, *Bg, *Bc, *hw, p_Bk, p_Xs, p_Ykc) ? 1 : 0;
    });
}

//==============================================================================
void NAME_MANGLE(get_composition)
    (F_STRING mixture, double* const p_Yk, F_STRLEN mixture_length)
{
    guard("mpp_get_composition", [=] {
        std::string gasmixture = char_to_string(mixture, mixture_length);
        p_mix->getComposition(char_to_string(mixture, mixture_length), p_Yk, Composition::MASS);
    });
}

//==============================================================================
void NAME_MANGLE(gasmixture_surface_mass_balance)
    (F_STRING edge, F_STRING pyro,
     const double* const T, const double* const P, const double* const Bg,
     double* const Bc, double* const hw, double *const p_Xs,
     F_STRLEN edge_length, F_STRLEN pyro_length)
{
    guard("mpp_gasmixture_surface_mass_balance", [=] {
        const int ne = p_mix->nElements();

        std::vector<double> Yke (ne,0);
        std::vector<double> Ykg (ne,0);

        p_mix->getComposition(char_to_string(edge, edge_length), Yke.data(), Composition::MASS);
        p_mix->getComposition(char_to_string(pyro, pyro_length), Ykg.data(), Composition::MASS);

        p_mix->surfaceMassBalance(Yke.data(), Ykg.data(), *T, *P, *Bg, *Bc, *hw, p_Xs);
    });
}

//==============================================================================
void NAME_MANGLE(gasmixture_surface_mass_balance_general)
    (F_STRING edge, F_STRING pyro, F_STRING surf,
     const double* const T, const double* const P, const double* const Bg,
     double* const Bc, double* const hw, double *const p_Xs,
     F_STRLEN edge_length, F_STRLEN pyro_length, F_STRLEN surf_length)
{
    guard("mpp_gasmixture_surface_mass_balance_general", [=] {
        const int ne = p_mix->nElements();

        std::vector<double> Yke (ne,0);
        std::vector<double> Ykg (ne,0);
        std::vector<double> Ykc (ne,0);

        p_mix->getComposition(char_to_string(edge, edge_length), Yke.data(), Composition::MASS);
        p_mix->getComposition(char_to_string(pyro, pyro_length), Ykg.data(), Composition::MASS);
        p_mix->getComposition(char_to_string(surf, surf_length), Ykc.data(), Composition::MASS);

        p_mix->surfaceMassBalance(Yke.data(), Ykg.data(), *T, *P, *Bg, *Bc, *hw, p_Xs, Ykc.data());
    });
}

//==============================================================================
void NAME_MANGLE(source_energy_transfer)
     (double *const p_source_transfer)
{
    guard("mpp_source_energy_transfer", [=] {
        p_mix->energyTransferSource(p_source_transfer);
    });
}

//==============================================================================
void NAME_MANGLE(set_surface_state)(double* v1, double* v2, int* vars)
{
    guard("mpp_set_surface_state", [=] {
        p_mix->setSurfaceState(v1, v2, *vars);
    });
}

//==============================================================================
void NAME_MANGLE(surface_production_rates)(double* const v1)
{
    guard("mpp_surface_production_rates", [=] {
        p_mix->surfaceReactionRates(v1);
    });
}

//==============================================================================
void NAME_MANGLE(set_diffusion_model)(double* xi_edge, double* dx)
{
    guard("mpp_set_diffusion_model", [=] {
        p_mix->setDiffusionModel(xi_edge, *dx);
    });
}

//==============================================================================
void NAME_MANGLE(set_cond_heat_flux)(double* T_edge, double* dx)
{
    guard("mpp_set_cond_heat_flux", [=] {
        p_mix->setGasFourierHeatFluxModel(T_edge, *dx);
    });
}

//==============================================================================
void NAME_MANGLE(set_iterations_surface_balance)(const int* const iterations)
{
    // The library refuses a limit below 1.
    guard("mpp_set_iterations_surface_balance", [=] {
        p_mix->setIterationsSurfaceBalance(*iterations);
    });
}

//==============================================================================
int NAME_MANGLE(set_iterations_surface_balance_status)(const int* const iterations)
{
    if (!p_mix || !iterations || *iterations < 1)
        return -1;
    try {
        p_mix->setIterationsSurfaceBalance(*iterations);
        return 0;
    } catch (...) {
        // Never unwind through the Fortran caller.
        return -1;
    }
}

//==============================================================================
void NAME_MANGLE(solve_surface_balance)()
{
    guard("mpp_solve_surface_balance", [] { p_mix->solveSurfaceBalance(); });
}

//==============================================================================
int NAME_MANGLE(solve_surface_balance_func)()
{
    // An integer, because a Fortran logical is not a C++ bool.
    return guard("mpp_solve_surface_balance_func", 0, [] {
        return p_mix->solveSurfaceBalance() ? 1 : 0;
    });
}

//==============================================================================
void NAME_MANGLE(get_surface_state)(double* v1, double* v2, int* vars)
{
    guard("mpp_get_surface_state", [=] {
        p_mix->getSurfaceState(v1, v2, *vars);
    });
}

//==============================================================================
void NAME_MANGLE(mass_blowing_rate)(double* mdot)
{
    guard("mpp_mass_blowing_rate", [=] { p_mix->getMassBlowingRate(*mdot); });
}

//==============================================================================
void NAME_MANGLE(convert_ye_to_xe)(
        const double* const element_y, double* const element_x)
{
    guard("mpp_convert_ye_to_xe", [=] {
        p_mix->convert<YE_TO_XE>(element_y, element_x);
    });
}

//==============================================================================
void NAME_MANGLE(convert_ys_to_ye)(
        const double* species_y, double* elements_y)
{
    guard("mpp_convert_ys_to_ye", [=] {
        p_mix->convert<Y_TO_YE>(species_y, elements_y);
    });
}

//==============================================================================





