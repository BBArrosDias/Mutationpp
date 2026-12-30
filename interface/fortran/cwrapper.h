/**
 * @file cwrapper.h
 *
 * @brief This is the header file for the C-wrapper to the Mutation++ library.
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

#ifndef FORTRAN_CWRAPPER_H
#define FORTRAN_CWRAPPER_H

#include <stdbool.h>

// Converts the base function name in mpp_function(_) where the (_) represents
// the name mangling that is performed in order to use the function in Fortran
#define NAME_MANGLE(__name__) mpp_##__name__##_

#define F_STRING char*
#define F_STRLEN long int

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @defgroup FortranWrapper Fortran Wrapper
 *
 * This wrapper provides a set of C functions which wrap the Mutation++ library
 * and can be called inside of a Fortran code by simply linking the 
 * libmutation_fortran.a library with the fortran code.  There are two things to
 * note about the function declarations shown below.
 *
 * - The functions are named with an underscored appended at the end of each 
 * function. This is done in order to match the name mangling performed by the 
 * Fortran compiler.  If your Fortran compiler uses a different name mangling
 * procedure, then you will have to change this in cwrapper.h by altering the
 * NAME_MANGLE macro at the top of the file.
 *
 * - The function declarations include length parameters for any string that is
 * used as input or output to the functions.  These do not need to be included
 * when calling the function in a Fortran code.
 *
 * - An error in a routine ends the program with its message, unless the
 * routine returns a status.  A code that wants to handle errors itself calls
 * set_error_mode with 1.  A routine that fails then returns, and error_count
 * and error_message tell what happened.
 *
 * See \ref wrapper_test.f90 for an example of a code which uses this wrapper.
 *
 * @{
 */

/**
 * Initialize the mutation++ library using a given mixture name.  This should be
 * called once before calling any other function.
 */
void NAME_MANGLE(initialize)(
    F_STRING mixture, F_STRING state_model, F_STRLEN mixture_length,
    F_STRLEN state_length);

/** Returns 0 on success or -1 on failure, preserving any previous mixture. */
int NAME_MANGLE(initialize_status)(
    F_STRING mixture, F_STRING state_model, F_STRLEN mixture_length,
    F_STRLEN state_length);

/**
 * Deallocates all data associated with the mutation++ library.  Should be
 * called once after all other functions have been called.
 */
void NAME_MANGLE(destroy)();

/**
 * Chooses what an error does in the routines without a status.  With 0, the
 * default, the message is printed and the program ends.  With 1 the routine
 * returns: a function gives not-a-number, 0 or false, output arrays are left
 * as they were, and the error is counted.  The mode can be set before
 * initialize and stays through initialize and destroy.  Any other value is an
 * error itself and keeps the mode.
 *
 * The record of errors is shared by the whole program, like the mixture.
 */
void NAME_MANGLE(set_error_mode)(const int* const mode);

/**
 * Returns the current mode, 0 or 1.
 */
int NAME_MANGLE(error_mode)();

/**
 * Returns the number of calls that failed in mode 1 since the last
 * clear_error.  The routines that return a status do not count here.  After a
 * failure set a valid state before asking for properties again.
 */
int NAME_MANGLE(error_count)();

/**
 * Returns the routine and the message of the first failure since the last
 * clear_error on one line, cut or padded with blanks to the given length.
 * Blank if there was none.  A message can hold a file path, so a few hundred
 * characters are a sensible length.
 */
void NAME_MANGLE(error_message)(F_STRING message, F_STRLEN message_length);

/**
 * Sets error_count back to 0 and empties the message.
 */
void NAME_MANGLE(clear_error)();

/**
 * Returns the number of elements in the mixture.
 */
int NAME_MANGLE(nelements)();

/**
 * Returns the number of species in the mixture.
 */
int NAME_MANGLE(nspecies)();

/**
 * Returns the number of reactions in the mixture.
 */
int NAME_MANGLE(nreactions)();

/**
 * Returns the number of mass equations associated with the state model.
 */
int NAME_MANGLE(n_mass_eqns)();

/**
 * Returns the number of energy equations associated with the state model.
 */
int NAME_MANGLE(n_energy_eqns)();

/**
 * Returns the index of the element with the given name.
 */
int NAME_MANGLE(element_index)(
    F_STRING element, F_STRLEN element_length);

/**
 * Returns the index of the species with the given name or -1 if the species
 * does not exist in the mixture.
 *
 * @param species - name of the species
 */
int NAME_MANGLE(species_index)(
    F_STRING species, F_STRLEN species_length);

/**
 * Returns the name of the species with the given index.
 *
 * @param index   - index of the species (should be between 1 and nspecies
 *                  inclusive, any other index is an error)
 * @param species - the name of the species on return
 */
void NAME_MANGLE(species_name)(
    int* index, F_STRING species, F_STRLEN species_length);

/**
 * Returns 1 if the gas has electrons and 0 if not.  The integer is what a
 * Fortran logical function reads.
 */
int NAME_MANGLE(has_electrons)();

/**
 * Returns the mixture molecular weight in kg/mol.
 */
double NAME_MANGLE(mixture_mw)();

/**
 * Returns the mixture translational temperature in K.
 */
double NAME_MANGLE(mixture_t)();

/**
 * Returns the array of species molecular weights in kg/mol.
 *
 * @param mw - the species molecular weights on return
 */
void NAME_MANGLE(species_mw)(double* const mw);

/**
 * Converts the species mole fractions to species mass fractions.
 *
 * @param species_x - species mole fractions
 * @param species_y - species mass fractions on return
 */
void NAME_MANGLE(convert_x_to_y)(
    const double* species_x, double* species_y);

/**
 * Converts the element mole fractions to element mass fractions.
 *
 * @param element_x - element mole fractions
 * @param element_y - element mass fractions on return
 */
void NAME_MANGLE(convert_xe_to_ye)(
    const double* element_x, double* element_y);

/**
 * Converts the species densities to species mole fractions.
 *
 * @param species_rho - species mass densities
 * @param species_x   - species mole fractions on return
 */
void NAME_MANGLE(convert_rho_to_x)(
    const double* species_rho, double* species_x);

/**
 * Computes the number of moles of each element that exist in a mixture with
 * the given set of species moles.
 *
 * @param species_N - species moles or mole fractions
 * @param element_N - element moles or mole fractions
 */
void NAME_MANGLE(element_moles)(
    const double *const species_N, double *const element_N);

/**
 * Returns the mole fractions for the current mixture state.
 */
void NAME_MANGLE(x)(double* const X);

/**
 * Returns the mass fractions for the current mixture state.
 */
void NAME_MANGLE(y)(double* const Y);

/**
 * Fills the temperature vector with the current mixture state.
 */
void NAME_MANGLE(get_temperatures)(double* const T);

/**
 * Returns the number density of the mixture given the mixture temperature
 * and pressure.
 */
double NAME_MANGLE(number_density)();

/**
 * Returns the pressure of the mixture given the mixture temperature and
 * density and species mass fractions.
 */
double NAME_MANGLE(pressure)();

/**
 * Returns the density of the mixture.
 */
double NAME_MANGLE(density)();

/**
 * Returns the density of the mixture given the mixture temperature and
 * pressure and species mole fractions.
 */
void NAME_MANGLE(density_tpx)(double* T, double* P, const double* const X, double* rho);

/**
 * Returns the current species densities.
 */
void NAME_MANGLE(species_densities)(
    double* const rhoi);

/**
 * Returns the equilibrium composition of the mixture in species mole fractions
 * given the temperature and pressure.
 *
 * @param T - mixture temperature
 * @param P - mixture pressure
 * @param X - mole fractions
 */
void NAME_MANGLE(equilibrium_composition)(double* T, double* P, double* X);
void NAME_MANGLE(pyro_equilibrium_composition)(double* T, double* P, double* el, double* X);

/**
 * Gives the equilibrium composition and the pressure for a temperature, a
 * density and the amounts of the elements.  The density is the mass of all
 * species, condensed ones included, per volume of gas.  A condensed species
 * and its vapour can be present together, and P is then the vapour pressure.
 * The state of the mixture stays as it is.
 *
 * Returns 1 with the answer, 0 if there is none (X and P are then zero), as
 * for input that is not physical, and -1 after an error if errors are
 * returned (X and P then keep their former values).
 *
 * @param T   - temperature in K
 * @param rho - density in kg/m^3
 * @param Xe  - element mole fractions, or amounts in any common unit
 * @param X   - species mole fractions on return, condensed species included
 * @param P   - pressure in Pa on return
 */
int NAME_MANGLE(equilibrium_composition_at_density)(
    const double* const T, const double* const rho, const double* const Xe,
    double* const X, double* const P);

/**
 * Sets the current state of the mixture with the appropriate variable set.
 * With ChemNonEqTTv, energies without matching temperatures give a meaningless
 * state without an error. Use set_state_status to detect them.
 */
void NAME_MANGLE(set_state)(double* v1, double* v2, int* vars);

/** Like set_state, returning 0 for normal completion, 1 for a published
 * ChemNonEq1T floor clip, or -1 for an exception or missing mixture/input.
 * With ChemNonEq1T and ChemNonEqTTv, -1 includes invalid input and energies
 * without matching temperatures, and the previous state is kept. ChemNonEqTTv
 * never clips. The equilibrium models are not verified.
 * The caller must supply correctly sized buffers for the selected model.
 */
int NAME_MANGLE(set_state_status)(const double* v1, const double* v2, const int* vars);

/**
 * Returns the species specific heats at constant pressure in J/kg-K per species
 * per each energy mode.
 */
void NAME_MANGLE(species_cp_mass)(double* const cp);

/**
 * Returns the species specific heats at constant volume in J/kg-K per species
 * per each energy mode.
 */
void NAME_MANGLE(species_cv_mass)(double* const cv);

/**
 * Returns the mixture specific heat at constant pressure in J/kg-K.
 */
double NAME_MANGLE(mixture_frozen_cp_mass)();

/**
 * Returns the mixture specific heat at constant volume in J/kg-K.
 */
double NAME_MANGLE(mixture_frozen_cv_mass)();

/**
 * Returns the mixture ratio of specific heats \f$C_p/C_v\f$ which is a unitless 
 * quantity.
 */
double NAME_MANGLE(mixture_frozen_gamma)();

/**
 * Returns the mixture frozen sound speed in m/s.
 */
double NAME_MANGLE(mixture_frozen_sound_speed)();

/**
 * Returns the species energies (total + internal if multi temperature) in J/kg.
 *
 * @param e - species energies on return
 */
void NAME_MANGLE(species_e_mass)(double *const e);

/**
 * Returns the species enthalpies (total + internal if multi temperature) in J/kg.
 *
 * @param h - species enthalpies on return
 */
void NAME_MANGLE(species_h_mass)(double *const h);

/**
 * Returns the species entropies (total + internal if multi temperature) in J/kg-K.
 *
 * @param s - species entropies on return
 */
void NAME_MANGLE(species_s_mass)(double *const s);

/**
 * Returns the mixture enthalpy in J/kg given the mixture temperature and
 * species mass fractions.
 */
double NAME_MANGLE(mixture_h_mass)();

/**
 * Return the mixture total energy in J/kg given temperature, density, and mass
 * fractions.
 */
double NAME_MANGLE(mixture_e_mass)();

/**
 * Fills the vector wdot with the net species production rates due to the
 * chemical reactions.
 * \f[
 * \dot{\omega}_i = M_{w,i} \sum_j \left( \nu_{ij}^" - \nu_{ij}^{'} \right) 
 *    \left[ k_{f,j} \prod_i C_i^{\nu_{ij}^{'}} - k_{b,j} \prod_i 
 *    C_i^{\nu_{ij}^"} \right] \Theta_{TB}
 * \f]
 *
 * @param wdot  on return, the species production rates in kg/m^3-s
 */
void NAME_MANGLE(net_production_rates)(double* const wdot);

/**
 * Fills the matrix j with the species production rate jacobian matrix
 * \f[
 * J_{ij} = \frac{\partial \dot{\omega}_i}{\partial \rho_j}
 * \f]
 * The Jacobian matrix should be sized to be at least the square of the
 * number of species, ns.  Access the jacobian using row-major ordering (ie:
 * J_{ij} = p_jac[i*ns + j]).
 *
 * @param p_jac  - on return, the jacobian matrix \f$J_{ij}\f$
 */
void NAME_MANGLE(species_jacobian_rho)(double* const j);

/**
 * Returns the total number of collision pairs accounted for in the 
 * collision database.
 */
int NAME_MANGLE(ncollision_pairs)();

/**
 * Returns the mixture viscosity.
 */
double NAME_MANGLE(viscosity)();

/**
 * Returns the mixture thermal conductivity for a frozen mixture.
 */
void NAME_MANGLE(frozen_thermal_conductivity)(double* const lambda);

/**
 * Returns the heavy thermal diffusion ratios for each species.
 */
void NAME_MANGLE(heavy_thermal_diffusion_ratios)(double* const pk);

/**
 * Returns the isotropic electron thermal diffusion ratio of the electrons
 * themselves, \f$ k^e_{Te} \f$ of Magin (2004), Eq. 1.58g, and Scoggins
 * (2017), Eq. 2.99.  It holds the factor \f$ x_e T_e/T_h \f$.
 */
double NAME_MANGLE(electron_thermal_diffusion_ratios)();

/**
 * Returns the mixture thermal conductivity for a mixture in thermochemical
 * equilibrium.
 */
double NAME_MANGLE(equilibrium_thermal_conductivity)();

/**
 * Returns the heavy particle translational thermal conductivity using the 
 * set algorithm.
 */
double NAME_MANGLE(heavy_thermal_conductivity)();

/**
 * Returns the  rotational thermal conductivity using the 
 * set algorithm.
 */
double NAME_MANGLE(rotational_thermal_conductivity)();

/**
 * Returns the vibrational thermal conductivity using the 
 * set algorithm.
 */
double NAME_MANGLE(vibrational_thermal_conductivity)();

/**
 * Returns the electronic thermal conductivity using the 
 * set algorithm.
 */
double NAME_MANGLE(electronic_thermal_conductivity)();

/**
 * Returns the electron translational thermal conductivity.
 */
double NAME_MANGLE(electron_thermal_conductivity)();

/**
 * Returns the internal energy thermal conductivity using Euken's formulas.
 */
double NAME_MANGLE(internal_thermal_conductivity)(const double* const T);

/**
 * Returns the reactive thermal conductivity which accounts for reactions
 * for mixtures in thermochemical equilibrium.
 */
double NAME_MANGLE(reactive_thermal_conductivity)();


/**
 * Returns mixture averaged species diffusion coefficients which are defined
 * as \f[ D_i = \frac{1 - X_i}{\sum_j X_j / \mathcal{D}_{ij}} \f] where
 * \f$\mathcal{D}_{ij}\f$ are the binary diffusion coefficients for each
 * species pair.
 */
void NAME_MANGLE(average_diffusion_coeffs)(double *const p_Di);

/**
 * Computes the species diffusion velocities and ambipolar electric field
 * using the constrained Stefan-Maxwell
 * equations and the supplied modified driving forces
 *
 * \f[ d^{'}_i = \frac{\nabla p_i}{n k_B T_h} - \frac{y_i p}{n k_B T_h}
 *     \nabla \ln p + k^h_{Ti} \nabla \ln T_h + k^e_{Ti} \frac{T_i}{T_e}
 *     \nabla \ln T_e \f]
 *
 * where \f$ T_i \f$ is \f$ T_e \f$ for the electron and \f$ T_h \f$ for every
 * other species, and \f$ p_i = n_i k_B T_i \f$.  The heavy temperature is in
 * the denominator for every species, the electron included.  The forces sum to
 * zero.  The terms with \f$ k_{Ti} \f$ are thermal diffusion and may be left
 * out.  The gradient of the mole fraction is the same force only if the two
 * temperatures are equal and the pressure is uniform.
 *
 * @param p_dp - the vector of modified driving forces \f$ d^{'}_i \f$
 * @param p_V  - on return, the vector of diffusion velocities
 * @param E    - on return, the ambipolar electric field in V/m: the field that
 * acts on a charge, with the sign of Magin (2004), Eq. 1.64, and Scoggins
 * (2017), Eq. 4.45 and 4.47.  It holds the electrons back, so it points down
 * the gradient of their pressure.
 */
void NAME_MANGLE(stefan_maxwell)
    (const double* const p_dp, double* const p_V, double* const p_E);

/** Column-major drives and velocities (ns by columns), one field per column.
 * Returns 0 on success or -1 on failure without publishing partial results.
 */
int NAME_MANGLE(stefan_maxwell_batch)(const int* ns, const int* columns,
    const double* drives, double* velocities, double* fields);

void NAME_MANGLE(diffusion_matrix)(double* const p_Dij);

/**
 * Returns the electric conductivity.
 */
double NAME_MANGLE(sigma)();

/**
 * Solves the surface mass balance at a carbon ablating surface.
 */
void NAME_MANGLE(surface_mass_balance)
    (const double *const p_Yke, const double *const p_Ykg, const double* const T,
     const double* const P, const double* const Bg, double* const Bc,
     double* const hw, double *const p_Xs);

/**
 * Solves the surface mass balance at a general ablating surface.
 */
void NAME_MANGLE(surface_mass_balance_general)
    (const double *const p_Yke, const double *const p_Ykg, const double *const p_Ykc,
     const double* const T, const double* const P, const double* const Bg,
     double* const Bc, double* const hw, double *const p_Xs);

/**
 * Solves the surface mass balance at a general ablating surface and gives in
 * p_Bk the part of each element of the mixture in Bc.  The parts of the
 * elements of the condensed phase sum to Bc, which is not limited to 1e-15
 * from below here.  Returns 1 if the condensed species at the wall can take
 * up the condensed phase in any amount, 0 if not, as when one of its elements
 * is used up (Bc then depends on the amount of condensed phase assumed), and
 * -1 after an error if errors are returned.
 */
int NAME_MANGLE(surface_mass_balance_elements)
    (const double *const p_Yke, const double *const p_Ykg, const double *const p_Ykc,
     const double* const T, const double* const P, const double* const Bg,
     double* const Bc, double* const hw, double* const p_Bk, double *const p_Xs);


/**
 * Gets the composition for components of the mixture
 */
void NAME_MANGLE(get_composition)
    (F_STRING mixture, double* const p_Yk, F_STRLEN mixture_length);

/**
 * Solves the surface mass balance at a carbon ablating surface provided gas mixture names.
 */
void NAME_MANGLE(gasmixture_surface_mass_balance)
    (F_STRING edge, F_STRING pyro,
     const double* const T, const double* const P, const double* const Bg,
     double* const Bc, double* const hw, double *const p_Xs,
     F_STRLEN edge_length, F_STRLEN pyro_length);

/**
 * Solves the surface mass balance at a general ablating surface provided gas mixture names.
 */
void NAME_MANGLE(gasmixture_surface_mass_balance_general)
    (F_STRING edge, F_STRING pyro, F_STRING surf,
     const double* const T, const double* const P, const double* const Bg,
     double* const Bc, double* const hw, double *const p_Xs,
     F_STRLEN edge_length, F_STRLEN pyro_length, F_STRLEN surf_length);

/**
 * Returns the pointer to the energy transfer between the internal
 * energy modes.
 */

void NAME_MANGLE(source_energy_transfer)
    (double* const p_source_transfer);

/**
 * Sets the surface state using appropriate variable set.
 */
void NAME_MANGLE(set_surface_state)(double* v1, double* v2, int* vars);

/**
 * Returns the chemical production rates due to gas-surface interaction
 * reactions.
 */
void NAME_MANGLE(surface_production_rates)(double* v1);

/**
 * Sets the mole fractions at a distance dx from the surface needed for
 * the surface mass balance.
 */
void NAME_MANGLE(set_diffusion_model)( double* xi_edge, double* dx );

/**
 * Sets the temperature at a distance dx from the surface needed for
 * the surface energy balance.
 */
void NAME_MANGLE(set_cond_heat_flux)(double* T_edge, double* dx);

/**
 * Sets the largest number of Newton iterations in one solution of the surface
 * balances, at least 1. The default is 5. The limit belongs to the current
 * mixture, so each initialization restores the default. The mixture needs a
 * gsi_mechanism.
 */
void NAME_MANGLE(set_iterations_surface_balance)(const int* const iterations);

/** Like set_iterations_surface_balance, returning 0 if the limit was set. It
 * returns -1 instead of ending the program for a limit below 1, without a
 * mixture and for a mixture without a gsi_mechanism. The limit then stays.
 */
int NAME_MANGLE(set_iterations_surface_balance_status)(const int* const iterations);

/**
 * Requests the solution of the surface balances at a surface using the
 * gas-surface interaction module of mutation++.
 */
void NAME_MANGLE(solve_surface_balance)();

/**
 * Requests the solution of the surface balances at a surface using the
 * gas-surface interaction module of mutation++ and returns whether the
 * solution converged.
 *
 * @return 1 if converged, 0 otherwise.  The integer is what a Fortran logical
 * function reads.
 */
int NAME_MANGLE(solve_surface_balance_func)();

/**
 * Returns the current surface state with respect to partial densities and
 * surface temperatures.
 */
void NAME_MANGLE(get_surface_state)(double* v1, double* v2, int* vars);

/**
 * Returns the mass blowing rate due to gas-surface interaction phenomena.
 */
void NAME_MANGLE(mass_blowing_rate)(double* mdot);

/**
 * Converts the element mass fractions to element mole fractions.
 *
 * @param element_y - element mass fractions
 * @param element_x - element mole fractions on return
 */
void NAME_MANGLE(convert_ye_to_xe)(
        const double* element_y, double* element_x);

/**
 * Converts the species mass fractions to element mass fractions.
 *
 * @param species_y - species mass fractions
 * @param elements_y - element mass fractions
 */

void NAME_MANGLE(convert_ys_to_ye)(
        const double* species_y, double* elements_y);

#ifdef __cplusplus
}
#endif

#endif // CWRAPPER_H
