!!> @file cwrapper_interface.f90

!!
!! Copyright 2014-2020 von Karman Institute for Fluid Dynamics (VKI)
!!
!! This file is part of MUlticomponent Thermodynamic And Transport
!! properties for IONized gases in C++ (Mutation++) software package.
!!
!! Mutation++ is free software: you can redistribute it and/or modify
!! it under the terms of the GNU Lesser General Public License as
!! published by the Free Software Foundation, either version 3 of the
!! License, or (at your option) any later version.
!!
!! Mutation++ is distributed in the hope that it will be useful,
!! but WITHOUT ANY WARRANTY; without even the implied warranty of
!! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!! GNU Lesser General Public License for more details.
!!
!! You should have received a copy of the GNU Lesser General Public
!! License along with Mutation++.  If not, see
!! <http://www.gnu.org/licenses/>.
!!

!!
!! Provides an explicit interface for all Mutation++ functions which have a 
!! non-void return value which is need to compile user fortran codes.
!!
module mutationpp

    integer, parameter :: MPP_STATE_OK = 0, MPP_STATE_CLIPPED = 1, MPP_STATE_ERROR = -1

    ! What an error does in a routine without a status: it ends the program
    ! with its message (the default), or the routine returns.
    integer, parameter :: MPP_ERRORS_STOP = 0, MPP_ERRORS_RETURN = 1

    interface
        ! With MPP_ERRORS_RETURN a routine that fails returns. A function then
        ! gives not-a-number, 0 or .false., output arrays stay as they were,
        ! and the failure is counted. The mode can be set before mpp_initialize.
        subroutine mpp_set_error_mode(mode)
            integer, intent(in) :: mode
        end subroutine

        integer function mpp_error_mode()
        end function

        ! Failed calls since the last mpp_clear_error. The functions that
        ! return a status do not count. After a failure set a valid state
        ! before asking for properties again.
        integer function mpp_error_count()
        end function

        ! Routine and message of the first failure since the last
        ! mpp_clear_error, blank if there was none. Give it a long string,
        ! because a message can hold a file path.
        subroutine mpp_error_message(message)
            character(len=*), intent(out) :: message
        end subroutine

        subroutine mpp_clear_error()
        end subroutine

        ! A failed initialization leaves the previous mixture in place.
        integer function mpp_initialize_status(mixture, state_model)
            character(len=*), intent(in) :: mixture, state_model
        end function

        ! One fixed state. Each column sums to zero. Returns 0 or -1 on error.
        integer function mpp_stefan_maxwell_batch(ns, columns, drives, velocities, fields)
            integer, intent(in) :: ns, columns
            real(kind=8), intent(in) :: drives(ns, columns)
            real(kind=8), intent(inout) :: velocities(ns, columns), fields(columns)
        end function

        ! Use a one-element array for a scalar (e.g. [rhoE]).
        ! CLIPPED publishes the 50 K state without changing the input energy.
        ! It occurs with ChemNonEq1T only. After ERROR the previous state is
        ! kept with ChemNonEq1T and ChemNonEqTTv.
        integer function mpp_set_state_status(v1, v2, vars)
            real(kind=8), intent(in) :: v1(*), v2(*)
            integer, intent(in) :: vars
        end function

        ! Equilibrium composition and pressure for a temperature in K, a density
        ! in kg/m^3 and the amounts of the elements (mole fractions, or amounts
        ! in any common unit). The density is the mass of all species, condensed
        ! ones included, per volume of gas. X holds the mole fractions of all
        ! species. With a condensed species and its vapour both present, P is
        ! the vapour pressure. The state of the mixture stays as it is.
        ! Returns 1 with the answer, 0 if there is none (X and P are then
        ! zero), as for input that is not physical, and -1 after an error if
        ! errors are returned.
        integer function mpp_equilibrium_composition_at_density(T, rho, Xe, X, P)
            real(kind=8), intent(in) :: T, rho, Xe(*)
            ! Results. After a returned error they keep their former values.
            real(kind=8), intent(inout) :: X(*), P
        end function

        integer function mpp_nelements()
        end function
    
        integer function mpp_nspecies()
        end function
        
        integer function mpp_nreactions()
        end function
        
        integer function mpp_n_mass_eqns()
        end function
        
        integer function mpp_n_energy_eqns()
        end function
        
        integer function mpp_element_index(element)
            character(len=*) :: element
        end function
        
        integer function mpp_species_index(species)
            character(len=*) :: species
        end function
        
        real(kind=8) function mpp_number_density()
        end function
        
        real(kind=8) function mpp_density()
        end function

        !real(kind=8) function mpp_density_tpx(T, P, X)
        !    real(kind=8), intent(in) :: T
        !    real(kind=8), intent(in) :: P
        !    real(kind=8), dimension(:) :: X
        !end function

        real(kind=8) function mpp_pressure()
        end function
        
        real(kind=8) function mpp_mixture_mw()
        end function

        real(kind=8) function mpp_mixture_t()
        end function
        
        real(kind=8) function mpp_mixture_frozen_cp_mass()
        end function
        
        real(kind=8) function mpp_mixture_frozen_cv_mass()
        end function
        
        real(kind=8) function mpp_mixture_frozen_gamma()
        end function
        
        real(kind=8) function mpp_mixture_frozen_sound_speed()
        end function
        
        real(kind=8) function mpp_mixture_h_mass()
        end function
        
        real(kind=8) function mpp_mixture_e_mass()
        end function
        
        integer function mpp_ncollision_pairs()
        end function
        
        real(kind=8) function mpp_viscosity()
        end function

        real(kind=8) function mpp_equilibrium_thermal_conductivity()
        end function
        
        real(kind=8) function mpp_heavy_thermal_conductivity()
        end function

        real(kind=8) function mpp_electron_thermal_conductivity()
        end function

        real(kind=8) function mpp_internal_thermal_conductivity(T)
            real(kind=8), intent(in) :: T
        end function

        real(kind=8) function mpp_reactive_thermal_conductivity()
        end function
   
        real(kind=8) function mpp_sigma()
        end function

        logical function mpp_has_electrons()
        end function

        real(kind=8) function mpp_rotational_thermal_conductivity()
        end function

        real(kind=8) function mpp_vibrational_thermal_conductivity()
        end function

        real(kind=8) function mpp_electronic_thermal_conductivity()
        end function
        
        real(kind=8) function mpp_electron_thermal_diffusion_ratios()
        end function

        logical function mpp_solve_surface_balance_func()
        end function

        ! Largest number of Newton iterations in one wall solve, at least 1.
        ! Each mpp_initialize restores the default of 5.
        subroutine mpp_set_iterations_surface_balance(iterations)
            integer, intent(in) :: iterations
        end subroutine

        ! The same, but returns 0 if the limit was set and -1 if it was refused.
        ! It is refused if it is below 1 or if there is no mixture with a
        ! gsi_mechanism. The former limit then stays.
        integer function mpp_set_iterations_surface_balance_status(iterations)
            integer, intent(in) :: iterations
        end function

        ! Surface mass balance as mpp_surface_mass_balance_general, with the
        ! part of each element of the mixture in Bc returned in Bk. The parts
        ! of the elements of the condensed phase sum to Bc, which is not
        ! limited to 1e-15 from below here. Returns 1 if the condensed species
        ! at the wall can take up the condensed phase in any amount, 0 if not,
        ! as when one of its elements is used up (Bc then depends on the amount
        ! of condensed phase assumed), and -1 after an error if errors are
        ! returned.
        integer function mpp_surface_mass_balance_elements( &
                Yke, Ykg, Ykc, T, P, Bg, Bc, hw, Bk, Xs)
            real(kind=8), intent(in) :: Yke(*), Ykg(*), Ykc(*), T, P, Bg
            ! Results. After a returned error they keep their former values.
            real(kind=8), intent(inout) :: Bc, hw, Bk(*), Xs(*)
        end function
    end interface

    contains

    subroutine mpp_solve_surface_balance(converged)
        logical, intent(out), optional :: converged
        logical :: status

        status = mpp_solve_surface_balance_func()
        if (present(converged)) then
            converged = status
        end if
    end subroutine mpp_solve_surface_balance

end module mutationpp
