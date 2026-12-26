! By default an error in a routine without a status ends the program with its
! message. CTest looks for the message and fails if the last line is printed.
program test_error_stop
    use mutationpp
    implicit none
    character(len=32) :: which
    character(len=16) :: name
    real(8) :: rho(11), air(3), none(3), Bc, hw
    integer :: n
    logical :: converged

    call get_command_argument(1, which)
    select case (trim(which))
    case ('before_initialize')
        n = mpp_nspecies()
    case ('no_wall')
        call mpp_initialize('air5_RRHO_ChemNonEq1T', 'ChemNonEq1T')
        call mpp_solve_surface_balance(converged)
    case ('species_index')
        call mpp_initialize('air_11', 'ChemNonEq1T')
        call mpp_species_name(99, name)
    case ('bad_state')
        call mpp_initialize('air_11', 'ChemNonEq1T')
        rho = 0.0_8
        rho(mpp_species_index('N2')) = -1.0_8 ! kg/m^3
        call mpp_set_state(rho, [300.0_8], 1)
    case ('no_carbon')
        ! The surface mass balance takes a carbon surface by default.
        call mpp_initialize('air_11', 'ChemNonEq1T')
        air = 0.0_8; none = 0.0_8
        air(mpp_element_index('N')) = 0.767_8
        air(mpp_element_index('O')) = 0.233_8
        call mpp_surface_mass_balance(air, none, 2000.0_8, 101325.0_8, 0.0_8, Bc, hw, rho)
    case default
        error stop 'unknown case'
    end select
    print '(a)', 'NOT STOPPED'
end program test_error_stop
