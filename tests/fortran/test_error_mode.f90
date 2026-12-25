! With MPP_ERRORS_RETURN a routine that fails returns to the caller, who can
! ask how many calls failed and why. The default ends the program instead;
! test_error_stop.f90 covers it.
program test_error_mode
    use mutationpp
    use, intrinsic :: ieee_arithmetic
    implicit none
    real(8), parameter :: edge_T = 5000.0_8, P = 1000.0_8, dx = 1.e-3_8 ! K, Pa, m
    real(8) :: rho(11), bad(11), rho5(5), out5(5), edge(5), Y(5), T(1)
    real(8) :: value, viscosity, density, blowing
    character(len=600) :: text ! a message can hold a long file path
    character(len=16) :: name
    character(len=5) :: short
    integer :: n
    logical :: flag

    ! The default ends the program. Nothing is on record.
    if (mpp_error_mode() /= MPP_ERRORS_STOP) error stop 1
    if (mpp_error_count() /= 0) error stop 2
    call mpp_error_message(text)
    if (text /= ' ') error stop 3
    call mpp_set_error_mode(MPP_ERRORS_RETURN)
    if (mpp_error_mode() /= MPP_ERRORS_RETURN) error stop 4

    ! Without a mixture a function gives 0, not-a-number or .false. and a
    ! subroutine leaves its output as it was.
    n = mpp_nspecies()
    if (n /= 0 .or. mpp_error_count() /= 1) error stop 5
    value = mpp_viscosity()
    if (.not. ieee_is_nan(value) .or. mpp_error_count() /= 2) error stop 6
    flag = mpp_has_electrons()
    if (flag .or. mpp_error_count() /= 3) error stop 7
    rho = -7.0_8
    call mpp_species_densities(rho)
    if (any(rho /= -7.0_8) .or. mpp_error_count() /= 4) error stop 8

    ! The message is that of the first failure. Clearing empties the record.
    call mpp_error_message(text)
    if (index(text, 'mpp_nspecies: ') /= 1) error stop 9
    if (index(text, 'was called before mpp_initialize') == 0) error stop 10
    call mpp_error_message(short)
    if (short /= 'mpp_n') error stop 11
    call mpp_clear_error()
    if (mpp_error_count() /= 0) error stop 12
    call mpp_error_message(text)
    if (text /= ' ') error stop 13

    ! An unknown mixture is reported and there is still no mixture.
    call mpp_initialize('no_such_mixture', 'ChemNonEq1T')
    if (mpp_error_count() /= 1) error stop 14
    call mpp_error_message(text)
    if (index(text, 'mpp_initialize: ') /= 1) error stop 15
    if (index(text, 'no_such_mixture') == 0) error stop 16
    n = mpp_nspecies()
    if (n /= 0 .or. mpp_error_count() /= 2) error stop 17
    call mpp_clear_error()

    ! A valid mixture works as always and records nothing.
    call mpp_initialize('air_11', 'ChemNonEq1T')
    if (mpp_nspecies() /= 11) error stop 18
    rho = 0.0_8
    rho(mpp_species_index('N2')) = 0.0077_8 ! kg/m^3
    rho(mpp_species_index('O2')) = 0.0023_8
    call mpp_set_state(rho, [3000.0_8], 1)
    viscosity = mpp_viscosity()
    if (.not. viscosity > 0.0_8) error stop 19
    flag = mpp_has_electrons()
    if (.not. flag) error stop 20
    call mpp_species_name(mpp_species_index('N2'), name)
    if (name /= 'N2') error stop 21
    if (mpp_error_count() /= 0) error stop 22

    ! A bad state is reported and the state before it stays.
    bad = rho
    bad(mpp_species_index('N')) = -1.e-20_8
    call mpp_set_state(bad, [300.0_8], 1)
    if (mpp_error_count() /= 1) error stop 23
    if (mpp_mixture_t() /= 3000.0_8) error stop 24
    if (mpp_viscosity() /= viscosity) error stop 25
    call mpp_set_state(rho, [-300.0_8], 1)
    call mpp_set_state(rho, [300.0_8], 7)
    if (mpp_error_count() /= 3) error stop 26
    call mpp_error_message(text)
    if (index(text, 'mpp_set_state: ') /= 1) error stop 27
    if (index(text, 'Invalid partial density') == 0) error stop 28
    if (mpp_mixture_t() /= 3000.0_8) error stop 29

    ! An index outside 1 to 11 is reported and the name stays.
    name = 'unchanged'
    call mpp_species_name(99, name)
    call mpp_species_name(0, name)
    if (name /= 'unchanged' .or. mpp_error_count() /= 5) error stop 30
    call mpp_clear_error()
    call mpp_species_name(12, name)
    call mpp_error_message(text)
    if (index(text, 'mpp_species_name: ') /= 1) error stop 31
    if (index(text, 'species index = 12') == 0) error stop 32

    ! A failed initialization keeps the mixture and its state.
    call mpp_initialize('air_11', 'NoSuchModel')
    if (mpp_error_count() /= 2) error stop 33
    if (mpp_nspecies() /= 11 .or. mpp_mixture_t() /= 3000.0_8) error stop 34

    ! An unknown mode is an error and keeps the mode.
    call mpp_set_error_mode(2)
    if (mpp_error_count() /= 3) error stop 35
    if (mpp_error_mode() /= MPP_ERRORS_RETURN) error stop 36
    call mpp_clear_error()

    ! The functions with a status report through their result only.
    if (mpp_set_state_status(bad, [300.0_8], 1) /= MPP_STATE_ERROR) error stop 37
    if (mpp_initialize_status('no_such_mixture', 'ChemNonEq1T') /= MPP_STATE_ERROR) error stop 38
    if (mpp_set_iterations_surface_balance_status(5) /= -1) error stop 39
    if (mpp_error_count() /= 0) error stop 40

    ! Air with five species has no wall. Its eight wall routines say so.
    call mpp_initialize('air5_RRHO_ChemNonEq1T', 'ChemNonEq1T')
    if (mpp_nspecies() /= 5) error stop 41
    flag = mpp_has_electrons()
    if (flag) error stop 42
    rho5 = 0.0_8
    rho5(mpp_species_index('N2')) = 0.0077_8
    rho5(mpp_species_index('O2')) = 0.0023_8
    out5 = -7.0_8
    T = -7.0_8
    blowing = -7.0_8
    call mpp_set_surface_state(rho5, [300.0_8], 1)
    call mpp_get_surface_state(out5, T, 1)
    call mpp_surface_production_rates(out5)
    call mpp_set_diffusion_model(rho5, dx)
    call mpp_set_cond_heat_flux([300.0_8], dx)
    call mpp_set_iterations_surface_balance(5)
    flag = .true.
    call mpp_solve_surface_balance(flag)
    call mpp_mass_blowing_rate(blowing)
    if (mpp_error_count() /= 8) error stop 43
    if (flag .or. any(out5 /= -7.0_8) .or. T(1) /= -7.0_8 .or. blowing /= -7.0_8) error stop 44
    call mpp_error_message(text)
    if (index(text, 'mpp_set_surface_state: ') /= 1) error stop 45
    if (index(text, 'no gsi_mechanism') == 0) error stop 46
    call mpp_clear_error()

    ! The gas of that mixture is not harmed.
    call mpp_set_state(rho5, [3000.0_8], 1)
    if (.not. mpp_viscosity() > 0.0_8 .or. mpp_error_count() /= 0) error stop 47

    ! A mixture with a wall: limits below 1 are reported, and the wall solve
    ! of test_wall_iterations.f90 converges with a limit of 20.
    call mpp_initialize('seb_inert_NASA9_ChemNonEq1T', 'ChemNonEq1T')
    call mpp_set_iterations_surface_balance(0)
    call mpp_set_iterations_surface_balance(-1)
    if (mpp_error_count() /= 2) error stop 48
    call mpp_error_message(text)
    if (index(text, 'mpp_set_iterations_surface_balance: ') /= 1) error stop 49
    if (index(text, 'at least 1 iteration') == 0) error stop 50
    call mpp_clear_error()
    call mpp_equilibrium_composition(edge_T, P, edge)
    call mpp_convert_x_to_y(edge, Y)
    call mpp_density_tpx(1000.0_8, P, edge, density)
    call mpp_set_diffusion_model(edge, dx)
    call mpp_set_cond_heat_flux([edge_T], dx)
    call mpp_set_iterations_surface_balance(20)
    call mpp_set_surface_state(density*Y, [1000.0_8], 1)
    flag = .false.
    call mpp_solve_surface_balance(flag)
    if (.not. flag .or. mpp_error_count() /= 0) error stop 51

    ! The mode outlives the mixture.
    call mpp_destroy()
    if (mpp_error_mode() /= MPP_ERRORS_RETURN) error stop 52
    value = mpp_density()
    if (.not. ieee_is_nan(value) .or. mpp_error_count() /= 1) error stop 53
    call mpp_clear_error()
    call mpp_set_error_mode(MPP_ERRORS_STOP)
    if (mpp_error_mode() /= MPP_ERRORS_STOP .or. mpp_error_count() /= 0) error stop 54
end program test_error_mode
