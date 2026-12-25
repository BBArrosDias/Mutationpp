program test_state_status
    use mutationpp
    use, intrinsic :: ieee_arithmetic
    implicit none
    real(8) :: rho(11), floor_energy, hot_energy, invalid(11)
    real(8) :: rho5(5), bad5(5), e5(5,2), energy(2), temperatures(2)
    integer :: i

    rho = 0.0_8
    ! tacot-air_35 selects NASA-9, which lacks separate mode energies.
    if (mpp_initialize_status('tacot-air_35', 'ChemNonEqTTv') /= MPP_STATE_ERROR) error stop 14
    if (mpp_set_state_status(rho, [300.0_8], 1) /= MPP_STATE_ERROR) error stop 1
    call mpp_initialize('air_11', 'ChemNonEq1T')
    if (mpp_nspecies() /= size(rho)) error stop 2
    rho(mpp_species_index('N2')) = 0.0077_8
    rho(mpp_species_index('O2')) = 0.0023_8

    ! Exercise the original subroutine and a genuine solution at the floor.
    call mpp_set_state(rho, [50.0_8], 1)
    floor_energy = mpp_density() * mpp_mixture_e_mass()
    if (mpp_set_state_status(rho, [9000.0_8], 1) /= MPP_STATE_OK) error stop 3
    if (mpp_initialize_status('tacot-air_35', 'ChemNonEqTTv') /= MPP_STATE_ERROR) error stop 15
    if (mpp_nspecies() /= 11 .or. mpp_mixture_t() /= 9000.0_8) error stop 16
    hot_energy = mpp_density() * mpp_mixture_e_mass()
    if (mpp_set_state_status(rho, [floor_energy], 0) /= MPP_STATE_OK) error stop 4
    do i = 1, 2
        if (mpp_set_state_status(rho, [floor_energy-1000.0_8], 0) /= MPP_STATE_CLIPPED) error stop 5
        if (mpp_mixture_t() /= 50.0_8) error stop 6
    end do
    if (mpp_set_state_status(rho, [floor_energy], 0) /= MPP_STATE_OK) error stop 7
    if (mpp_set_state_status(rho, [hot_energy], 0) /= MPP_STATE_OK) error stop 8
    invalid = ieee_value(0.0_8, ieee_quiet_nan)
    if (mpp_set_state_status(invalid, [invalid(1)], 0) /= MPP_STATE_ERROR) error stop 9
    if (mpp_set_state_status(rho, [invalid(1)], 0) /= MPP_STATE_ERROR) error stop 10
    if (mpp_set_state_status(rho, [hot_energy], 99) /= MPP_STATE_ERROR) error stop 11
    if (.not. (abs(mpp_mixture_t()-9000.0_8) < 1.e-7_8)) error stop 12
    if (mpp_set_state_status(rho, [300.0_8], 1) /= MPP_STATE_OK) error stop 13
    if (mpp_initialize_status('air_5', 'ChemNonEqTTv') /= MPP_STATE_OK) error stop 17
    if (mpp_nspecies() /= 5 .or. mpp_n_energy_eqns() /= 2) error stop 18

    ! Two temperatures: invalid updates are errors and keep the state.
    rho5 = 0.0_8
    rho5(mpp_species_index('N2')) = 0.0077_8
    rho5(mpp_species_index('O2')) = 0.0023_8
    if (mpp_set_state_status(rho5, [9000.0_8, 4000.0_8], 1) /= MPP_STATE_OK) error stop 19
    call mpp_species_e_mass(e5)
    energy = matmul(rho5, e5)
    if (mpp_set_state_status(rho5, [300.0_8, 300.0_8], 1) /= MPP_STATE_OK) error stop 20
    if (mpp_set_state_status(rho5, energy, 0) /= MPP_STATE_OK) error stop 21
    bad5 = rho5
    bad5(mpp_species_index('N')) = -1.e-20_8
    if (mpp_set_state_status(bad5, energy, 0) /= MPP_STATE_ERROR) error stop 22
    if (mpp_set_state_status(rho5, [invalid(1), energy(2)], 0) /= MPP_STATE_ERROR) error stop 23
    if (mpp_set_state_status(rho5, [energy(1), -1000.0_8], 0) /= MPP_STATE_ERROR) error stop 24
    if (mpp_set_state_status(rho5, [energy(2)-1.e6_8, energy(2)], 0) /= MPP_STATE_ERROR) error stop 25
    if (mpp_set_state_status(rho5, [0.0_8, 300.0_8], 1) /= MPP_STATE_ERROR) error stop 26
    call mpp_get_temperatures(temperatures)
    if (.not. all(abs(temperatures-[9000.0_8, 4000.0_8]) < 1.e-6_8)) error stop 27
    if (mpp_set_state_status(rho5, energy, 0) /= MPP_STATE_OK) error stop 28

    ! The subroutine does not report a bad cell, but the next one is right.
    do i = 1, 2
        call mpp_set_state(rho5, [energy(1), -1.e-9_8*energy(1)], 0)
    end do
    call mpp_set_state(rho5, energy, 0)
    call mpp_get_temperatures(temperatures)
    if (.not. all(abs(temperatures-[9000.0_8, 4000.0_8]) < 1.e-6_8)) error stop 29
    call mpp_destroy()
end program test_state_status
