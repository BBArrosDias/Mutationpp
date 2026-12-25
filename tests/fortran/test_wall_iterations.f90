program test_wall_iterations
    use mutationpp
    implicit none
    integer, parameter :: most = 20
    real(8), parameter :: edge_T = 5000.0_8, P = 1000.0_8, dx = 1.e-3_8 ! K, Pa, m
    real(8), parameter :: guess = 1000.0_8, sigma = 5.670374e-8_8 ! K, W/m^2/K^4
    real(8) :: edge(5), gas(5), wall(5), T(most), default_T, again, conductivity, radiation
    logical :: converged(most), ok
    integer :: n, needed

    ! Without a mixture or a wall there is no limit to set.
    if (mpp_set_iterations_surface_balance_status(5) /= -1) error stop 10
    call mpp_initialize('air5_RRHO_ChemNonEq1T', 'ChemNonEq1T')
    if (mpp_set_iterations_surface_balance_status(5) /= -1) error stop 11
    call mpp_destroy()

    ! Air at 5000 K heats an inert wall that radiates as a black body. The
    ! first guess of 1000 K is far below the temperature of the wall.
    call start()
    call solve(default_T, ok)
    if (ok) error stop 1
    do n = 1, most
        call mpp_set_iterations_surface_balance(n)
        call solve(T(n), converged(n))
    end do

    ! Every limit below the needed number fails, every other one succeeds.
    needed = most + 1 - count(converged)
    if (needed <= 6 .or. needed > most) error stop 2
    if (any(converged(:needed-1))) error stop 3

    ! The default is 5. Limits of 4 and 6 end at other temperatures.
    if (.not. same(default_T, T(5))) error stop 4
    if (same(default_T, T(4)) .or. same(default_T, T(6))) error stop 5

    ! The function with a status sets the same limits. It refuses limits below 1
    ! and keeps the former one.
    do n = 4, 6
        if (mpp_set_iterations_surface_balance_status(n) /= 0) error stop 12
        if (mpp_set_iterations_surface_balance_status(0) /= -1) error stop 13
        if (mpp_set_iterations_surface_balance_status(-1) /= -1) error stop 14
        call solve(again, ok)
        if (ok .or. .not. same(again, T(n))) error stop 15
    end do
    if (mpp_set_iterations_surface_balance_status(most) /= 0) error stop 16

    ! The converged wall radiates the heat that the gas conducts to it. The
    ! temperature after 5 iterations is off by more than 1%.
    call mpp_set_state(wall, [T(most)], 1)
    call mpp_frozen_thermal_conductivity(conductivity)
    radiation = sigma*T(most)**4
    if (.not. abs(conductivity*(edge_T-T(most))/dx - radiation) < 1.e-5_8*radiation) error stop 6
    if (abs(default_T-T(most)) < 0.01_8*T(most)) error stop 7

    ! A new mixture starts from the default again.
    call start()
    call solve(again, ok)
    if (ok .or. .not. same(again, default_T)) error stop 8
    call mpp_destroy()

contains

    subroutine start()
        real(8) :: Y(5), density
        call mpp_initialize('seb_inert_NASA9_ChemNonEq1T', 'ChemNonEq1T')
        if (mpp_nspecies() /= 5) error stop 9
        call mpp_equilibrium_composition(edge_T, P, edge)
        call mpp_convert_x_to_y(edge, Y)
        call mpp_density_tpx(guess, P, edge, density)
        gas = density*Y
        call mpp_set_diffusion_model(edge, dx)
        call mpp_set_cond_heat_flux([edge_T], dx)
    end subroutine

    ! Always starts from the first guess.
    subroutine solve(wall_T, ok)
        real(8), intent(out) :: wall_T
        logical, intent(out) :: ok
        real(8) :: temperature(1)
        call mpp_set_surface_state(gas, [guess], 1)
        call mpp_solve_surface_balance(ok)
        call mpp_get_surface_state(wall, temperature, 1)
        wall_T = temperature(1)
    end subroutine

    logical function same(a, b)
        real(8), intent(in) :: a, b
        same = abs(a-b) <= 1.e-12_8*abs(b)
    end function

end program
