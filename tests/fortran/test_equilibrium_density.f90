! Equilibrium at given temperature and density through the Fortran interface.
! Run in tests/c++/data.
program test_equilibrium_density
    use mutationpp
    implicit none

    ! The gas constant of the library
    real(kind=8), parameter :: RU = 6.0221415e23_8*1.3806503e-23_8
    real(kind=8), parameter :: T = 800.0_8
    ! Saturation pressures at 800 K in Pa over liquid sodium and solid
    ! magnesium, from the Gibbs energies of the species alone (NASA-9):
    ! p = p0 exp(g_condensed - g_vapour), with the vapour at p0.
    real(kind=8), parameter :: P_SODIUM = 914.3836648307_8
    real(kind=8), parameter :: P_MAGNESIUM = 22.81597310074_8
    real(kind=8), parameter :: DENSITIES(3) = [0.1_8, 1.0_8, 10.0_8]

    real(kind=8) :: xe(3), x(11), x_pressure(11), mw(11), vapour(3)
    real(kind=8) :: P, rho, gas, mass, T_before, P_before, counted(3)
    integer :: found, k, iN, iNa, iMg, jN, jNa, jMg, jNaL, jMgS
    character(len=600) :: text

    ! Without a mixture the routine returns an error and leaves the results.
    call mpp_set_error_mode(MPP_ERRORS_RETURN)
    xe = 1.0_8; x = -7.0_8; P = -7.0_8
    found = mpp_equilibrium_composition_at_density(T, 1.0_8, xe, x, P)
    if (found /= -1) error stop 1
    if (P /= -7.0_8 .or. any(x /= -7.0_8)) error stop 2
    if (mpp_error_count() /= 1) error stop 3
    call mpp_error_message(text)
    if (index(text, 'mpp_equilibrium_composition_at_density') /= 1) error stop 4
    call mpp_clear_error()
    call mpp_set_error_mode(MPP_ERRORS_STOP)

    ! Nitrogen atoms, sodium and magnesium with their condensed species.
    call mpp_initialize('sodium_magnesium_NASA9_equil', 'ChemNonEq1T')
    if (mpp_nelements() /= 3 .or. mpp_nspecies() /= 7) error stop 5
    iN = mpp_element_index('N')
    iNa = mpp_element_index('Na')
    iMg = mpp_element_index('Mg')
    jN = mpp_species_index('N')
    jNa = mpp_species_index('Na')
    jMg = mpp_species_index('Mg')
    jNaL = mpp_species_index('Na(L)')
    jMgS = mpp_species_index('Mg(cr)')
    if (min(iN, iNa, iMg, jN, jNa, jMg, jNaL, jMgS) < 1) error stop 6
    call mpp_species_mw(mw)
    T_before = mpp_mixture_t()
    P_before = mpp_pressure()

    ! Sodium alone. While liquid remains, the pressure is the saturation
    ! pressure at any density, and the vapour fills the volume of the gas:
    ! its mole fraction is P M/(rho R T).
    xe = 0.0_8
    xe(iNa) = 1.0_8
    do k = 1, 3
        x = -7.0_8; P = -7.0_8
        found = mpp_equilibrium_composition_at_density(T, DENSITIES(k), xe, x, P)
        if (found /= 1) error stop 7
        if (abs(P/P_SODIUM - 1.0_8) > 1.0e-10_8) error stop 8
        if (abs(sum(x(1:7)) - 1.0_8) > 1.0e-12_8) error stop 9
        if (abs(x(jNa) + x(jNaL) - 1.0_8) > 1.0e-12_8) error stop 10
        vapour(k) = x(jNa)
        if (abs(vapour(k)/(P_SODIUM*mw(jNa)/(DENSITIES(k)*RU*T)) - 1.0_8) > 1.0e-9_8) &
            error stop 11
    end do
    if (vapour(3) > 0.01_8*vapour(1)*(1.0_8 + 1.0e-9_8)) error stop 12

    ! Both metals under nitrogen. Each metal has its own saturation pressure
    ! and the nitrogen that of an ideal gas in the volume of the gas. The
    ! amounts of the elements need not sum to one.
    xe(iN) = 0.6_8
    xe(iNa) = 1.2_8
    xe(iMg) = 1.2_8
    rho = 1.0_8
    found = mpp_equilibrium_composition_at_density(T, rho, xe, x, P)
    if (found /= 1) error stop 13
    gas = x(jN) + x(jNa) + x(jMg)
    if (x(jNaL) < 0.3_8 .or. x(jMgS) < 0.3_8) error stop 14
    if (abs(P*x(jNa)/gas/P_SODIUM - 1.0_8) > 1.0e-9_8) error stop 15
    if (abs(P*x(jMg)/gas/P_MAGNESIUM - 1.0_8) > 1.0e-9_8) error stop 16
    ! Mass of one mole of atoms in kg, of which 0.2 mol is nitrogen
    mass = 0.2_8*mw(jN) + 0.4_8*mw(jNa) + 0.4_8*mw(jMg)
    if (abs(P*x(jN)/gas/(0.2_8*RU*T*rho/mass) - 1.0_8) > 1.0e-9_8) error stop 17

    ! No answer for a density or a temperature that is not physical.
    x = -7.0_8; P = -7.0_8
    found = mpp_equilibrium_composition_at_density(T, -1.0_8, xe, x, P)
    if (found /= 0) error stop 18
    if (P /= 0.0_8 .or. any(x(1:7) /= 0.0_8)) error stop 19
    found = mpp_equilibrium_composition_at_density(-T, rho, xe, x, P)
    if (found /= 0) error stop 20

    ! The state of the mixture is as it was, and no error was counted.
    if (mpp_mixture_t() /= T_before .or. mpp_pressure() /= P_before) error stop 21
    if (mpp_error_count() /= 0) error stop 22
    call mpp_destroy()

    ! Air without condensed species: the composition at a pressure, at the
    ! density of that composition, gives back the pressure and the composition.
    ! The elements are those of the mixture file, which the routine at given
    ! pressure uses.
    call mpp_initialize('air_11', 'ChemNonEq1T')
    if (mpp_nelements() /= 3 .or. mpp_nspecies() /= 11) error stop 23
    call mpp_equilibrium_composition(6000.0_8, 101325.0_8, x_pressure)
    call mpp_density_tpx(6000.0_8, 101325.0_8, x_pressure, rho)
    xe = 0.0_8
    xe(mpp_element_index('N')) = 0.79_8
    xe(mpp_element_index('O')) = 0.21_8
    found = mpp_equilibrium_composition_at_density(6000.0_8, rho, xe, x, P)
    if (found /= 1) error stop 24
    if (abs(P/101325.0_8 - 1.0_8) > 1.0e-9_8) error stop 25
    if (maxval(abs(x - x_pressure)) > 1.0e-10_8) error stop 26
    ! The elements counted from the species of that composition are those it
    ! was made of, without net charge, and give the same state. They do not
    ! sum to one.
    counted = -7.0_8
    call mpp_element_moles(x_pressure, counted)
    if (abs(counted(mpp_element_index('N'))/counted(mpp_element_index('O')) &
            - 0.79_8/0.21_8) > 1.0e-10_8) error stop 29
    if (abs(counted(mpp_element_index('e-'))) > 1.0e-12_8) error stop 30
    if (abs(sum(counted) - 1.0_8) < 0.1_8) error stop 31
    found = mpp_equilibrium_composition_at_density(6000.0_8, rho, counted, x, P)
    if (found /= 1) error stop 32
    if (abs(P/101325.0_8 - 1.0_8) > 1.0e-9_8) error stop 33
    if (maxval(abs(x - x_pressure)) > 1.0e-10_8) error stop 34
    ! Ten times the density is not the same state.
    found = mpp_equilibrium_composition_at_density(6000.0_8, 10.0_8*rho, xe, x, P)
    if (found /= 1) error stop 27
    if (P < 5.0_8*101325.0_8 .or. P > 10.0_8*101325.0_8) error stop 28
    call mpp_destroy()

    print '(a)', 'equilibrium at given density: all checks passed'
end program test_equilibrium_density
