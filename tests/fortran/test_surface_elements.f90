! Equilibrium surface mass balance through the Fortran interface: the routine
! that also returns the part of each element, and the error of the older
! routines for a mixture without carbon. Run in tests/c++/data.
program test_surface_elements
    use mutationpp
    implicit none

    real(kind=8), parameter :: P = 1000.0_8
    real(kind=8) :: yke(3), ykg(3), ykc(3), bk(3), xs(7), xs_general(7)
    real(kind=8) :: air(2), none(2), x5(5)
    real(kind=8) :: Bc, hw, Bc_general, hw_general
    integer :: iN, iNa, iMg, supplied
    character(len=600) :: text

    ! Nitrogen atoms over sodium and magnesium in equal numbers of atoms.
    call mpp_initialize('sodium_magnesium_NASA9_equil', 'ChemNonEq1T')
    if (mpp_nelements() /= 3 .or. mpp_nspecies() /= 7) error stop 1
    iN = mpp_element_index('N')
    iNa = mpp_element_index('Na')
    iMg = mpp_element_index('Mg')
    if (min(iN, iNa, iMg) < 1) error stop 2

    yke = 0.0_8; ykg = 0.0_8; ykc = 0.0_8
    yke(iN) = 1.0_8
    ykc(iNa) = 22.98976928_8
    ykc(iMg) = 24.305_8
    ykc = ykc/sum(ykc)

    ! Both metals are condensed at 700 K.
    bk = -7.0_8
    supplied = mpp_surface_mass_balance_elements( &
        yke, ykg, ykc, 700.0_8, P, 0.0_8, Bc, hw, bk, xs)
    if (supplied /= 1) error stop 3
    if (abs(Bc - 0.1952087_8) > 2.0e-6_8) error stop 4
    if (abs(bk(iNa) + bk(iMg) - Bc) > 1.0e-12_8) error stop 5
    if (abs(bk(iN)) > 1.0e-12_8) error stop 6
    if (bk(iNa) < 50.0_8*bk(iMg)) error stop 7

    ! The routine without the parts gives the same rate and wall gas.
    call mpp_surface_mass_balance_general( &
        yke, ykg, ykc, 700.0_8, P, 0.0_8, Bc_general, hw_general, xs_general)
    if (abs(Bc - Bc_general) > 1.0e-13_8*Bc) error stop 8
    if (hw /= hw_general) error stop 9
    if (any(xs /= xs_general)) error stop 10

    ! At 850 K the sodium is used up.
    supplied = mpp_surface_mass_balance_elements( &
        yke, ykg, ykc, 850.0_8, P, 0.0_8, Bc, hw, bk, xs)
    if (supplied /= 0) error stop 11
    if (abs(bk(iNa) - 100.0_8*ykc(iNa)) > 1.0e-6_8) error stop 12

    ! Errors can be returned: a negative mass fraction.
    call mpp_set_error_mode(MPP_ERRORS_RETURN)
    ykc(iMg) = -ykc(iMg)
    Bc = -7.0_8
    supplied = mpp_surface_mass_balance_elements( &
        yke, ykg, ykc, 700.0_8, P, 0.0_8, Bc, hw, bk, xs)
    if (supplied /= -1) error stop 13
    if (Bc /= -7.0_8) error stop 14
    if (mpp_error_count() /= 1) error stop 15
    call mpp_error_message(text)
    if (index(text, 'mpp_surface_mass_balance_elements') /= 1) error stop 16
    if (index(text, 'condensed phase') == 0) error stop 17
    call mpp_clear_error()
    call mpp_destroy()

    ! A carbon surface is the default of the older routine. A mixture without
    ! carbon reports that instead of writing outside an array.
    call mpp_initialize('air5_NASA-9_ChemNonEq1T', 'ChemNonEq1T')
    air = 0.0_8; none = 0.0_8
    air(mpp_element_index('N')) = 0.767_8
    air(mpp_element_index('O')) = 0.233_8
    Bc = -7.0_8
    call mpp_surface_mass_balance(air, none, 2000.0_8, 101325.0_8, 0.0_8, Bc, hw, x5)
    if (mpp_error_count() /= 1) error stop 18
    if (Bc /= -7.0_8) error stop 19
    call mpp_error_message(text)
    if (index(text, 'mpp_surface_mass_balance:') /= 1) error stop 20
    if (index(text, 'this mixture has no carbon') == 0) error stop 21
    call mpp_clear_error()
    call mpp_destroy()

    print '(a)', 'surface mass balance with element parts: all checks passed'
end program test_surface_elements
