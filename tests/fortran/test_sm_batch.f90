program test_sm_batch
    use mutationpp
    use, intrinsic :: ieee_arithmetic
    implicit none
    integer, parameter :: n = 11, nc = n-1
    real(8) :: d(n,nc), v(n,nc), field(nc), ref(n), e, rho(n), mw(n), x(n)
    real(8) :: charge(n), current(n), t
    integer :: j, k

    call mpp_initialize('air_11', 'ChemNonEq1T')
    if (mpp_nspecies() /= n) error stop 1
    call mpp_species_mw(mw)
    charge = 0.0_8
    charge(1) = -1.0_8
    charge(2:6) = 1.0_8
    d = 0.0_8
    do j = 1,nc
        d(j,j) = 1.0_8
        d(n,j) = -1.0_8
    end do
    ! A full basis of zero-sum drives, plus a state change and return.
    do k = 1,3
        x = [0.01_8, 0.004_8, 0.003_8, 0.001_8, 0.001_8, 0.001_8, &
             0.20_8, 0.10_8, 0.01_8, 0.55_8, 0.12_8]
        t = 9000.0_8
        if (k == 2) then
            x(7) = 0.10_8
            x(10) = 0.65_8
            t = 6500.0_8
        end if
        rho = x*mw
        if (mpp_set_state_status(rho, [t], 1) /= MPP_STATE_OK) error stop 2
        if (mpp_stefan_maxwell_batch(n,nc,d,v,field) /= 0) error stop 3
        if (.not. all(ieee_is_finite(v)) .or. .not. all(ieee_is_finite(field))) error stop 4
        do j = 1,nc
            call mpp_stefan_maxwell(d(:,j),ref,e)
            if (norm2(v(:,j)-ref) > 1.e-10_8*(1.0_8+norm2(ref))) error stop 5
            if (abs(field(j)-e) > 1.e-10_8*(1.0_8+abs(e))) error stop 6
            if (abs(dot_product(rho,v(:,j))) > 1.e-11_8*sum(abs(rho*v(:,j)))) error stop 7
            current = charge*x*v(:,j)
            if (abs(sum(current)) > 1.e-10_8*sum(abs(current))+1.e-15_8) error stop 8
        end do
    end do
    v = -7.0_8
    field = 8.0_8
    d(n,nc) = 0.0_8
    if (mpp_stefan_maxwell_batch(n,nc,d,v,field) /= -1) error stop 9
    d(n,nc) = ieee_value(0.0_8, ieee_quiet_nan)
    if (mpp_stefan_maxwell_batch(n,nc,d,v,field) /= -1) error stop 10
    if (any(v /= -7.0_8) .or. any(field /= 8.0_8)) error stop 11
    call mpp_destroy()
end program test_sm_batch
