! Standalone fixed-state benchmark. Read T [K] and 11 partial densities
! [kg/m^3] in air_11 order. Each sample times 500 sets of ten responses.
program benchmark_sm_batch
    use mutationpp
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic
    implicit none
    integer, parameter :: n=11, m=10, repeats=500
    integer :: j, pair, mode, pass, i
    integer(int64) :: start, finish, hz
    real(8) :: rho(n), t, d(n,m), v(n,m), e(m), ref(n,m), field(m)
    real(8) :: elapsed(0:1), sums(0:1), worst_v, worst_e

    read(*,*) t,rho
    call mpp_initialize('air_11','ChemNonEq1T')
    if (mpp_nspecies() /= n) error stop 1
    if (mpp_set_state_status(rho,[t],1) /= 0) error stop 2
    d = 0.0_8
    do j=1,m
        d(j,j) = 1.0_8
        d(n,j) = -1.0_8
        call mpp_stefan_maxwell(d(:,j),ref(:,j),field(j))
    end do
    if (mpp_stefan_maxwell_batch(n,m,d,v,e) /= 0) error stop 3
    if (.not. all(ieee_is_finite(v)) .or. .not. all(ieee_is_finite(e))) error stop 4
    worst_v = maxval(abs(v-ref)/(1.0_8+abs(ref)))
    worst_e = maxval(abs(e-field)/(1.0_8+abs(field)))
    print *, 'max abs(delta)/(1+abs(ref)), velocity then field',worst_v,worst_e
    print *, 'pair, ten scalar calls [us], one batch [us], speed ratio'
    call system_clock(count_rate=hz)
    sums = 0.0_8
    do pair=0,16  ! pair zero warms both paths
        do pass=0,1
            mode = mod(pair+pass,2)
            call system_clock(start)
            do i=1,repeats
                if (mode == 0) then
                    do j=1,m
                        call mpp_stefan_maxwell(d(:,j),v(:,j),e(j))
                    end do
                else
                    if (mpp_stefan_maxwell_batch(n,m,d,v,e) /= 0) error stop 5
                end if
                sums(mode) = sums(mode) + sum(v) + sum(e)
            end do
            call system_clock(finish)
            elapsed(mode) = real(finish-start,8)*1.e6_8/real(hz,8)/repeats
        end do
        if (pair > 0) print *, pair,elapsed,elapsed(0)/elapsed(1)
    end do
    print *, 'checksums',sums
    call mpp_destroy()
end program benchmark_sm_batch
