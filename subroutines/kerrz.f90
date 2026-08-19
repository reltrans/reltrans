module kerrz
    use kerrz_interface
    use rtconstants, only: pi, wp
    use iso_c_binding, only: c_double

    implicit none

    ! This effective infinity r coordinate is for compatability with what YNOGK
    ! used to do.
    real(wp), parameter :: R_AT_INFINITY = 1.0e5_wp

    ! This is a singleton that represents the thread pool that can be used to
    ! parallelise kerrz specific operations.
    type(krz_ThreadPool) :: kerrz_thread_pool

    ! This is the emissivity cache that holds the last calculated emissivity
    ! profile.
    ! TODO: move this to where kerrz_metric lives
    type(krz_EmissivityCache) :: kerrz_cache

    ! This is the continuum transfer function cache that holds the last
    ! calculated ring-like corona transfer function.
    type(krz_ContinuumRing) :: kerrz_continuum_cache

    ! This is used to track whether the threads have been initialised or not.
    logical :: kerrz_ready = .false.

    type :: LamppostContinuum
        ! This is |∂cosδ / ∂cosθ|, the lensing factor.
        real(wp) :: lensing_factor
        ! The cosine of the angle on the local sky, with δ=0 pointing towards
        ! the black hole.
        real(wp) :: cos_delta
        ! The corona-to-observer time.
        real(wp) :: time
        ! The impact parameters for this geodesic.
        real(wp) :: alpha, beta
    end type LamppostContinuum

contains

    subroutine kerrz_init_threads()
        ! Need a dummy metric to setup the emissivity cache.
        type(krz_KerrMetric) :: kerr_metric
        !> Initialise the kerrz thread pool for parallel computations.
        if (kerrz_ready) then
            return
        end if
        ! The _8 means this is an INTEGER 8 literal in Fortran.
        if (krz_ThreadPool_init(kerrz_thread_pool, 0_8)                        &
            .ne. KRZ_RETCODE_SUCCESS) then
            write (*,*) "Failed to initialise thread pool"
            stop 1
        end if

        kerr_metric = krz_KerrMetric_init(1.0d0, 0.998d0)
        if (krz_EmissivityCache_init(kerrz_cache, 1000000_8)                    &
            .ne. KRZ_RETCODE_SUCCESS) then
            write (*,*) "Failed to initialise emissivity cache"
            stop 1
        end if

        kerrz_ready = .true.
    end subroutine kerrz_init_threads

    type(krz_TraceResult) function trace_impact_parameters(metric, mu_obs,     &
        alpha, beta, distance) result(res)
        !> Trace a photon on an image plane parameterised by some impact
        !> parameters `alpha` and `beta`. The image plane is assumed to be at
        !> infinity, though the exact distance can be set with the optional
        !> `distance` parameter.
        type(krz_KerrMetric), intent(in) :: metric
        real(wp), intent(in) :: mu_obs, alpha, beta
        real(wp), optional, intent(in) :: distance
        real(wp) :: dist
        type(krz_InitialConditions) :: ic
        type(krz_FourVector) :: x_obs

        ! The default distance is `R_AT_INFINITY` unless provided by the user
        if (present(distance)) dist = distance
        if (.not. present(distance)) dist = R_AT_INFINITY

        x_obs = krz_FourVector(t = 0.0_wp, r = dist, th = acos(mu_obs),        &
            ph = 0.0_wp)

        ! TODO: remove this once kerrz has fully face-on implemented
        if (abs(x_obs%th) < 1e-3_wp) then
            x_obs%th = 1e-3_wp
        end if

        ic = krz_fromImpactParameters(metric, x_obs, alpha, beta)
        res = krz_traceToAngle(metric, ic, pi / 2.0_wp)
    end function trace_impact_parameters

    type(krz_TraceResult) function trace_lamppost(metric, h, delta_s)          &
        result(res)
        !> Trace a photon from a lamppost at some height `h` to the disc with an
        !> initial inclination angle `delta_s` in the local sky of the lamppost.
        !>
        !> As in Ingram et al. 2019, the convention is that `delta_s = 0` traces
        !> directly downwards towards the black hole, and `delta_s = pi` directly
        !> upwards towards infinity.
        type(krz_KerrMetric), intent(in) :: metric
        real(wp), intent(in) :: h, delta_s
        type(krz_InitialConditions) :: ic
        type(krz_FourVector) :: x
        type(krz_OrthonormalFrame) :: frame

        ! Theta in the four-position cannot be directly on the spin axis
        ! currently in kerrz so it is marginally offset here to avoid errors.
        ! TODO: cache the frame and pass it in as an argument to avoid
        ! recomputation.
        x = krz_FourVector(t=0.0_wp, r=h, th=1.0e-5_wp, ph=0.0_wp)
        frame = krz_stationaryFrame(metric, x)
        ic = krz_fromSkyAngles(metric, frame, delta_s - pi, 0.0_wp)
        res = krz_traceToAngle(metric, ic, pi / 2.0_wp)
    end function trace_lamppost

    type(LamppostContinuum) function trace_lensing(metric, h, r_obs, mu_obs)   &
        result(cont)
        type(krz_KerrMetric), intent(in) :: metric
        real(wp), intent(in) :: h, r_obs, mu_obs
        type(krz_ContinuumLamppost) :: continuum
        type(krz_FourVector) :: x

        x = krz_FourVector(t=0.0_wp, r=r_obs, th=acos(mu_obs), ph=0.0_wp)

        ! TODO: remove this once kerrz has fully face-on implemented
        if (abs(x%th) < 1e-3_wp) then
            x%th = 1e-3_wp
        end if

        continuum = krz_traceContinuumLamppost(metric, x, h, 0.0_wp)

        ! Note the angle mapping to be consistent with the Reltrans convention.
        ! Also the sign change on beta.
        cont = LamppostContinuum(lensing_factor=1.0_wp/continuum%dcosd_dcosth, &
            cos_delta = cos(pi - continuum%angle_delta),                       &
            time = continuum%res%x_final%t, alpha = continuum%alpha,           &
            beta = continuum%beta)
    end function trace_lensing

    subroutine stage_ring_emissivity(kerr_metric, radius, theta)
        !> Calculate the emissivity profile for a ring-like corona with a
        !> particular height and radius.
        real(wp), intent(in) :: radius, theta
        type(krz_KerrMetric), intent(in) :: kerr_metric
        real(wp) :: height, offset
        type(krz_RingCorona) :: corona
        height = radius * cos(theta)
        offset = radius * sin(theta)
        print *, "M: ", kerr_metric%M, "a: ", kerr_metric%a
        print *, "height: ", height, "radius: ", offset
        corona = krz_RingCorona(height, offset, 1.0_wp)
        if (krz_emissivity_ring(kerrz_thread_pool, kerrz_cache, kerr_metric,   &
            corona) .ne. KRZ_RETCODE_SUCCESS) then
            write (*,*) "Failed to calculate emissivity profile."
            stop 1
        end if
        print *, "Success"
    end subroutine stage_ring_emissivity

    subroutine stage_ring_continuum(metric, mu_obs, radius, theta)
        !> Calculate the emissivity profile for a ring-like corona with a
        !> particular height and radius.
        real(wp), intent(in) :: mu_obs, radius, theta
        type(krz_KerrMetric), intent(in) :: metric
        real(wp) :: height, offset
        type(krz_RingCorona) :: corona
        type(krz_FourVector) :: x_obs
        height = radius * cos(theta)
        offset = radius * sin(theta)
        corona = krz_RingCorona(height, offset, 1.0_wp)

        x_obs = krz_FourVector(t = 0.0d0, r = R_AT_INFINITY,                   &
            th = acos(mu_obs), ph = 0.0d0)

        ! TODO: remove this once kerrz has fully face-on implemented
        if (abs(x_obs%th) < 1d-3) then
            x_obs%th = 1d-3
        end if

        if (krz_traceContinuumRing(kerrz_continuum_cache, metric, x_obs,  &
            corona) .ne. KRZ_RETCODE_SUCCESS) then
            write (*,*) "Failed to calculate continuum."
            stop 1
        end if
        print *, "Success"
    end subroutine stage_ring_continuum

    type(krz_EmissivityTrace) function emissivity_values_at(r, phi) result (em)
        !> Interpolate from the emissivity cache the emissivity profile at a
        !> particular radius on the accretion disc.
        real(wp), intent(in) :: r, phi
        em = krz_interpolate_emissivity(kerrz_cache, r, phi)
    end function emissivity_values_at

    type(krz_ContinuumRingPoint) function ring_continuum_at(phi) result (point)
        !> Calculate the lensing factor and energyshift at a particular `phi`
        !> coordinate along the ring.
        real(wp), intent(in) :: phi
        point = krz_interpolate_continuum(kerrz_continuum_cache, phi)
    end function ring_continuum_at

    ! These subroutines are defined for the test suite:
    subroutine test_kerrz_trace(spin, mu_obs, alpha, beta, t, r, theta, phi)   &
        bind(C, name="test_kerrz_trace")
        real(c_double), intent(in) :: spin, mu_obs, alpha, beta
        real(c_double), intent(out) :: t, r, theta, phi
        type(krz_KerrMetric) :: metric
        type(krz_TraceResult) :: res
        metric = krz_KerrMetric_init(1.0_wp, spin)
        res = trace_impact_parameters(metric, mu_obs, alpha, beta)
        t = res%x_final%t
        r = res%x_final%r
        theta = res%x_final%th
        phi = res%x_final%ph
    end subroutine test_kerrz_trace

    subroutine test_kerrz_trace_lamppost(spin, h, delta_s, t, r, theta, phi)   &
        bind(C, name="test_kerrz_trace_lamppost")
        real(c_double), intent(in) :: spin, h, delta_s
        real(c_double), intent(out) :: t, r, theta, phi
        type(krz_KerrMetric) :: metric
        type(krz_TraceResult) :: res
        metric = krz_KerrMetric_init(1.0_wp, spin)
        res = trace_lamppost(metric, h, delta_s)
        t = res%x_final%t
        r = res%x_final%r
        theta = res%x_final%th
        phi = res%x_final%ph
    end subroutine test_kerrz_trace_lamppost

    subroutine test_kerrz_lensing(spin, h, r_obs, mu_obs, lensing_factor,      &
        cos_delta, time) bind(C, name="test_kerrz_lensing")
        real(c_double), intent(in) :: spin, h, r_obs, mu_obs
        real(c_double), intent(out) :: lensing_factor, cos_delta, time
        type(krz_KerrMetric) :: metric
        type(LamppostContinuum) :: cont
        metric = krz_KerrMetric_init(1.0_wp, spin)
        cont = trace_lensing(metric, h, r_obs, mu_obs)
        lensing_factor = cont%lensing_factor
        cos_delta = cont%cos_delta
        time = cont%time
    end subroutine test_kerrz_lensing

end module kerrz
