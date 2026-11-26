module common_types
    use rtconstants, only: wp
    use kerrz, only: krz_KerrMetric
    implicit none

    ! This type is instantiated per-call, so is thread safe.
    ! TODO: This should be moved so that all of the wrappers pass the following
    ! instead of a params array
    type :: t_model_arguments
        ! These are hardcoded with a fixed size of 2, since nlp <= 2. by not
        ! having them be pointers or dynamically allocated, it makes reasoning
        ! about the code a little easier.
        real(wp) :: h(2)
        real(wp) :: DelAB(2), g(2)
        ! Black hole spin (dimensionless):
        real(wp) :: a
        ! Observer inclination in degrees:
        real(wp) :: inc
        ! Inner and outer radii of the accretion disc (rg):
        real(wp) :: rin, rout
        ! Scale height of the accretion disc
        real(wp) :: honr
        ! Cosmological redshift:
        real(wp) :: zcos
        ! Photon index
        real(wp) :: Gamma
        real(wp) :: logxi, Afe, lognep, Cutoff_obs, Cutoff_s, Dkpc, Anorm, beta_p
        real(wp) :: Nh, boost, Mass, floHz, fhiHz, DelA
        integer :: nlp, ReIm, resp_matr, Cp

        ! eta: Fourier frequency dependent normalisation ratio C1(vc) / C2(vc)
        ! See Lucchini et al. 2023 for details.
        real(wp) :: eta

        ! eta_0: Time-averaged normalisation ratio C1 / C2 between the continuum
        ! of the two lampposts. It sets the continuum cutoff and disc
        ! ionisation.
        ! See Lucchini et al. 2023 for details.
        real(wp) :: eta_0

        ! Asymmetry parameter of angular emissivity function:
        real(wp) :: qboost

        ! Linear coefficient of angular emissivity function (b1) and quadratic
        ! coefficient of angular emissivity function (b2):
        real(wp) :: b1, b2

        ! The below are computed from the above
        ! The cosine angle
        real(wp) :: muobs

        ! Use ring-like coronal model. Should future models get added, this
        ! could be promoted to an enumeration of some description.
        logical :: ring_like = .false.

        ! Used only in the ring-like coronal model:
        ! These obey that the (x, z) coordinates of the ring in the x-z plane
        ! are:
        !
        !     x = ring_r * sin(ring_angle)
        !     z = ring_r * cos(ring_angle)
        !
        ! The radial offset from the black hole origin to a point in the ring
        ! (rg):
        real(wp) :: ring_r = 0_wp
        ! The inclination angle (in radians) off of the spin axis at which the
        ! ring is opened to.
        real(wp) :: ring_angle = 0_wp

        ! The kerrz metric used during computations.
        type(krz_KerrMetric) :: metric
    end type t_model_arguments

    ! This type is shared between calls so is not thread safe.
    type :: t_config
        integer :: verbose = 0
        ! firstcall: is this the first time the model has been called?
        logical :: firstcall = .true., needtrans = .true., needconv = .true.
        ! me: Number of mue bins
        ! xe: Number of logr bins: bins 1:xe-1 are logarithmically spaced, bin
        ! xe is everything else
        ! ionvar: ionvar=1 means include ionization variations, ionvar=0 means don't.
        integer :: me, xe, nex, m, ionvar, refvar

        ! TODO: are these really constants, or are they hidden variables?
        ! Constants

        ! Relativistic grid size, i.e. pixel count splitting up the image plane
        ! in polar coordinates.
        integer :: nphi = 200, nro = 200
        ! Non-relativistic grid size:
        integer :: nron = 100, nphin = 100

        ! The number of time bins used for calculating the impulse response function:
        integer :: nt = 2**9

        ! Emin, Emax: min and max of the internal energy grid
        ! (different from output grid)
        real(wp) :: Emin = 1e-2_wp, Emax = 3e3_wp

        ! rnmax: max radius for which GR ray-tracing is used
        ! dlogf: a resolution parameter in base 10
        real(wp) :: rnmax = 300.0_wp, dlogf = 0.09_wp

        real(wp) :: DeltaGamma = 0.01_wp

        ! Toggle whether to calculate the impulse response or not. Since the
        ! impulse response is not directly used in calculations, and must be
        ! read out in another way, this defaults to false.
        logical :: calculate_impulse_response = .false.

        ! internal frequency grid
        ! Number of frequency bins
        integer :: nf
        real(wp) :: f, fac
        real(wp) :: fc, flo, fhi
        ! internal frequency grid, for when we do lag/frequency spectra
        integer :: fbinx
        real(wp), allocatable :: fix(:)

        ! relativistic parameters and limit on rin and h
        real(wp) :: rmin, rh
        real(wp), allocatable :: height(:)

        ! internal energy grid (nex) and output/xspec (ne) energy grid
        ! dloge: logarithmic resolution of the internal energy grid
        real(wp) :: E, dE, dloge

        ! Radial and angle profile
        integer :: mubin, rbin, ibin

        ! variable for non linear effects
        ! DC == 1 means calculate the DC component, else opposite.
        integer :: DC, ionvariation
        real(wp) :: dlogxi1, dlogxi2

     end type t_config

    type :: t_arrays
        ! earx: internal energy grid array (0:nex)
        real(wp), allocatable :: earx(:), ear(:), fix(:)
        real(wp), allocatable :: ReGbar(:), ImGbar(:)
        ! The continuum flux, `contx(num_energy_bins, num_lampposts)`.
        real(wp), allocatable :: contx(:,:)

        ! The continuum fluxes for the ring-like corona,
        !
        !     ring_continuums(num_energy_bins, num_azimuthal_points)
        !
        ! The ring-like corona stores a different continuum flux for each point
        ! along the ring. It also uses `contx(:,1)` to store the average, as
        ! that is still used for `xilimits` and various other ionisation-related
        ! computations.
        real(wp), allocatable :: ring_continuums(:,:)

        real(wp), allocatable :: contx_int(:)
        ! TRANSFER FUNCTIONS and Cross spectrum dynamic allocation + variables
        complex(wp), dimension(:,:,:,:,:), allocatable :: ker_W0, ker_W1, ker_W2, ker_W3
        ! ker_W0(nlp,ne,nf,me,xe) Transfer function W0 - linear transfer function
        ! ker_W1(nlp,ne,nf,me,xe) Transfer function W1 - one aspect of photon index variations
        ! ker_W2(nlp,ne,nf,me,xe) Transfer function W2 - other aspect of photon index variations
        ! ker_W3(nlp,ne,nf,me,xe) Transfer function W3 - ionization variations
        real(wp), dimension(:,:,:), allocatable :: ReW0, ImW0, ReW1, ImW1
        real(wp), dimension(:,:,:), allocatable :: ReW2, ImW2, ReW3, ImW3
        real(wp), dimension(:,:), allocatable :: ReSraw, ImSraw, ReSrawa, ImSrawa, ReGrawa, ImGrawa, ReG, ImG
    end type t_arrays

    type(t_config), target, save :: global_config
contains

    subroutine reset_reltrans() bind(C, name="reset_reltrans")
      !The routine reset the check variables, in order to force
      ! a fresh start of the model
      global_config%firstcall = .true.
      call reset_instrument_files()
    end subroutine reset_reltrans

    subroutine reset_instrument_files() bind(C, name="reset_instrument_files")
      ! De-allocate any and all instrument files
      use telematrix
      use telematrix2
      if (allocated(En)) deallocate(En)
      if (allocated(resp)) deallocate(resp)
      if (allocated(ECHN)) deallocate(ECHN)
      if (allocated(NGRP)) deallocate(NGRP)
      if (allocated(FCHAN)) deallocate(FCHAN)
      if (allocated(LCHAN)) deallocate(LCHAN)
      if (allocated(NCHAN)) deallocate(NCHAN)
      if (allocated(bkgcounts)) deallocate(bkgcounts)
      if (allocated(bkgrate)) deallocate(bkgrate)
      if (allocated(En2)) deallocate(En2)
      if (allocated(resp2)) deallocate(resp2)
      if (allocated(ECHN2)) deallocate(ECHN2)
      if (allocated(NGRP2)) deallocate(NGRP2)
      if (allocated(FCHAN2)) deallocate(FCHAN2)
      if (allocated(LCHAN2)) deallocate(LCHAN2)
      if (allocated(NCHAN2)) deallocate(NCHAN2)
      needresp = .true.
      needchans = .true.
      needbkg = .true.
      needresp2 = .true.
      needchans2 = .true.
    end subroutine reset_instrument_files

    ! Unwraps the arguments from a parameter array into `args`.
    subroutine unwrap_arguments(args, nlp, dset, params, cutoff_powerlaw)
        use kerrz, only: krz_KerrMetric_init
        use rtconstants, only: parse_reim
        real(wp), parameter :: pi = acos(-1.0_wp)
        integer, intent(in) :: nlp, dset, cutoff_powerlaw
        real(wp), target, intent(in) :: params(32)
        type(t_model_arguments), intent(out) :: args
        integer :: i
        if (dset .eq. 1) then
           args%Dkpc = params(9)
           args%logxi = 0.0_wp
        else
           args%logxi = params(9)
        end if
        args%h(1) = params(1)
        args%h(2) = params(2)

        ! Set the coronal model:
        if (nlp == -1) then
            args%nlp = 1
            args%ring_like = .true.
            ! Set the heights to zero to catch bugs, since this paramter wont be
            ! used in the ring-like model.
            args%h = 0_wp
            args%ring_r = params(1)
            ! Convert to radians:
            args%ring_angle = params(2) * pi / 180.0_wp
        else
            ! Standard n-many lampposts:
            args%nlp = nlp
        end if

        do i = 1,args%nlp
            args%DelAB(i) = params(27 + (i - 1) * args%nlp)
            args%g(i) = params(28 + (i - 1) * args%nlp)
        end do

        args%a = params(3)
        args%inc = params(4)
        args%muobs = cos(args%inc * pi / 180.0_wp)
        args%rin = params(5)
        args%rout = params(6)
        args%zcos = params(7)
        args%Gamma = params(8)
        args%Afe = params(10)
        args%lognep = params(11)
        args%Cutoff_s = params(12)
        args%Cutoff_obs = params(12)
        args%eta_0 = params(13)
        args%eta = params(14)
        args%beta_p = params(15)
        args%Nh = params(16)
        args%boost = params(17)
        args%qboost = params(18)
        args%Mass = params(19)
        args%honr = params(20)
        args%b1 = params(21)
        args%b2 = params(22)
        args%floHz = params(23)
        args%fhiHz = params(24)
        args%ReIm = parse_reim(int(params(25)))
        args%DelA = params(26)
        args%Anorm = params(31)
        args%resp_matr = int(params(32))
        args%Cp = cutoff_powerlaw
        ! And finally initialise the kerrz metric:
        args%metric = krz_KerrMetric_init(1.0_wp, args%a)
    end subroutine unwrap_arguments

    ! Adjust the model parameters to sane values and set the derived values in
    ! `config`. It performs the following steps:
    ! - Checks `a`, `rin`, `h` are in bounds.
    ! - Sets the inner radius to the ISCO.
    subroutine arguments_check(config, model_args)
        use kerrz, only: krz_KerrMetric_init
        type(t_config), intent(inout) :: config
        type(t_model_arguments), intent(inout) :: model_args
        integer :: i
        real(wp) :: disco

        ! TODO: should this be printing if it modifies the input parameters?
        ! some kind of warning perhaps?
        if (abs(model_args%a) .gt. 0.999_wp) then
            model_args%a = sign(1.0_wp,model_args%a) * 0.999_wp
            ! Recalculate the kerrz metric with the new spin:
            model_args%metric = krz_KerrMetric_init(1.0_wp, model_args%a)
        end if
        config%rmin = disco(model_args%a)
        config%rh = 1.0_wp+sqrt(1.0_wp-model_args%a**2)
        if (model_args%rin .lt. 0.0_wp) then
            model_args%rin = abs(model_args%rin) * config%rmin
        end if
        if (model_args%rin .lt. config%rmin)then
            write(*,*)"Warning! rin<ISCO! Set to ISCO"
            model_args%rin = config%rmin
        end if
        if (.not. model_args%ring_like) then
            do i=1,model_args%nlp
                if (model_args%h(i) .lt. 0.0_wp) then
                    model_args%h(i) = abs(model_args%h(i)) * config%rh
                end if
                if (model_args%h(i) .lt. 1.5_wp*config%rh)then
                    write(*,*)"Warning! h<1.5*rh! Set to 1.5*rh"
                    model_args%h(i) = 1.5_wp * config%rh
                end if
            end do
        end if
    end subroutine arguments_check

    ! Read in environment variables that configure reltrans
    subroutine read_environment_variables(config)
        use env_variables, only: adensity, idum
        use xillver_tables, only: path_tables, xillver, xillverDCp,pathname_xillver, pathname_xillverDCp
        type(t_config), intent(inout) :: config
        integer :: get_env_int
        character (len=200) :: get_env_char
        config%me = get_env_int("MU_ZONES", 1)
        config%xe = get_env_int("ION_ZONES", 20)
        ! verbose:
        ! 0: XSPEC output only
        ! 1: Print quantities to terminal + 0
        ! 2: Model components, radial scalings, impulse responses written to
        ! file + 1
        config%verbose = get_env_int("REV_VERB", 0)
        ! include pivoting reflection
        config%refvar = get_env_int("REF_VAR", 1)
        ! include ionisation changes
        config%ionvar = get_env_int("ION_VAR", 1)

        ! these are set in `env_variables`
        ! seed for simulation
        idum = get_env_int("SEED_SIM", -2851043)
        ! decide between zone A density profile or constant density profile
        adensity = max(min(get_env_int("A_DENSITY", 0), 1), 0)

        ! this is from xillver_tables, sets the paths where the tables are read
        ! from
        path_tables = get_env_char("RELTRANS_TABLES", './')
        write(pathname_xillver, '(A, A, A)') trim(path_tables), '/', trim(xillver)
        write(pathname_xillverDCp, '(A, A, A)') trim(path_tables), '/', trim(xillverDCp)

        write(*,*)"----------------------------------------------------"
        write(*,*)" *** ENVIRONMENT VARIABLES *** "
        write(*,*)
        write(*,*) 'RADIAL ZONES', config%xe
        write(*,*) 'ANGLE ZONES', config%me
        if (adensity .eq. 0.0_wp) then
            write(*,*) 'A_DENSITY:', adensity, 'Density profile is constant'
        else
            write(*,*) 'A_DENSITY:', adensity, 'Density profile is zone A SS73'
        endif
        write(*,*) 'VERBOSE is ', config%verbose
        write(*,*) 'REFVAR is ', config%refvar
        write(*,*) 'IONVAR is ', config%ionvar
        write(*,*)"----------------------------------------------------"

      end subroutine read_environment_variables

    ! Initialise all of the configuration fields that can be derived after
    ! `read_environment_variables` has been called, and allocate the arrays
    ! in `arrays`
    subroutine setup_arrays(config, model_args, arrays)
        use conv_mod, only: nex
        type(t_config), intent(inout) :: config
        type(t_model_arguments), intent(in) :: model_args
        type(t_arrays), intent(inout) :: arrays
        integer :: i

        if (allocated(arrays%earx  )) deallocate(arrays%earx  )
        if (allocated(arrays%ReGbar)) deallocate(arrays%ReGbar)
        if (allocated(arrays%ImGbar)) deallocate(arrays%ImGbar)
        allocate(arrays%earx(0:nex))
        allocate(arrays%ReGbar(nex))
        allocate(arrays%ImGbar(nex))

        if (allocated(arrays%contx    )) deallocate(arrays%contx    )
        if (allocated(arrays%contx_int)) deallocate(arrays%contx_int)
        allocate(arrays%contx(nex,model_args%nlp))
        allocate(arrays%contx_int(model_args%nlp))

        if (model_args%ring_like) then
            if (allocated(arrays%ring_continuums)) then
                deallocate(arrays%ring_continuums)
            end if
            ! TODO: no hard code
            allocate(arrays%ring_continuums(nex,50))
        end if

        config%dloge = log10(config%Emax / config%Emin) / real(nex, wp)

        ! populate the energy array
        do i = 0,nex
           arrays%earx(i) = config%Emin                                        &
               * (config%Emax/config%Emin)**(real(i, wp)/real(nex, wp))
        end do

    end subroutine setup_arrays

    ! Reallocate arrays depending on whether they need to be resized
    subroutine realloc_arrays(config, model_args, arrays, prev_nf, flosave, fhisave)
        use conv_mod, only: nex
        use rtconstants, only: dtol
        type(t_config), intent(in) :: config
        type(t_model_arguments), intent(in) :: model_args
        type(t_arrays), intent(inout) :: arrays
        integer, intent(in) :: prev_nf
        integer :: i
        logical :: needs_allocating
        real(wp) :: fhisave, flosave
        real(wp) :: fhicheck, flocheck

        fhicheck = fhisave /(4.92695275718945e-06_wp * model_args%Mass)
        flocheck = flosave /(4.92695275718945e-06_wp * model_args%Mass)

        if ( abs(1.0_wp - model_args%floHz/flocheck) .gt. dtol ) then
            needs_allocating = .true.
        else if ( abs(1.0_wp - model_args%fhiHz/fhicheck) .gt. dtol ) then
            needs_allocating = .true.
        else if (allocated(arrays%fix)) then
            needs_allocating = prev_nf .ne. config%nf
        else
            needs_allocating = .true.
        endif

        if (needs_allocating) then
            if (allocated(arrays%fix)) deallocate(arrays%fix)
            allocate(arrays%fix(0:config%nf))

            ! populate the frequency array
            do i = 0, config%nf
                arrays%fix(i) = model_args%floHz                               &
                    *(model_args%fhiHz                                         &
                    / model_args%floHz)**(real(i, wp) / real(config%nf, wp))
            end do

            ! reallocate the transfer function arrays
            if (allocated(arrays%ker_W0)) deallocate(arrays%ker_W0)
            allocate(arrays%ker_W0(model_args%nlp,nex,config%nf,config%me,config%xe))

            if (allocated(arrays%ker_W1)) deallocate(arrays%ker_W1)
            allocate(arrays%ker_W1(model_args%nlp,nex,config%nf,config%me,config%xe))

            if (allocated(arrays%ker_W2)) deallocate(arrays%ker_W2)
            allocate(arrays%ker_W2(model_args%nlp,nex,config%nf,config%me,config%xe))

            if (allocated(arrays%ker_W3)) deallocate(arrays%ker_W3)
            allocate(arrays%ker_W3(model_args%nlp,nex,config%nf,config%me,config%xe))

            if (allocated(arrays%ReW0)) deallocate(arrays%ReW0)
            allocate(arrays%ReW0(model_args%nlp,nex,config%nf))

            if (allocated(arrays%ImW0)) deallocate(arrays%ImW0)
            allocate(arrays%ImW0(model_args%nlp,nex,config%nf))

            if (allocated(arrays%ReW1)) deallocate(arrays%ReW1)
            allocate(arrays%ReW1(model_args%nlp,nex,config%nf))

            if (allocated(arrays%ImW1)) deallocate(arrays%ImW1)
            allocate(arrays%ImW1(model_args%nlp,nex,config%nf))

            if (allocated(arrays%ReW2)) deallocate(arrays%ReW2)
            allocate(arrays%ReW2(model_args%nlp,nex,config%nf))

            if (allocated(arrays%ImW2)) deallocate(arrays%ImW2)
            allocate(arrays%ImW2(model_args%nlp,nex,config%nf))

            if (allocated(arrays%ReW3)) deallocate(arrays%ReW3)
            allocate(arrays%ReW3(model_args%nlp,nex,config%nf))

            if (allocated(arrays%ImW3)) deallocate(arrays%ImW3)
            allocate(arrays%ImW3(model_args%nlp,nex,config%nf))

            if (allocated(arrays%ReSraw)) deallocate(arrays%ReSraw)
            allocate(arrays%ReSraw(nex,config%nf))

            if (allocated(arrays%ImSraw)) deallocate(arrays%ImSraw)
            allocate(arrays%ImSraw(nex,config%nf))

            if (allocated(arrays%ReSrawa)) deallocate(arrays%ReSrawa)
            allocate(arrays%ReSrawa(nex,config%nf))

            if (allocated(arrays%ImSrawa)) deallocate(arrays%ImSrawa)
            allocate(arrays%ImSrawa(nex,config%nf))

            if (allocated(arrays%ReGrawa)) deallocate(arrays%ReGrawa)
            allocate(arrays%ReGrawa(nex,config%nf))

            if (allocated(arrays%ImGrawa)) deallocate(arrays%ImGrawa)
            allocate(arrays%ImGrawa(nex,config%nf))

            if (allocated(arrays%ReG)) deallocate(arrays%ReG)
            allocate(arrays%ReG(nex,config%nf))

            if (allocated(arrays%ImG)) deallocate(arrays%ImG)
            allocate(arrays%ImG(nex,config%nf))

            if (model_args%ring_like) then
                if (allocated(arrays%ring_continuums)) then
                    deallocate(arrays%ring_continuums)
                end if
                ! TODO: no hard code
                allocate(arrays%ring_continuums(nex,50))
            end if
        end if
    end subroutine
end module common_types
