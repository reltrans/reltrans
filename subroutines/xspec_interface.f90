module xspec_interface
    use rtconstants, only: wp
    implicit none
    interface
        subroutine c_tbabs(earx, nex, params, Ifl, absorbx, photerx, str)      &
            bind(C, name = "C_tbabs")
            !> The interface around the XSPEC C_tbabs function.
            !> It will call the C_tbabs symbol in the libXSFunctions shared
            !> library.
            use iso_c_binding, only: c_double, c_int, c_char
            integer(c_int), value, intent(in) :: nex, Ifl
            real(c_double), intent(in) :: earx(nex+1)
            real(c_double), intent(in) :: params(1)
            real(c_double), intent(inout) :: absorbx(nex), photerx(nex)
            character(kind = c_char), intent(in) :: str(*)
        end subroutine c_tbabs

        subroutine donthcomp(earx, nex, params, Ifl, absorbx, photerx)
            !> The interface around the XSPEC donthcomp. Note that this is a
            !> single-precision Fortran function and so does not need to be
            !> bound to a C symbol. Call it through `nthcomp` below.
            use rtconstants, only: sp
            integer, intent(in) :: nex, Ifl
            real(sp), intent(in) :: earx(nex+1)
            real(sp), intent(in) :: params(5)
            real(sp), intent(inout) :: absorbx(nex), photerx(nex)
        end subroutine donthcomp
    end interface
contains

    subroutine tbabs(earx, nex, nh, Ifl, absorbx, photerx)
        !> Call the tbabs function from the XSPEC model library.
        real(wp), intent(in) :: earx(0:nex), nh
        real(wp), intent(inout) :: absorbx(nex), photerx(nex)
        integer, intent(in) :: nex, Ifl

        call c_tbabs(earx, nex, [nh], Ifl, absorbx, photerx, "")
    end subroutine tbabs

    subroutine nthcomp(earx, nex, params, Ifl, photarx, photerx)
        !> Call the single-precision XSPEC donthcomp model, converting the
        !> arguments to and from the working precision.
        use rtconstants, only: sp
        integer, intent(in) :: nex, Ifl
        real(wp), intent(in) :: earx(0:nex), params(5)
        real(wp), intent(out) :: photarx(nex), photerx(nex)
        real(sp) :: s_earx(0:nex), s_photarx(nex), s_photerx(nex)

        s_earx = real(earx, sp)
        call donthcomp(s_earx, nex, real(params, sp), Ifl, s_photarx,          &
            s_photerx)
        photarx = real(s_photarx, wp)
        photerx = real(s_photerx, wp)
    end subroutine nthcomp
end module xspec_interface
