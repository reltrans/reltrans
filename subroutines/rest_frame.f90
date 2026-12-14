!-----------------------------------------------------------------------
subroutine rest_frame(config, model_args, arrays, Gamma, logne, Cutoff, logxi, &
    thetae, photar)
!
!  model_args%Cp : chooses reflection model
!      -1 xillver      1e15 density and powerlaw illumination
!       1 xillverD     high density and powerlaw illumination
!       2 xillverDCp   high density and nthcomp  illumination
!       0 reflionxDCp  reflionx high density and nthcomp  illumination
!
!       The first 2 have the same number of parameters xillpar(6),
!       in the first one Cutoff is a parameter (either energy or temperature)
!       and the density is fixed to 10^15
!       in the second one the density is a parameter and Cutoff is fixed to
!       300 keV
!       The Cp = 2 has one more parameter both Cutoff and density are
!       parameters

!       Last change: Gullo - 2022 Oct

   use iso_c_binding, only: c_char, c_null_char, c_size_t
   use rtconstants, only: wp, REFL_NONE, REFL_XILLVER, REFL_XILLVER_DCP
   use common_types
   use foist_interface, only: foist_TableModel_deinit,                         &
       foist_TableModel_initFile, FOIST_RETCODE_SUCCESS,                       &
       foist_TableModel_interpolate_grid,                                      &
       foist_TableModel_interpolate_grid_log
   use conv_mod, only: nex
   implicit none
   type(t_config), intent(inout) :: config
   type(t_model_arguments), intent(in) :: model_args
   type(t_arrays),          intent(in) :: arrays
   real(wp), intent(in)    :: Gamma, logne, Cutoff, logxi, thetae
   real(wp), intent(out)   :: photar(nex)
   integer, parameter  :: dim = 6, dimCp = 8
   real(wp)            :: xillpar(dim), xillparDCp(dimCp)
   integer :: stat, n
   character (len=50), parameter ::  stem_xillver = 'xillver-a-Ec5_normalised.fits'
   character (len=50), parameter ::  stem_xillverDCp = 'xillverCp_v3.4_normalised.fits'
   character(:), allocatable :: buffer
   character(len=50) :: stem

   !The model is a xillver model
   !Fill parameter arrays
   xillpar(1) = Gamma                !Power law index
   xillpar(2) = model_args%Afe       !Iron abundance
   xillpar(3) = logxi                !ionization par
   xillpar(4) = Cutoff               !Ecut or kTe
   if( model_args%Cp .eq. 1 )then
      xillpar(4) = logne             !logne
   end if
   xillpar(5) = thetae               !emission angle
   xillpar(6) = 0.0_wp               !redshift
   xillparDCp(1) = Gamma             !photon index
   xillparDCp(2) = model_args%Afe    !Afe
   xillparDCp(3) = logxi             !ionization par
   xillparDCp(4) = Cutoff            !kTe
   xillparDCp(5) = logne             !logne
   xillparDCp(6) = thetae            !emission angle
   xillparDCp(7) = 0.0_wp            !redshift

   ! TODO: move this to initialisation. It's a bit silly to do more
   ! initialisation here.
   if (config%reflection_table_type /= model_args%Cp) then
       if (config%reflection_table_type /= REFL_NONE) then
           ! Free any currently allocated resources.
           call foist_TableModel_deinit(config%reflection_table)
       end if

       allocate(character(len=4096) :: buffer)

       select case (model_args%Cp)
            case (REFL_XILLVER)
                stem = stem_xillver
            case (REFL_XILLVER_DCP)
                stem = stem_xillverDCp
            case default
                print *, "reltrans error: unknown reflection type:", model_args%Cp
                stop
        end select

       write(buffer, '(A,A,A)') config%reltrans_tables, '/', stem
       n = len_trim(buffer)
       buffer(n+1:n+1) = c_null_char

       stat = foist_TableModel_initFile(config%reflection_table, buffer(1:n+2))
       if (stat /= FOIST_RETCODE_SUCCESS) then
           print *, "foist error: could not init file: '", buffer(1:n+1), "'"
           stop
       end if

       config%reflection_table_type = model_args%Cp

       deallocate(buffer)
   end if

   ! TODO: is there no nicer way in Fortran do to this with generics?
   select case (config%reflection_table_type)
       case (REFL_XILLVER)
           if (config%use_log_interpolation) then
               stat = foist_TableModel_interpolate_grid_log(                   &
                   config%reflection_table, xillpar, arrays%earx,              &
                   int(nex, kind=c_size_t), photar)
           else
               stat = foist_TableModel_interpolate_grid(                       &
                   config%reflection_table, xillpar, arrays%earx,              &
                   int(nex, kind=c_size_t), photar)
           end if
       case (REFL_XILLVER_DCP)
           if (config%use_log_interpolation) then
               stat = foist_TableModel_interpolate_grid_log(                   &
                   config%reflection_table, xillparDcp, arrays%earx,           &
                   int(nex, kind=c_size_t), photar)
           else
               stat = foist_TableModel_interpolate_grid(                       &
                   config%reflection_table, xillparDcp, arrays%earx,           &
                   int(nex, kind=c_size_t), photar)
           end if
       case default
           print *, "reltrans error: cannot call reflection type:",            &
               config%reflection_table_type
           stop
   end select

   if (stat /= FOIST_RETCODE_SUCCESS) then
       print *, "foist error: failed to interpolate"
       stop
   end if

   return
 end subroutine rest_frame
!-----------------------------------------------------------------------


