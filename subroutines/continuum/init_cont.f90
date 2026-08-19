subroutine init_cont(config, model_args, arrays, Cp_cont, fcons, dset)
!> Sets up the continuum arrays/quantities depending on model parameters/flavour
    use rtconstants, only: wp
    use common_types
    use dyn_gr
    use conv_mod
    use gr_continuum
    use ring_corona, only: ring_calculate_continuum
    implicit none
    type(t_config)         , intent(in)      :: config
    type(t_model_arguments), intent(inout)   :: model_args
    type(t_arrays)         , intent(inout)   :: arrays
    integer                , intent(in)      :: dset
    integer                , intent(out)     :: Cp_cont
    real(wp)       , intent(out)     :: fcons
    
    integer :: m
    real(wp) :: Cutoff_s, Cutoff_obs, Eintegrate
    real(wp) :: lacc, ell13pt6, get_lacc, get_fcons
    
    Cutoff_s   = model_args%Cutoff_s
    Cutoff_obs = model_args%Cutoff_obs

    if (model_args%ring_like) then
       ! TODO: check this for the ring corona. I copied it from the lamppost
       ! case, but I'm not entirely sure what it does.
       arrays%contx_int(1) = 1.0_wp
       fcons = 0.0_wp

       call ring_calculate_continuum(model_args, arrays)

    else if (model_args%nlp .eq. 1) then
       arrays%contx_int(1) = 1.0_wp !note: for a single LP we don't need to account for this factor in the ionisation profile, so it's defaulted to 1

       if( model_args%Cp .ge. 0 ) then
          Cp_cont = 2
          Cutoff_obs = Cutoff_s * gso(1) / (1.0_wp + model_args%zcos)

          call getcont(Cp_cont, arrays%earx, nex, model_args%Gamma,            &
              Cutoff_s, Cutoff_obs, model_args%zcos, arrays%contx(:,1))
          arrays%contx = lens(1) / (1.0_wp + model_args%zcos)**3               &
              * gso(1) * arrays%contx
       else if (model_args%Cp .eq. -1) then
          Cutoff_s = (1.0_wp + model_args%zcos) * Cutoff_obs / gso(1)
          call getcont(model_args%Cp, arrays%earx, nex, model_args%Gamma,      &
              Cutoff_s, Cutoff_obs, model_args%zcos, arrays%contx(:,1))
          arrays%contx = lens(1) / (1.0_wp + model_args%zcos)**2               &
              * (gso(1) / (1.0_wp + model_args%zcos))**model_args%Gamma        &
              * arrays%contx
       endif

       model_args%Cutoff_s   = Cutoff_s
       model_args%Cutoff_obs = Cutoff_obs
       
       if( dset .eq. 1 ) then
          fcons = get_fcons(model_args%h(1), model_args%a, model_args%zcos,    &
              model_args%Gamma, model_args%Dkpc, model_args%Mass,              &
              model_args%Anorm, nex, arrays%earx, arrays%contx, config%dloge)
       else
          fcons = 0.0_wp
       end if
         
       if( config%verbose .gt. 0 )then
          if( dset .eq. 1 )then    
             lacc = get_lacc(model_args%h(1), model_args%a, model_args%zcos,   &
                 model_args%Gamma, model_args%Dkpc, model_args%Mass,           &
                 model_args%Anorm, nex, arrays%earx, arrays%contx,             &
                 config%dloge)
             write(*,*)"Lacc/Ledd=",lacc 
             ell13pt6 = fcons * model_args%Mass * 1.73152e-28_wp
             write(*,*)"13.6eV-13.6keV luminosity of single source=",ell13pt6
          else
             call sourcelum(nex, arrays%earx, arrays%contx,                    &
                 model_args%Mass, gso(1), model_args%Gamma)
          end if
          if( abs(model_args%Cp) .eq. 1 )then
             write(*,*)"Ecut in source restframe (keV)=",Cutoff_s
             write(*,*)"Ecut in observer restframe (keV)=",Cutoff_obs
          else
             write(*,*)"kTe in source restframe (keV)=", Cutoff_s
             write(*,*)"kTe in observer restframe (keV)=", Cutoff_obs
          end if
          write(*,*) 'gso factor ', gso(1)
          write(*,*) 'lensing factor ', lens(1)

       end if
       
    else
       do m=1,model_args%nlp
          !here the observed cutoffs are set from the temperature in the source frame
          Cutoff_obs = Cutoff_s * gso(m) / (1.0_wp + model_args%zcos)
          call getcont(model_args%Cp, arrays%earx, nex, model_args%Gamma,      &
              Cutoff_s, Cutoff_obs, model_args%zcos, arrays%contx(:,m))
          if (m .gt. 1) arrays%contx(:,m) = model_args%eta *                   &
              arrays%contx(:,m)
          !TODO fix this section, calculate luminosities better
          if( config%verbose .gt. 0 )then
             call sourcelum(nex, arrays%earx, arrays%contx(:,m),               &
                 model_args%Mass, gso(m), model_args%Gamma)
             if( abs(model_args%Cp) .eq. 1 )then
                write(*,*)"Ecut observed from source #", m, "is (keV)=" ,Cutoff_obs
             else
                write(*,*)"kTe observed from source #", m, "is (keV)=" ,Cutoff_obs
             end if
          end if
          arrays%contx_int(m) = Eintegrate(config%Emin, config%Emax, nex,      &
              arrays%earx, arrays%contx(:,m), config%dloge)
          arrays%contx(:,m) = lens(m) / (1.0_wp + model_args%zcos)**2          &
              * gso(m) / (1.0_wp + model_args%zcos) * arrays%contx(:,m)
       end do
    end if

end subroutine init_cont
