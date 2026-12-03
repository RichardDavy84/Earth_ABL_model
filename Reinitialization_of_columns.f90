!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!   Routine to reinitialise profiles if one goes from zero concentration to greater than zero
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  subroutine reinitialize_columns(sic_before,sic,ncat,n_atm,nice,tsoil,                     &
          u_col,v_col,t_col,q_col,qi_col,e_col,ep_col,uw_col,vw_col,wt_col,wq_col,wqi_col,    &
          km_col,kh_col,ustar_col,p_col,tld_col,blht_col,rif_blht_col,gflux_col,h0_col,e0_col)

    implicit none

    integer :: ncat_to_change,ncat,n_si_check,n_atm,nice
    
    real :: u_col(n_atm,ncat),v_col(n_atm,ncat),t_col(n_atm,ncat),q_col(n_atm,ncat),      &
            qi_col(n_atm,ncat),e_col(n_atm,ncat),ep_col(n_atm,ncat),uw_col(n_atm,ncat),   &
            vw_col(n_atm,ncat),wt_col(n_atm,ncat),wq_col(n_atm,ncat),wqi_col(n_atm,ncat), &
            km_col(n_atm,ncat),kh_col(n_atm,ncat),p_col(n_atm,ncat),tld_col(n_atm,ncat)

    real :: ustar_col(ncat),blht_col(ncat),rif_blht_col(ncat),sic_before(ncat),sic(ncat), &
           gflux_col(ncat),h0_col(ncat),e0_col(ncat) 

    real :: tsoil(nice,ncat)

    ! Initialise columns if some have gone from 0 conc to >0
    do ncat_to_change = ncat,1,-1
      if ( (sic_before(ncat_to_change).eq.0).and.(sic(ncat_to_change).gt.0) ) then
        ! We have a new column to work with
        if (ncat_to_change.eq.ncat) then !! CASE 1: WE NOW HAVE OPEN WATER.
          do n_si_check = ncat-1,1,-1
              if (sic_before(n_si_check).gt.0) then
                ! give the new open water the same atmosphere as the thinnest non-zero conc sea ice column
                ! surface temperature of open water will already be set 
                u_col(:,ncat_to_change) = u_col(:,n_si_check)
                v_col(:,ncat_to_change) = v_col(:,n_si_check)
                t_col(:,ncat_to_change) = t_col(:,n_si_check)
                q_col(:,ncat_to_change) = q_col(:,n_si_check)
                qi_col(:,ncat_to_change) = qi_col(:,n_si_check)
                e_col(:,ncat_to_change) = e_col(:,n_si_check)
                ep_col(:,ncat_to_change) = ep_col(:,n_si_check)
                uw_col(:,ncat_to_change) = uw_col(:,n_si_check)
                vw_col(:,ncat_to_change) = vw_col(:,n_si_check)
                wt_col(:,ncat_to_change) = wt_col(:,n_si_check)
                wq_col(:,ncat_to_change) = wq_col(:,n_si_check)
                wqi_col(:,ncat_to_change) = wqi_col(:,n_si_check)
                km_col(:,ncat_to_change) = km_col(:,n_si_check)
                kh_col(:,ncat_to_change) = kh_col(:,n_si_check)
                ustar_col(ncat_to_change) = ustar_col(n_si_check)
                p_col(:,ncat_to_change) = p_col(:,n_si_check)
                tld_col(:,ncat_to_change) = tld_col(:,n_si_check)
                blht_col(ncat_to_change) = blht_col(n_si_check)
                rif_blht_col(ncat_to_change) = rif_blht_col(n_si_check)
                gflux_col(ncat_to_change) = gflux_col(n_si_check)
                h0_col(ncat_to_change) = h0_col(n_si_check)
                e0_col(ncat_to_change) = e0_col(n_si_check)
                ! Have not set surface of tsoil as this should be set by t_col soon enough
                exit
              endif
          end do
        elseif (ncat_to_change.eq.1) then ! CASE 2: WE NOW HAVE THICKEST ICE
          do n_si_check = 2,ncat
              if (sic_before(n_si_check).gt.0) then
                  ! give the new thick ice the same atmosphere as the thickest non-zero conc sea ice column
                  u_col(:,ncat_to_change) = u_col(:,n_si_check)
                  v_col(:,ncat_to_change) = v_col(:,n_si_check)
                  t_col(:,ncat_to_change) = t_col(:,n_si_check)
                  q_col(:,ncat_to_change) = q_col(:,n_si_check)
                  qi_col(:,ncat_to_change) = qi_col(:,n_si_check)
                  e_col(:,ncat_to_change) = e_col(:,n_si_check)
                  ep_col(:,ncat_to_change) = ep_col(:,n_si_check)
                  uw_col(:,ncat_to_change) = uw_col(:,n_si_check)
                  vw_col(:,ncat_to_change) = vw_col(:,n_si_check)
                  wt_col(:,ncat_to_change) = wt_col(:,n_si_check)
                  wq_col(:,ncat_to_change) = wq_col(:,n_si_check)
                  wqi_col(:,ncat_to_change) = wqi_col(:,n_si_check)
                  km_col(:,ncat_to_change) = km_col(:,n_si_check)
                  kh_col(:,ncat_to_change) = kh_col(:,n_si_check)
                  ustar_col(ncat_to_change) = ustar_col(n_si_check)
                  p_col(:,ncat_to_change) = p_col(:,n_si_check)
                  tld_col(:,ncat_to_change) = tld_col(:,n_si_check)
                  blht_col(ncat_to_change) = blht_col(n_si_check)
                  rif_blht_col(ncat_to_change) = rif_blht_col(n_si_check)
                  gflux_col(ncat_to_change) = gflux_col(n_si_check)
                  h0_col(ncat_to_change) = h0_col(n_si_check)
                  e0_col(ncat_to_change) = e0_col(n_si_check)

                  ! For ice, we also need to update the temperature profile. Zsoil is handled later.
                  if (n_si_check.eq.ncat) then
                      ! We're needing to use the open water column, so be careful
                      tsoil(1:nice-1,ncat_to_change) = tsoil(1,ncat) ! tbot is always the same in ice, so do not reset
                  else
                      tsoil(:,ncat_to_change) = tsoil(:,n_si_check)
                  endif
                  exit
              endif
          end do
        else
          ! We now have an ice column where we didn't before, in one of the thinner ice categories 
          if (sic_before(ncat).gt.sic(ncat)) then ! CASE 3a: NEW THINNER ICE, AND OPEN WATER INCREASING
              ! Open water has increased - treat as melting case, transfer from thicker ice if exists, so loop from 1
              do n_si_check = 1,ncat
                  if (sic_before(n_si_check).gt.0) then
                      ! give the new ice the same atmosphere as the thickest non-zero conc sea ice column
                      u_col(:,ncat_to_change) = u_col(:,n_si_check)
                      v_col(:,ncat_to_change) = v_col(:,n_si_check)
                      t_col(:,ncat_to_change) = t_col(:,n_si_check)
                      q_col(:,ncat_to_change) = q_col(:,n_si_check)
                      qi_col(:,ncat_to_change) = qi_col(:,n_si_check)
                      e_col(:,ncat_to_change) = e_col(:,n_si_check)
                      ep_col(:,ncat_to_change) = ep_col(:,n_si_check)
                      uw_col(:,ncat_to_change) = uw_col(:,n_si_check)
                      vw_col(:,ncat_to_change) = vw_col(:,n_si_check)
                      wt_col(:,ncat_to_change) = wt_col(:,n_si_check)
                      wq_col(:,ncat_to_change) = wq_col(:,n_si_check)
                      wqi_col(:,ncat_to_change) = wqi_col(:,n_si_check)
                      km_col(:,ncat_to_change) = km_col(:,n_si_check)
                      kh_col(:,ncat_to_change) = kh_col(:,n_si_check)
                      ustar_col(ncat_to_change) = ustar_col(n_si_check)
                      p_col(:,ncat_to_change) = p_col(:,n_si_check)
                      tld_col(:,ncat_to_change) = tld_col(:,n_si_check)
                      blht_col(ncat_to_change) = blht_col(n_si_check)
                      rif_blht_col(ncat_to_change) = rif_blht_col(n_si_check)
                      gflux_col(ncat_to_change) = gflux_col(n_si_check)
                      h0_col(ncat_to_change) = h0_col(n_si_check)
                      e0_col(ncat_to_change) = e0_col(n_si_check)

                      ! For ice, we also need to update the temperature profile. Zsoil is handled later.
                      if (n_si_check.eq.ncat) then
                          ! We're needing to use the open water column, so be careful
                          tsoil(1:nice-1,ncat_to_change) = tsoil(1,ncat) ! tbot is always the same in ice, so do not reset
                      else
                          tsoil(:,ncat_to_change) = tsoil(:,n_si_check)
                      endif

                      exit
                  endif
              end do
          else ! CASE 3b: NEW THINNER ICE, AND OPEN WATER DECREASING
              ! Open water has decreased - treat as freezing case, transfer from thinner ice if exists, so loop from ncat
              do n_si_check = ncat,1,-1
                  if (sic_before(n_si_check).gt.0) then
                      ! give the new ice the same atmosphere as the thinnest non-zero conc sea ice/atm column
                      u_col(:,ncat_to_change) = u_col(:,n_si_check)
                      v_col(:,ncat_to_change) = v_col(:,n_si_check)
                      t_col(:,ncat_to_change) = t_col(:,n_si_check)
                      q_col(:,ncat_to_change) = q_col(:,n_si_check)
                      qi_col(:,ncat_to_change) = qi_col(:,n_si_check)
                      e_col(:,ncat_to_change) = e_col(:,n_si_check)
                      ep_col(:,ncat_to_change) = ep_col(:,n_si_check)
                      uw_col(:,ncat_to_change) = uw_col(:,n_si_check)
                      vw_col(:,ncat_to_change) = vw_col(:,n_si_check)
                      wt_col(:,ncat_to_change) = wt_col(:,n_si_check)
                      wq_col(:,ncat_to_change) = wq_col(:,n_si_check)
                      wqi_col(:,ncat_to_change) = wqi_col(:,n_si_check)
                      km_col(:,ncat_to_change) = km_col(:,n_si_check)
                      kh_col(:,ncat_to_change) = kh_col(:,n_si_check)
                      ustar_col(ncat_to_change) = ustar_col(n_si_check)
                      p_col(:,ncat_to_change) = p_col(:,n_si_check)
                      tld_col(:,ncat_to_change) = tld_col(:,n_si_check)
                      blht_col(ncat_to_change) = blht_col(n_si_check)
                      rif_blht_col(ncat_to_change) = rif_blht_col(n_si_check)
                      gflux_col(ncat_to_change) = gflux_col(n_si_check)
                      h0_col(ncat_to_change) = h0_col(n_si_check)
                      e0_col(ncat_to_change) = e0_col(n_si_check)

                      ! For ice, we also need to update the temperature profile. Zsoil is handled later.
                      if (n_si_check.eq.ncat) then
                          ! We're needing to use the open water column, so be careful
                          tsoil(1:nice-1,ncat_to_change) = tsoil(1,ncat) ! tbot is always the same in ice, so do not reset
                      else
                          tsoil(:,ncat_to_change) = tsoil(:,n_si_check)
                      endif

                      exit
                  endif
              end do
          end if
        endif
      endif
    end do

  return  
  end subroutine reinitialize_columns

