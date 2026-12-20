! Replaces the uploaded zero-to-positive activation routine.
! Area changes are remapping operations, not atmospheric tendencies.
! The net area losses and gains determine the transfer matrix.
! With no actual category-to-category transfer information, donors
! supply each growing category in proportion to their area losses.
! No constraint to ERA5 or mass/energy-weighted remapping is imposed.
subroutine reinitialize_columns(sic_before,sic,ncat,n_atm,nice,tsoil, &
          u_col,v_col,t_col,q_col,qi_col,e_col,ep_col,uw_col,vw_col,wt_col,wq_col,wqi_col, &
          km_col,kh_col,ustar_col,p_col,tld_col,blht_col,rif_blht_col,gflux_col,h0_col,e0_col, &
          zsoil,dedzs,dzeta,ct_ice,sit,snt,sst)
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer,intent(in)::ncat,n_atm,nice
  real,intent(in)::sic_before(ncat),sic(ncat),ct_ice(ncat),sit(ncat),snt(ncat),sst
  real,intent(inout)::u_col(n_atm,ncat),v_col(n_atm,ncat),t_col(n_atm,ncat),q_col(n_atm,ncat), &
     qi_col(n_atm,ncat),e_col(n_atm,ncat),ep_col(n_atm,ncat),uw_col(n_atm,ncat),vw_col(n_atm,ncat), &
     wt_col(n_atm,ncat),wq_col(n_atm,ncat),wqi_col(n_atm,ncat),km_col(n_atm,ncat),kh_col(n_atm,ncat), &
     p_col(n_atm,ncat),tld_col(n_atm,ncat)
  real,intent(inout)::ustar_col(ncat),blht_col(ncat),rif_blht_col(ncat),gflux_col(ncat),h0_col(ncat),e0_col(ncat)
  real,intent(inout)::tsoil(nice,ncat),zsoil(nice,ncat),dedzs(nice,ncat),dzeta(ncat)
  double precision::gain(ncat),loss(ncat),weights(ncat),total_loss
  real::depth,h,skin,tmelt
  real::old_tsoil(nice,ncat),old_zsoil(nice,ncat),new_profile(nice),newz(nice),newdedzs(nice)
  real::ts,frac,src_depth
  real,parameter::tbot=271.39
  integer::i,j,k,l
  if (abs(sum(sic_before)-1.)>1.e-5 .or. abs(sum(sic)-1.)>1.e-5) &
      error stop 'Column remapping requires normalized fractions'
  if (any(.not.ieee_is_finite(sic_before)) .or. any(.not.ieee_is_finite(sic)) .or. &
      any(sic_before<0.) .or. any(sic<0.)) error stop 'Invalid column remapping fractions'
  gain=max(0.d0,dble(sic)-dble(sic_before))
  loss=max(0.d0,dble(sic_before)-dble(sic))
  total_loss=sum(loss)
  if (abs(sum(gain)-total_loss)>1.d-5) error stop 'Unbalanced category transfer'
  ! Immutable donor columns: growing columns are never used as donors,
  ! and weights are zero for donors with no actual area loss.
  old_tsoil=tsoil
  old_zsoil=zsoil
  do i=1,ncat
    if (sic(i)<=0.) cycle
    weights=0.d0
    if (total_loss>0.d0) weights=loss*(gain(i)/total_loss)
    weights(i)=dble(min(sic_before(i),sic(i)))
    if (gain(i)>0.d0 .and. total_loss>0.d0) then
      weights=weights/sum(weights)
      call remap_profile(u_col,i,weights)
      call remap_profile(v_col,i,weights)
      call remap_profile(t_col,i,weights)
      call remap_profile(q_col,i,weights)
      call remap_profile(qi_col,i,weights)
      call remap_profile(e_col,i,weights)
      call remap_profile(p_col,i,weights)
      ! Closure fields are only initial guesses for the next diagnostic
      ! update. They are not regarded as conserved physical quantities.
      call remap_profile(ep_col,i,weights)
      call remap_profile(uw_col,i,weights)
      call remap_profile(vw_col,i,weights)
      call remap_profile(wt_col,i,weights)
      call remap_profile(wq_col,i,weights)
      call remap_profile(wqi_col,i,weights)
      call remap_profile(km_col,i,weights)
      call remap_profile(kh_col,i,weights)
      call remap_profile(tld_col,i,weights)
      ustar_col(i)=(uw_col(1,i)**2+vw_col(1,i)**2)**.25
      blht_col(i)=-1.
      rif_blht_col(i)=-1.
      gflux_col(i)=0.
      h0_col(i)=0.
      e0_col(i)=0.
    else
      if (sic_before(i)<=0.) error stop 'New tile has no atmospheric donor'
      weights=0.d0
      weights(i)=1.d0
    endif

    h=sit(i)+snt(i)
    if (h<=1.e-8) then
      tsoil(:,i)=sst
      zsoil(:,i)=0.
      dedzs(:,i)=0.
      dzeta(i)=0.
      t_col(1,i)=sst
    else
      tmelt=273.15
      if (snt(i)<=1.e-8) tmelt=273.15-0.055*5.
      ! Rebuild the receiving grid and sample donor temperatures at
      ! physical depths. No copy by array index. For unknown external
      ! ice growth, newly added material tends toward the freezing base.
      if (gain(i)>0.d0 .or. abs(h+old_zsoil(nice,i))>1.e-5) then
        call compute_dzeta(h,ct_ice(i),dzeta(i),nice)
        call subsoilt_dedzs(newdedzs,newz,dzeta(i),ct_ice(i),nice)
        new_profile=0.
        do j=1,ncat
          if (weights(j)<=0.) cycle
          src_depth=max(0.,-old_zsoil(nice,j))
          do k=1,nice
            depth=max(0.,-newz(k))
            if (src_depth<=1.e-8 .or. .not.all(ieee_is_finite(old_tsoil(:,j)))) then
              ! New ice from water: use bounded air temperature at the
              ! skin, and a linear profile toward the seawater freezing base.
              skin=max(200.,min(tmelt,t_col(2,i)))
              ts=skin+(tbot-skin)*min(1.,depth/h)
            elseif (depth>=src_depth) then
              ts=tbot
            else
              ts=old_tsoil(1,j)
              do l=1,nice-1
                if (depth>=-old_zsoil(l,j) .and. depth<=-old_zsoil(l+1,j) &
                    .and. old_zsoil(l,j)>old_zsoil(l+1,j)) then
                  frac=(depth+old_zsoil(l,j))/(old_zsoil(l,j)-old_zsoil(l+1,j))
                  ts=(1.-frac)*old_tsoil(l,j)+frac*old_tsoil(l+1,j)
                  exit
                endif
              enddo
            endif
            new_profile(k)=new_profile(k)+weights(j)*min(ts,tmelt)
          enddo
        enddo
        tsoil(:,i)=new_profile
        tsoil(nice,i)=tbot
        zsoil(:,i)=newz
        dedzs(:,i)=newdedzs
      endif
      tsoil(1,i)=min(tsoil(1,i),tmelt)
      t_col(1,i)=tsoil(1,i)
    endif
    ! Momentum boundary is always physical. Moisture saturation and
    ! all fluxes are recomputed by the atmospheric integration.
    u_col(1,i)=0.
    v_col(1,i)=0.
  enddo
contains
  subroutine remap_profile(x,receiver,w)
    real,intent(inout)::x(n_atm,ncat)
    integer,intent(in)::receiver
    double precision,intent(in)::w(ncat)
    double precision::new_value(n_atm)
    integer::donor,anchor
    ! Accumulate differences about a valid anchor. Identical air profiles
    ! (common ABL) are carried across an area change without roundoff.
    anchor=maxloc(w,dim=1)
    new_value=dble(x(:,anchor))
    do donor=1,ncat
      if (w(donor)<=0.d0) cycle
      if (.not.all(ieee_is_finite(x(:,donor)))) error stop 'Invalid atmospheric donor column'
      new_value=new_value+w(donor)*(dble(x(:,donor))-dble(x(:,anchor)))
    enddo
    x(:,receiver)=real(new_value)
  end subroutine remap_profile
end subroutine reinitialize_columns
