! Conventional surface mosaic and matched independent-column control.
! The atmosphere uses the legacy E-l closure and COEFFI/SOLVE; only the
! lower coupling operator is changed. No changes to the legacy routine.
module surface_flux_tiling
  use physics_vars, only: alpha, betag, fc, grav, rl0, ug, vg, vk, zero, ds, &
       betam, betah, gammam, gammah, pr, z0, deta
  use wind_nudging, only: hydrostatic_profile, era5_wind_target, era5_sample, &
       bl_transition_width, smooth_bl_weight, bl_relaxation_rate, q2m_tau_seconds, &
       tke_height, bulk_ri_height
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: integrate_surface_mosaic, prescribed_ice_pulse

  real, parameter :: cp=1010., rgas=287., latent=2.5e6, sbc=5.67e-8, &
       emin=1.e-7, pi=4.*atan(1.)
  real, parameter :: levels(12)=[1000.,975.,950.,925.,900.,875.,850.,825.,800.,775.,750.,700.]
contains

  ! Experiment 3: the supplied fractions describe the open-water plateau.
  ! Days 0--4 closed; day 5 open at 1 percentage point per minute;
  ! day 6 close at the same rate. Use absolute elapsed seconds so the
  ! schedule is independent of cumulative floating-point timestep errors.
  ! The first ice category exchanges area with the last (water) category;
  ! all intermediate ice fractions are held fixed.
  subroutine prescribed_ice_pulse(target,day,seconds_into_day,area)
    real,intent(in)::target(:)
    integer,intent(in)::day,seconds_into_day
    real,intent(out)::area(size(target))
    real::opening,water
    integer::n
    n=size(target)
    if (n<2 .or. any(.not.ieee_is_finite(target)) .or. any(target<0.) .or. &
        abs(sum(target)-1.)>1.e-6) error stop 'Invalid Experiment 3 target fractions'
    if (day<0 .or. seconds_into_day<0 .or. seconds_into_day>86400) &
      error stop 'Invalid Experiment 3 elapsed time'
    opening=0.01*real(seconds_into_day)/60.
    water=0.
    if (day==5) water=min(target(n),opening)
    if (day==6) water=max(0.,target(n)-opening)
    area=target
    area(n)=water
    area(1)=max(0.,1.-sum(target(2:n-1))-water)
  end subroutine prescribed_ice_pulse

  ! All mean variables above z=0 and all TKE levels belong to ONE column.
  ! The tile dimension is retained for surface states and legacy output.
  ! With a one-element tile dimension this is a matched independent solve.
  subroutine integrate_surface_mosaic(nj,nv,ni,ncat,area,albedo,semis,rough, &
       t_hpa,u_hpa,v_hpa,ug_in,vg_in,lw,sw,slon,rlat,ha,p0,dt, &
       dedzm,dedzt,zm,zt,sit,snt,sst,ct_ice,dedzs,tsoil,zsoil,dzeta, &
       u,v,t,q,qi,e,ep,uw,vw,wt,wq,wqi,km,kh,ustar,p,tld,blht,ri_blht, &
       h_bl,nudge_level,nudge_above,nudge_inside,width_min,p_ref,q2m,nudge_q2m, &
       gflux,lw_net,sw_net,h0,e0,u_era,v_era,t_era,rate_u,rate_v,rate_t, &
       du,dv,dtemp,weight_u,weight_v,h_used,width_used,tke_bl)
    integer, intent(in) :: nj,nv,ni,ncat,dt,nudge_level,nudge_q2m
    real, intent(in) :: area(ncat),albedo(ncat),semis(ncat),rough(ncat), &
         t_hpa(12),u_hpa(12),v_hpa(12),ug_in,vg_in,lw,sw,slon,rlat,ha,p0, &
         dedzm(nj),dedzt(nj),zm(nj),zt(nj),sst,ct_ice(ncat),h_bl, &
         nudge_above,nudge_inside,width_min,p_ref(nj),q2m
    real, intent(inout) :: sit(ncat),snt(ncat),dedzs(ni,ncat),tsoil(ni,ncat), &
         zsoil(ni,ncat),dzeta(ncat)
    real, intent(inout) :: u(nj,ncat),v(nj,ncat),t(nj,ncat),q(nj,ncat),qi(nj,ncat), &
         e(nj,ncat),ep(nj,ncat),uw(nj,ncat),vw(nj,ncat),wt(nj,ncat), &
         wq(nj,ncat),wqi(nj,ncat),km(nj,ncat),kh(nj,ncat),ustar(ncat), &
         p(nj,ncat),tld(nj,ncat)
    real, intent(out) :: blht(ncat),ri_blht(ncat),gflux(ncat),lw_net(ncat), &
         sw_net(ncat),h0(ncat),e0(ncat),u_era(nj,ncat),v_era(nj,ncat), &
         t_era(nj,ncat),rate_u(nj,ncat),rate_v(nj,ncat),rate_t(nj,ncat), &
         du(nj,ncat),dv(nj,ncat),dtemp(nj,ncat),weight_u(nj,ncat),weight_v(nj,ncat), &
         h_used,width_used,tke_bl(ncat)

    real :: a(nv,nv),b(nv,nv),c(nv,nv),d(nv),alfa(nj,nv,nv),beta(nj,nv),psi(nj,nv),wa(nv)
    integer :: ipvt(nv),i,j,j2m,anchor,wind_fix_top,temp_fix_top
    real :: uc(nj),vc(nj),tc(nj),qc(nj),qic(nj),ec(nj),epc(nj),pc(nj),theta(nj), &
         uwc(nj),vwc(nj),wtc(nj),wqc(nj),wqic(nj),kmc(nj),khc(nj),tldc(nj), &
         dudz(nj),dvdz(nj),dthdz(nj),rif(nj),rlmo(nj),tl(nj)
    real :: ts(ncat),qs(ncat),kmi(ncat),khi(ncat),tldi(ncat), &
         f_ui(ncat),f_vi(ncat),f_ti(ncat),f_qi(ncat),f_qii(ncat)
    real :: uu(2),vv(2),th(2),qq(2),qqi(2),ee(2),epp(2), &
         uu_w(2),vv_w(2),th_w(2),qq_w(2),qqi_w(2),kkm(2),kkh(2),ttld(2), &
         duz(2),dvz(2),dtz(2),rrif(2),rrlmo(2),ttl(2)
    real :: ur(nj),vr(nj),tr(nj),thr(nj),ru(nj),rv(nj),rt(nj),rq(nj), &
         wu(nj),wv(nj),dnu(nj),dnv(nj),dnt(nj),temp_levels(12)
    real :: ph,rate,weight,tau_in,tau_above,rifc,rough_mean,skin_mean, &
         qskin_mean,km_mean,kh_mean,tdiss_mean,theta_eff,q_eff,rho, &
         sun_decl,sin_elev,depth,ri_depth,km1,dtld1
    logical :: lowest_u,lowest_v
    real, external :: surface_qsat

    if (nv/=6 .or. nj<4 .or. ni<3) error stop 'Invalid surface mosaic grid'
    if (any(.not.ieee_is_finite(area)) .or. any(area<0.) .or. &
         abs(sum(area)-1.)>1.e-5) error stop 'Invalid surface mosaic fractions'

    ! Initialize the shared atmosphere from active tiles. After the first
    ! step all active atmospheric profiles are identical above the skin.
    ! Never multiply an inactive tile's potentially undefined state by zero.
    ! Average differences relative to an active anchor, so an already
    ! common state is carried forward bit-for-bit rather than accumulating
    ! roundoff from repeatedly summing identical air profiles.
    anchor=maxloc(area,dim=1)
    uc=u(:,anchor); vc=v(:,anchor); tc=t(:,anchor); qc=q(:,anchor); qic=qi(:,anchor); ec=e(:,anchor)
    uwc=uw(:,anchor); vwc=vw(:,anchor); wtc=wt(:,anchor); wqc=wq(:,anchor); wqic=wqi(:,anchor)
    ts=0.; qs=0.; rough_mean=0.; skin_mean=0.; qskin_mean=0.
    do i=1,ncat
      if (area(i)<=0.) cycle
      uc=uc+area(i)*(u(:,i)-u(:,anchor)); vc=vc+area(i)*(v(:,i)-v(:,anchor))
      tc=tc+area(i)*(t(:,i)-t(:,anchor)); qc=qc+area(i)*(q(:,i)-q(:,anchor))
      qic=qic+area(i)*(qi(:,i)-qi(:,anchor)); ec=ec+area(i)*(e(:,i)-e(:,anchor))
      uwc=uwc+area(i)*(uw(:,i)-uw(:,anchor)); vwc=vwc+area(i)*(vw(:,i)-vw(:,anchor))
      wtc=wtc+area(i)*(wt(:,i)-wt(:,anchor)); wqc=wqc+area(i)*(wq(:,i)-wq(:,anchor))
      wqic=wqic+area(i)*(wqi(:,i)-wqi(:,anchor))
      if (sit(i)+snt(i)<=0.) then
        ts(i)=sst
      else
        ts(i)=min(tsoil(1,i),273.15)
      endif
      qs(i)=surface_qsat(p0,ts(i),sit(i)+snt(i))
      skin_mean=skin_mean+area(i)*ts(i)
      qskin_mean=qskin_mean+area(i)*qs(i)
      rough_mean=rough_mean+area(i)*rough(i)
    enddo
    uc(1)=0.; vc(1)=0.; tc(1)=skin_mean; qc(1)=qskin_mean; qic(1)=0.
    ec=max(ec,emin)
    call hydrostatic_profile(p0,zm,tc,qc,pc)
    theta=tc*(pc(1)/pc)**(rgas/cp)

    ! Set the same constants as Integrate_NeXtSIM_ABL.
    ds=dt; ug=ug_in; vg=vg_in
    grav=9.807; vk=.4; zero=0.; alpha=.3; rl0=100.
    fc=2.*(2.*pi/86165.)*sin(rlat*pi/180.)
    betam=5.; betah=5.; gammam=16.; gammah=16.; pr=.85
    rifc=1./betam; z0=rough_mean; betag=grav/skin_mean

    ! One interior closure, including the initial estimate of the surface
    ! face. Replace only face 1 by the weighted tile transfer coefficients.
    call sublkf(uc,vc,theta,qc,qic,dudz,dvdz,dthdz,dedzt,zt,ec,epc, &
         khc,kmc,rif,rlmo,tl,tldc,uwc,vwc,wtc,wqc,wqic,rifc,nj,0)

    ! Evaluate the legacy near-surface closure for each tile with the SAME
    ! atmospheric level 2 and SAME TKE. Only the physical skin, roughness
    ! and previous surface fluxes differ. No atmospheric tile is solved.
    kmi=0.; khi=0.; tldi=0.
    f_ui=0.; f_vi=0.; f_ti=0.; f_qi=0.; f_qii=0.
    do i=1,ncat
      if (area(i)<=0.) cycle
      z0=rough(i); betag=grav/ts(i)
      uu=[0.,uc(2)]; vv=[0.,vc(2)]; th=[ts(i),theta(2)]
      qq=[qs(i),qc(2)]; qqi=[0.,qic(2)]; ee=ec(1:2)
      uu_w=uw(1:2,i); vv_w=vw(1:2,i); th_w=wt(1:2,i)
      qq_w=wq(1:2,i); qqi_w=wqi(1:2,i)
      call sublkf(uu,vv,th,qq,qqi,duz,dvz,dtz,dedzt(1:2),zt(1:2),ee,epp, &
           kkh,kkm,rrif,rrlmo,ttl,ttld,uu_w,vv_w,th_w,qq_w,qqi_w,rifc,2,0)
      kmi(i)=kkm(1); khi(i)=kkh(1); tldi(i)=ttld(1)
      f_ui(i)=uu_w(1); f_vi(i)=vv_w(1)
      f_ti(i)=th_w(1); f_qi(i)=qq_w(1); f_qii(i)=qqi_w(1)
    enddo
    km_mean=sum(area*kmi); kh_mean=sum(area*khi)
    if (.not.ieee_is_finite(km_mean) .or. .not.ieee_is_finite(kh_mean) .or. &
         min(km_mean,kh_mean)<=0.) error stop 'Invalid mosaic surface diffusivity'
    ! Implicit sum of flux laws. A single effective Dirichlet row plus the
    ! aggregate diffusivity is algebraically identical to applying
    ! SUM_i a_i K_i (skin_i - x(2)) * dedzt(1)/deta at the lower face,
    ! for ANY subsequently solved x(2). This is not surface-state averaging.
    theta_eff=sum(area*khi*ts)/kh_mean
    q_eff=sum(area*khi*qs)/kh_mean
    tdiss_mean=0.
    do i=1,ncat
      if (area(i)>0.) tdiss_mean=tdiss_mean+area(i)/tldi(i)
    enddo
    dtld1=1./tdiss_mean
    kmc(1)=km_mean; khc(1)=kh_mean; tldc(1)=dtld1
    epc(1)=(alpha*ec(1))**1.5/tldc(1)
    uwc(1)=sum(area*f_ui); vwc(1)=sum(area*f_vi)
    wtc(1)=sum(area*f_ti); wqc(1)=sum(area*f_qi); wqic(1)=sum(area*f_qii)
    theta(1)=theta_eff; qc(1)=q_eff; qic(1)=0.
    z0=rough_mean; betag=grav/skin_mean

    ! Forcing logic mirrors the legacy audit solver: common reference,
    ! same pressure masking, timescales, blend and upper boundary rows.
    h_used=h_bl
    if (h_used<0.) h_used=zm(nj)
    width_used=bl_transition_width(zm,h_used,width_min)
    tau_in=3600.*nudge_inside; tau_above=3600.*nudge_above
    ru=0.; rv=0.; rt=0.; rq=0.; thr=0.; wu=0.; wv=0.
    dnu=0.; dnv=0.; dnt=0.
    temp_levels=t_hpa
    where(levels>p_ref(1)/100.) temp_levels=-9999.
    do j=1,nj
      ph=p_ref(j)/100.
      call era5_wind_target(ph,p_ref(1)/100.,levels,u_hpa,ur(j),lowest_u)
      call era5_wind_target(ph,p_ref(1)/100.,levels,v_hpa,vr(j),lowest_v)
      tr(j)=era5_sample(ph,levels,temp_levels,150.,350.)
      if (j==1) cycle
      if (nudge_level>0) then
        if (levels(minloc(abs(levels-ph),dim=1))/=real(nudge_level)) cycle
      endif
      weight=smooth_bl_weight(zm(j),h_used,width_used)
      rate=bl_relaxation_rate(zm(j),h_used,width_used,tau_in,tau_above)
      if (ur(j)>-9999.) then
        ru(j)=rate
        if (lowest_u) ru(j)=1./tau_in
        if (j==nj.and.nudge_level==0.and..not.lowest_u) wu(j)=weight
      endif
      if (vr(j)>-9999.) then
        rv(j)=rate
        if (lowest_v) rv(j)=1./tau_in
        if (j==nj.and.nudge_level==0.and..not.lowest_v) wv(j)=weight
      endif
      if (tr(j)>0.) then
        rt(j)=rate
        thr(j)=tr(j)*(pc(1)/pc(j))**(rgas/cp)
      endif
    enddo
    if (nudge_q2m==1.and.ieee_is_finite(q2m)) then
      if (q2m>=0..and.q2m<0.05) then
        j2m=1+minloc(abs(zm(2:nj-1)-2.),dim=1)
        rq(j2m)=1./q2m_tau_seconds
      endif
    endif
    wind_fix_top=0; temp_fix_top=0
    if (max(wu(nj),wv(nj))>0.) wind_fix_top=1
    if (nudge_level==0.and.zm(nj)>=h_used+width_used.and.rt(nj)>0.) temp_fix_top=1
    ru(nj)=0.; rv(nj)=0.; rt(nj)=0.
    alfa=0.; beta=0.
    call coeffi(a,alfa,b,beta,c,d,ec,epc,pc,qc,qic,theta,uc,vc,uwc,vwc, &
         dedzm,dedzt,khc,kmc,tldc,wa,ipvt,nj,nv,wind_fix_top,temp_fix_top, &
         ur,vr,thr,ru,rt,rq,q2m,wu,rv,wv)
    ! Exactly ONE full prognostic ABL solve, including one common TKE.
    call solve(psi,alfa,beta,nv,nj)
    if (any(.not.ieee_is_finite(psi))) error stop 'Non-finite mosaic atmospheric solve'

    ! The exact fluxes applied by the implicit diffusion matrix, before
    ! saturation adjustment. Reuse THESE for each surface energy budget.
    ! The same air density is used for all tiles, so area-weighted H and LE
    ! correspond to the imposed kinematic fluxes times common rho*cp/L.
    km1=dedzt(1)/deta
    do i=1,ncat
      if (area(i)<=0.) cycle
      f_ui(i)=-kmi(i)*km1*psi(2,1)
      f_vi(i)=-kmi(i)*km1*psi(2,2)
      f_ti(i)=khi(i)*km1*(ts(i)-psi(2,3))
      f_qi(i)=khi(i)*km1*(qs(i)-psi(2,4))
      f_qii(i)=-khi(i)*km1*psi(2,5)
    enddo
    ! Check all five fluxes against the ACTUAL solved lower matrix row.
    ! Use a round-off tolerance scaled by the underlying terms because
    ! nearly cancelling tile heat fluxes can give a tiny net flux.
    if (abs(sum(area*f_ui)-km_mean*km1*(psi(1,1)-psi(2,1))) > &
         32.*epsilon(1.)*km_mean*km1*max(1.e-6,abs(psi(2,1)))) &
         error stop 'Mosaic U flux does not match atmospheric lower boundary'
    if (abs(sum(area*f_vi)-km_mean*km1*(psi(1,2)-psi(2,2))) > &
         32.*epsilon(1.)*km_mean*km1*max(1.e-6,abs(psi(2,2)))) &
         error stop 'Mosaic V flux does not match atmospheric lower boundary'
    if (abs(sum(area*f_ti)-kh_mean*km1*(psi(1,3)-psi(2,3))) > &
         32.*epsilon(1.)*kh_mean*km1*max(1.,abs(theta_eff),abs(psi(2,3)))) &
         error stop 'Mosaic heat flux does not match atmospheric lower boundary'
    if (abs(sum(area*f_qi)-kh_mean*km1*(psi(1,4)-psi(2,4))) > &
         32.*epsilon(1.)*kh_mean*km1*max(1.e-6,abs(q_eff),abs(psi(2,4)))) &
         error stop 'Mosaic humidity flux does not match atmospheric lower boundary'
    if (abs(sum(area*f_qii)-kh_mean*km1*(psi(1,5)-psi(2,5))) > &
         32.*epsilon(1.)*kh_mean*km1*max(1.e-6,abs(psi(2,5)))) &
         error stop 'Mosaic condensate flux does not match atmospheric lower boundary'

    uc=psi(:,1); vc=psi(:,2); theta=psi(:,3)
    qc=max(0.,psi(:,4)); qic=max(0.,psi(:,5)); ec=max(emin,psi(:,6))
    tc=theta*(pc/pc(1))**(rgas/cp)
    do j=2,nj-1
      if (ru(j)>0.) dnu(j)=ru(j)*(ur(j)-uc(j))
      if (rv(j)>0.) dnv(j)=rv(j)*(vr(j)-vc(j))
      if (rt(j)>0.) dnt(j)=rt(j)*(tr(j)-tc(j))
    enddo
    if (temp_fix_top==1) then
      call swcond(pc,qc,qic,tc,cp,latent,nj-1)
    else
      call swcond(pc,qc,qic,tc,cp,latent,nj)
    endif
    rho=(pc(1)+pc(2))/(rgas*(skin_mean+tc(2)))
    sun_decl=.3979486*sin(slon*pi/180.)
    sin_elev=sqrt(1.-sun_decl**2)*cos(rlat*pi/180.)*cos(ha)+sun_decl*sin(rlat*pi/180.)

    ! Tile-specific radiation and fixed-thickness thermodynamics. Tile area
    ! and any donor-surface inheritance are handled upstream by the driver.
    gflux=0.; lw_net=0.; sw_net=0.; h0=0.; e0=0.
    do i=1,ncat
      if (area(i)<=0.) cycle
      h0(i)=rho*cp*f_ti(i); e0(i)=rho*latent*f_qi(i)
      lw_net(i)=lw-sbc*semis(i)*ts(i)**4
      sw_net(i)=(1.-albedo(i)-.1*(1.-sin_elev))*sw
      gflux(i)=lw_net(i)+sw_net(i)-h0(i)-e0(i)
      if (sit(i)+snt(i)<=0.) then
        tsoil(1,i)=sst
      else
        call soiltdm(dedzs(:,i),tsoil(:,i),zsoil(:,i),dzeta(i),sit(i),snt(i), &
             gflux(i),dt,ni,ct_ice(i),0,sst)
        tsoil(1,i)=max(min(tsoil(1,i),350.),200.)
      endif
      ts(i)=tsoil(1,i)
      qs(i)=surface_qsat(p0,ts(i),sit(i)+snt(i))
    enddo

    ! Common atmospheric diagnostics, using the physical area-mean skin
    ! for pressure and Ri (not the effective matrix boundary). Retain
    ! the fluxes actually applied at face 1, not a post-update estimate.
    tc(1)=sum(area*ts); qc(1)=sum(area*qs); qic(1)=0.
    call hydrostatic_profile(p0,zm,tc,qc,pc)
    theta=tc*(pc(1)/pc)**(rgas/cp)
    betag=grav/tc(1)
    call sublkf(uc,vc,theta,qc,qic,dudz,dvdz,dthdz,dedzt,zt,ec,epc, &
         khc,kmc,rif,rlmo,tl,tldc,uwc,vwc,wtc,wqc,wqic,rifc,nj,0)
    kmc(1)=km_mean; khc(1)=kh_mean; tldc(1)=dtld1
    epc(1)=(alpha*ec(1))**1.5/tldc(1)
    uwc(1)=sum(area*f_ui); vwc(1)=sum(area*f_vi)
    wtc(1)=sum(area*f_ti); wqc(1)=sum(area*f_qi); wqic(1)=sum(area*f_qii)
    depth=min(zm(nj),tke_height(zt,ec))
    ri_depth=bulk_ri_height(zm,theta,qc,uc,vc)

    ! Populate old per-category output layout without any separate air
    ! solves. z=0 remains each physical skin, stress face 1 each tile's
    ! applied flux. Everything above those faces is identical.
    do i=1,ncat
      u(:,i)=uc; v(:,i)=vc; t(:,i)=tc; q(:,i)=qc; qi(:,i)=qic
      e(:,i)=ec; ep(:,i)=epc; p(:,i)=pc; tld(:,i)=tldc
      uw(:,i)=uwc; vw(:,i)=vwc; wt(:,i)=wtc; wq(:,i)=wqc; wqi(:,i)=wqic
      km(:,i)=kmc; kh(:,i)=khc; ustar(i)=0.
      if (area(i)>0.) then
        t(1,i)=ts(i); q(1,i)=qs(i)
        uw(1,i)=f_ui(i); vw(1,i)=f_vi(i); wt(1,i)=f_ti(i)
        wq(1,i)=f_qi(i); wqi(1,i)=f_qii(i)
        km(1,i)=kmi(i); kh(1,i)=khi(i)
        ustar(i)=(f_ui(i)**2+f_vi(i)**2)**.25
      endif
      blht(i)=depth; ri_blht(i)=ri_depth; tke_bl(i)=depth
      u_era(:,i)=ur; v_era(:,i)=vr; t_era(:,i)=tr
      rate_u(:,i)=ru; rate_v(:,i)=rv; rate_t(:,i)=rt
      du(:,i)=dnu; dv(:,i)=dnv; dtemp(:,i)=dnt
      weight_u(:,i)=wu; weight_v(:,i)=wv
    enddo
  end subroutine integrate_surface_mosaic
end module surface_flux_tiling
