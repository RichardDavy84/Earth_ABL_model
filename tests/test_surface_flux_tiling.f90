! Standalone regression: actual production closure, atmospheric solver and ice
! conduction; no NetCDF, datetime, ERA5 files or Olivia paths needed.
program test_surface_flux_tiling
  use surface_flux_tiling, only: integrate_surface_mosaic, prescribed_ice_pulse
  use physics_vars, only: ztop,rlb,ct_atmos
  use wind_nudging, only: era5_reference_pressure, filtered_forcing_height, canonical_tile_fractions
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer,parameter :: nj=31,nv=6,ni=15,nc=3
  real,parameter :: p0=101500.,sst=271.39,lat=78., &
       lev(12)=[1000.,975.,950.,925.,900.,875.,850.,825.,800.,775.,750.,700.]
  type state
    real :: u(nj,nc),v(nj,nc),t(nj,nc),q(nj,nc),qi(nj,nc),e(nj,nc),ep(nj,nc)
    real :: uw(nj,nc),vw(nj,nc),wt(nj,nc),wq(nj,nc),wqi(nj,nc),km(nj,nc),kh(nj,nc)
    real :: us(nc),p(nj,nc),tld(nj,nc),bl(nc),ri(nc),tke(nc), &
         h(nc),le(nc),g(nc),lw(nc),sw(nc)
    real :: ur(nj,nc),vr(nj,nc),tr(nj,nc),ru(nj,nc),rv(nj,nc),rt(nj,nc), &
         du(nj,nc),dv(nj,nc),dtemp(nj,nc),wu(nj,nc),wv(nj,nc)
    real :: sit(nc),snt(nc),rough(nc),albedo(nc),emis(nc),ct(nc), &
         soil(ni,nc),zsoil(ni,nc),dedzs(ni,nc),dzeta(nc),area(nc),h_filter
  end type
  type(state) :: same,single,single_matched,hetero,reverse,independent,summer,smallstep,large_step
  type(state) :: pulse_common,pulse_independent
  real :: zm(nj),zt(nj),dedzm(nj),dedzt(nj),p_ref(nj),thpa(12),uhpa(12),vhpa(12)
  real :: airgap,endpoint_error,perm_error,dt_error,ice_before(nc)
  integer :: i,step
  logical :: ok
  real :: target(nc),raw_area(nc),max_remap_error,old_height,phase,area2(2)
  real,external :: fnqs

  ztop=2000.; rlb=80.; ct_atmos=.1
  thpa=[248.,250.,252.,255.,254.,252.,250.,248.,245.,242.,239.,232.]
  uhpa=5.; vhpa=2.
  call initialise(same,.false.,.false.)
  call era5_reference_pressure(p0,zm,lev,thpa,p_ref,ok)
  if (.not.ok) error stop 'ref pressure'
  single=same; single%area=[0.,1.,0.]
  single_matched=single
  same%area=[.25,.5,.25]
  do step=1,360
    call advance(same,10,1,180.,0.)
    call advance(single,10,1,180.,0.)
    call advance(single_matched,10,2,180.,0.)
  enddo
  endpoint_error=maxval(abs(same%t(2:,1)-single%t(2:,2)))
  call check(endpoint_error<0.015,'identical tiles match one active tile, K')
  call check(maxval(abs(same%u(2:,1)-single%u(2:,2)))<0.015,'identical tile winds')
  call check(maxval(abs(same%e(:,1)-single%e(:,2)))<0.015,'identical tile TKE')
  call check(maxval(abs(same%soil(:,1)-single%soil(:,2)))<0.015,'identical tile surface thermodynamics')
  call check(single%h(1)==0..and.single%h(3)==0.,'inactive surface fluxes zero')
  call check(maxval(abs(single%t(:,2)-single_matched%t(:,2)))==0.,'one active tile modes 1/2 match exactly')
  call check(maxval(abs(single%soil(:,2)-single_matched%soil(:,2)))==0.,'one active tile soil matches exactly')
  print *, 'Identical-tile atmospheric max temperature difference (K):',endpoint_error

  call initialise(hetero,.true.,.false.)
  independent=hetero
  reverse=hetero
  call flip(reverse)
  ice_before=hetero%sit
  do step=1,43200 ! five days, fixed inputs
    call advance(hetero,10,1,180.,0.)
    call advance(independent,10,2,180.,0.)
    if (step<=360) call advance(reverse,10,1,180.,0.)
    if (step==360) then
      perm_error=maxval(abs(hetero%t(2:,1)-reverse%t(2:,3)))
      call check(perm_error<.015,'tile permutation invariant')
      print *, 'Permutation atmospheric max difference (K):',perm_error
    endif
    if (mod(step,360)==0) then
      call check(all(ieee_is_finite(hetero%t)).and.all(ieee_is_finite(independent%t)), 'finite winter')
      call check(maxval(abs(hetero%t(2:,1)-hetero%t(2:,3)))==0.,'one common thermal profile')
      call check(maxval(abs(hetero%u(:,1)-hetero%u(:,3)))==0.,'one common wind profile')
      call check(maxval(abs(hetero%e(:,1)-hetero%e(:,3)))==0.,'one common TKE profile')
      call check(maxval(abs(hetero%q(2:,1)-hetero%q(2:,3)))==0.,'one common humidity profile')
      call check(maxval(abs(hetero%p(:,1)-hetero%p(:,3)))==0.,'one common pressure profile')
      call check(all(hetero%t>180.).and.all(hetero%t<310.),'winter temperatures bounded')
      call check(maxval(abs(hetero%g-(hetero%lw+hetero%sw-hetero%h-hetero%le)))<1.e-4, &
           'tile surface energy balance')
    endif
  enddo
  call check(all(hetero%sit==ice_before),'fixed thickness')
  call check(abs(hetero%t(1,1)-hetero%t(1,3))>1.,'independent skin temperatures')
  airgap=maxval(abs(independent%t(2:,1)-independent%t(2:,3)))
  call check(airgap>0.1,'independent columns diverge')
  call check(abs(hetero%h(1)-hetero%h(3))>1.,'tile-specific heat fluxes')
  print *, 'Five-day winter: common skin temperatures (K):',hetero%t(1,:)
  print *, 'Five-day winter: paired independent-column max air temperature contrast (K):',airgap
  print *, 'Five-day winter: common tile sensible heat flux (W/m2):',hetero%h
  print *, 'Five-day winter: common versus independent area mean sensible heat (W/m2):', &
       sum(hetero%area*hetero%h),sum(independent%area*independent%h)

  ! Timestep check of the new common solver over the same six-hour period.
  call initialise(smallstep,.true.,.false.)
  large_step=smallstep
  do i=1,4320
    call advance(smallstep,5,1,180.,0.)
    if (mod(i,2)==0) call advance(large_step,10,1,180.,0.)
  enddo
  dt_error=maxval(abs(smallstep%t(2:,1)-large_step%t(2:,1)))
  call check(dt_error<0.5,'5 versus 10 s temperature sensitivity (<0.5 K)')
  print *, 'Six-hour 5 s versus 10 s max temperature difference (K):',dt_error

  call initialise(summer,.true.,.true.)
  thpa=thpa+19.
  call era5_reference_pressure(p0,zm,lev,thpa,p_ref,ok)
  if (.not.ok) error stop 'summer reference pressure'
  do step=1,8640
    call advance(summer,10,1,300.,150.)
  enddo
  call check(all(ieee_is_finite(summer%t)).and.all(summer%t>180.).and.all(summer%t<330.), &
       'one-day summer finite and bounded')
  print *, 'One-day summer common skin temperatures (K):',summer%t(1,:)
  ! The actual Experiment 3 schedule and remapper, including a previously
  ! inactive water column switching on and returning to zero. Retain the
  ! thin ice fraction. Five days of closed spinup, then opening/closing.
  thpa=thpa-19.
  call era5_reference_pressure(p0,zm,lev,thpa,p_ref,ok)
  call check(ok,'pulse reference pressure')
  call initialise(pulse_common,.true.,.false.)
  target=[.6,.2,.2]
  call prescribed_ice_pulse([.8,.2],5,1200,area2)
  call check(maxval(abs(area2-[.8,.2]))<1.e-6,'two-category pulse plateau')
  call prescribed_ice_pulse([.8,.2],6,1200,area2)
  call check(all(area2==[1.,0.]),'two-category pulse closure')
  call prescribed_ice_pulse(target,0,0,pulse_common%area)
  pulse_independent=pulse_common
  max_remap_error=0.
  do step=1,69120 ! eight days at 10 seconds
    i=(step-1)/8640
    call prescribed_ice_pulse(target,i,(mod(step-1,8640)+1)*10,raw_area)
    call check(abs(sum(raw_area)-1.)<1.e-6.and.all(raw_area>=0.),'pulse normalized')
    call check(raw_area(2)==target(2),'pulse retains thin ice fraction')
    if (step==5*8640+120) call check(abs(raw_area(3)-.2)<1.e-6,'20-minute opening')
    if (step==6*8640+120) call check(raw_area(3)==0.,'20-minute closure')
    old_height=pulse_common%h_filter
    call change_area(pulse_common,raw_area,max_remap_error)
    call change_area(pulse_independent,raw_area,max_remap_error)
    call check(pulse_common%h_filter==old_height,'no activation forcing-height reset')
    if (pulse_common%area(3)>0.) then
      call check(all(pulse_common%t(2:,1)==pulse_common%t(2:,3)),'common air after remap')
      call check(all(pulse_common%u(:,1)==pulse_common%u(:,3)),'common winds after remap')
      call check(all(pulse_common%e(:,1)==pulse_common%e(:,3)),'common TKE after remap')
    endif
    call advance(pulse_common,10,1,180.,0.)
    call advance(pulse_independent,10,2,180.,0.)
    if (mod(step,360)==0) then
      call check(all(ieee_is_finite(pulse_common%t)).and.all(ieee_is_finite(pulse_independent%t)), &
           'finite pulse temperatures')
      call check(all(pulse_common%t>180.).and.all(pulse_independent%t>180.),'bounded pulse temperatures')
      call check(all(ieee_is_finite(pulse_common%e)).and.all(ieee_is_finite(pulse_independent%e)), &
           'finite pulse TKE')
      call check(all(pulse_common%e>=0.).and.all(pulse_independent%e>=0.),'nonnegative pulse TKE')
      call check(all(pulse_common%sit==ice_before).and.all(pulse_independent%sit==ice_before), &
           'prescribed ice thickness unaffected')
      if (pulse_common%area(3)==0.) then
        call check(pulse_common%h(3)==0..and.pulse_independent%h(3)==0.,'inactive heat flux cleared')
      endif
    endif
    call check(abs(pulse_common%h_filter-old_height)<=ztop*(1.-exp(-10./1800.))+1.e-3, &
         'filtered height evolves at expected rate')
  enddo
  call check(pulse_common%area(3)==0..and.pulse_independent%area(3)==0.,'closed at end of pulse')
  print *, 'Eight-day pulse: maximum area-remap temperature error (K):',max_remap_error

  ! Changing atmospheric inputs through a complete diurnal cycle. This
  ! exercises the production numerical operator, not the NetCDF reader.
  do step=1,8640
    phase=sin(2.*acos(-1.)*real(step)/8640.)
    thpa=250.+2.*phase; uhpa=5.+phase; vhpa=2.-phase
    call era5_reference_pressure(p0,zm,lev,thpa,p_ref,ok)
    call check(ok,'varying reference pressure')
    call advance(pulse_common,10,1,180.+10.*phase,0.)
    call advance(pulse_independent,10,2,180.+10.*phase,0.)
  enddo
  call check(all(ieee_is_finite(pulse_common%t)).and.all(ieee_is_finite(pulse_independent%t)), &
       'varying atmospheric inputs finite')
  call change_area(pulse_common,[0.,0.,1.],max_remap_error)
  call change_area(pulse_independent,[0.,0.,1.],max_remap_error)
  call advance(pulse_common,10,1,180.,0.)
  call advance(pulse_independent,10,2,180.,0.)
  call change_area(pulse_common,[1.,0.,0.],max_remap_error)
  call change_area(pulse_independent,[1.,0.,0.],max_remap_error)
  call check(all(ieee_is_finite(pulse_common%soil(:,1))).and.all(ieee_is_finite(pulse_independent%soil(:,1))), &
       'complete water-to-ice activation yields finite soil')
  call advance(pulse_common,10,1,180.,0.)
  call advance(pulse_independent,10,2,180.,0.)
  call check(all(ieee_is_finite(pulse_common%t(:,1))).and.all(ieee_is_finite(pulse_independent%t(:,1))), &
       'complete water-to-ice activation yields finite air')
  print *, 'PASS: production surface mosaic regression'
contains
  subroutine check(condition,message)
    logical,intent(in)::condition
    character(*),intent(in)::message
    if (.not.condition) then
      print *, 'FAIL: ',message
      error stop 1
    endif
  end subroutine

  subroutine initialise(x,mixed,warm)
    type(state),intent(out)::x
    logical,intent(in)::mixed,warm
    real :: t0
    integer :: k,j
    x%us=0.; x%area=[0.75,0.,0.25]; x%sit=[2.,2.,2.]; x%snt=0.
    x%rough=.001; x%albedo=.63; x%emis=.996; x%ct=.001; x%h_filter=ztop
    if (mixed) then
      x%sit=[2.,0.15,0.]; x%rough=[.001,.0005,.0002]
      x%albedo(3)=.07; x%emis(3)=.95; x%area=[.6,.2,.2]
    endif
    t0=248.; if (warm) t0=269.
    do k=1,nc
      call Initialize_NeXtSIM_ABL(5.,2.,lat,x%rough(k),x%ct(k),0.,p0,0.0005,t0, &
           nj,nv,dedzm,dedzt,zm,zt,x%u(:,k),x%v(:,k),x%t(:,k),x%q(:,k),x%qi(:,k), &
           x%e(:,k),x%ep(:,k),x%uw(:,k),x%vw(:,k),x%wt(:,k),x%wq(:,k),x%wqi(:,k), &
           x%km(:,k),x%kh(:,k),x%us(k),x%p(:,k),x%tld(:,k),ni,x%dedzs(:,k), &
           x%soil(:,k),x%zsoil(:,k),x%dzeta(k),x%sit(k)+x%snt(k))
      do j=2,nj
        x%u(j,k)=5.; x%v(j,k)=2.
        x%t(j,k)=t0+min(5.,zm(j)*.01)
        x%q(j,k)=0.7*fnqs(x%p(j,k),x%t(j,k))
      enddo
      if (x%sit(k)==0.) x%soil(1,k)=sst
      x%t(1,k)=x%soil(1,k)
      x%qi(:,k)=0.
    enddo
    x%h=0.; x%le=0.; x%g=0.; x%lw=0.; x%sw=0.
  end subroutine

  subroutine change_area(x,raw,max_error)
    type(state),intent(inout)::x
    real,intent(in)::raw(nc)
    real,intent(inout)::max_error
    real::before(nc),new_area(nc)
    double precision::old_u(nj-1),old_v(nj-1),old_t(nj-1),old_q(nj-1),old_qi(nj-1),old_e(nj)
    logical::valid
    before=x%area
    call canonical_tile_fractions(raw,.true.,new_area,valid)
    call check(valid,'canonical pulse area')
    old_u=matmul(dble(x%u(2:,:)),dble(before)); old_v=matmul(dble(x%v(2:,:)),dble(before))
    old_t=matmul(dble(x%t(2:,:)),dble(before)); old_q=matmul(dble(x%q(2:,:)),dble(before))
    old_qi=matmul(dble(x%qi(2:,:)),dble(before)); old_e=matmul(dble(x%e),dble(before))
    call reinitialize_columns(before,new_area,nc,nj,ni,x%soil, &
         x%u,x%v,x%t,x%q,x%qi,x%e,x%ep,x%uw,x%vw,x%wt,x%wq,x%wqi, &
         x%km,x%kh,x%us,x%p,x%tld,x%bl,x%ri,x%g,x%h,x%le, &
         x%zsoil,x%dedzs,x%dzeta,x%ct,x%sit,x%snt,sst)
    x%area=new_area
    max_error=max(max_error,real(maxval(abs(matmul(dble(x%t(2:,:)),dble(new_area))-old_t))))
    call check(maxval(abs(matmul(dble(x%t(2:,:)),dble(new_area))-old_t))<1.e-4,'conserve area-mean air T')
    call check(maxval(abs(matmul(dble(x%u(2:,:)),dble(new_area))-old_u))<1.e-5,'conserve area-mean U')
    call check(maxval(abs(matmul(dble(x%v(2:,:)),dble(new_area))-old_v))<1.e-5,'conserve area-mean V')
    call check(maxval(abs(matmul(dble(x%q(2:,:)),dble(new_area))-old_q))<1.e-8,'conserve area-mean q')
    call check(maxval(abs(matmul(dble(x%qi(2:,:)),dble(new_area))-old_qi))<1.e-8,'conserve area-mean qi')
    call check(maxval(abs(matmul(dble(x%e),dble(new_area))-old_e))<1.e-6,'conserve area-mean TKE')
    if (new_area(3)>0.) call check(x%t(1,3)==sst,'water skin reset to SST')
    if (new_area(1)>before(1)) call check(abs(x%soil(ni,1)-271.39)<1.e-5,'ice basal T reset')
  end subroutine

  ! Reverse every field that is input to the solver, to test no privileged tile.
  subroutine flip(x)
    type(state),intent(inout)::x
    x%area=x%area(nc:1:-1); x%sit=x%sit(nc:1:-1); x%snt=x%snt(nc:1:-1)
    x%rough=x%rough(nc:1:-1); x%albedo=x%albedo(nc:1:-1); x%emis=x%emis(nc:1:-1)
    x%ct=x%ct(nc:1:-1); x%dzeta=x%dzeta(nc:1:-1)
    x%u=x%u(:,nc:1:-1); x%v=x%v(:,nc:1:-1); x%t=x%t(:,nc:1:-1)
    x%q=x%q(:,nc:1:-1); x%qi=x%qi(:,nc:1:-1); x%e=x%e(:,nc:1:-1)
    x%ep=x%ep(:,nc:1:-1); x%uw=x%uw(:,nc:1:-1); x%vw=x%vw(:,nc:1:-1)
    x%wt=x%wt(:,nc:1:-1); x%wq=x%wq(:,nc:1:-1); x%wqi=x%wqi(:,nc:1:-1)
    x%km=x%km(:,nc:1:-1); x%kh=x%kh(:,nc:1:-1); x%p=x%p(:,nc:1:-1)
    x%tld=x%tld(:,nc:1:-1); x%us=x%us(nc:1:-1)
    x%soil=x%soil(:,nc:1:-1); x%zsoil=x%zsoil(:,nc:1:-1); x%dedzs=x%dedzs(:,nc:1:-1)
  end subroutine

  subroutine advance(x,dt,mode,lw,sw)
    type(state),intent(inout)::x
    integer,intent(in)::dt,mode
    real,intent(in)::lw,sw
    integer::k,l
    real::area(nc),h_used,w_used
    where (x%area<=0.)
      x%g=0.; x%h=0.; x%le=0.; x%lw=0.; x%sw=0.
    endwhere
    do k=1,nc
      if (mode==1) then
        if (k>1) exit
        l=nc; area=x%area
      else
        if (x%area(k)<=0.) cycle
        l=k; area=1.
      endif
      call integrate_surface_mosaic(nj,nv,ni,l-k+1,area(k:l),x%albedo(k:l),x%emis(k:l),x%rough(k:l), &
           thpa,uhpa,vhpa,5.,2.,lw,sw,270.,lat,0.,p0,dt,dedzm,dedzt,zm,zt, &
           x%sit(k:l),x%snt(k:l),sst,x%ct(k:l),x%dedzs(:,k:l),x%soil(:,k:l),x%zsoil(:,k:l),x%dzeta(k:l), &
           x%u(:,k:l),x%v(:,k:l),x%t(:,k:l),x%q(:,k:l),x%qi(:,k:l),x%e(:,k:l),x%ep(:,k:l), &
           x%uw(:,k:l),x%vw(:,k:l),x%wt(:,k:l),x%wq(:,k:l),x%wqi(:,k:l),x%km(:,k:l),x%kh(:,k:l), &
           x%us(k:l),x%p(:,k:l),x%tld(:,k:l),x%bl(k:l),x%ri(k:l),x%h_filter,0,0.5,1.5,400.,p_ref, &
           0.0005,1,x%g(k:l),x%lw(k:l),x%sw(k:l),x%h(k:l),x%le(k:l),x%ur(:,k:l),x%vr(:,k:l), &
           x%tr(:,k:l),x%ru(:,k:l),x%rv(:,k:l),x%rt(:,k:l),x%du(:,k:l),x%dv(:,k:l),x%dtemp(:,k:l), &
           x%wu(:,k:l),x%wv(:,k:l),h_used,w_used,x%tke(k:l))
    enddo
    x%h_filter=filtered_forcing_height(x%h_filter,maxval(x%bl,mask=x%area>0.),zm(nj),real(dt))
  end subroutine
end program
