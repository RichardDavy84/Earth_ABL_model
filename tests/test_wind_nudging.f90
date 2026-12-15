program test_wind_nudging
  use wind_nudging, only: era5_wind_alpha,bl_relative_ugvg, &
                           smooth_bl_weight,era5_temperature_alpha, &
                           canonical_tile_fractions,max_active_bl,stress_bl_height, &
                           bl_transition_width,era5_sample,hydrostatic_profile,bulk_ri_height, &
                           tke_height,mean_active_bl,filtered_forcing_height,bl_filter_seconds, &
                           wind_constraint_weight,blend_constraint_row,era5_reference_pressure, &
                           bl_relaxation_rate,default_nudge_in_bl_hours,default_nudge_above_bl_hours, &
                           q2m_tau_seconds,era5_wind_target
  implicit none
  real :: weak, mid, strong, t_weak, t_strong, t_mid, t_step
  real :: zsample
  real :: z(3), p_pa(3), plev(12), uera(12), vera(12)
  real :: ug, vg, p_ref
  integer :: k, status
  real :: frac(3), frac1(1), zt_test(5), uw_test(5), vw_test(5)
  logical :: ok
  real :: rowlo(2),rowdiag(2),rowhi(2),rhs, pref_test(4), sample_wind
  logical :: lowest
  weak = 1.0 - exp(-10.0 / (5.0 * 3600.0))
  strong = 1.0 - exp(-10.0 / (1.5 * 3600.0))
  mid = 1.0 - exp(-10.0 * &
      (0.5 / (5.0 * 3600.0) + 0.5 / (1.5 * 3600.0)))
  call expect(era5_wind_alpha(100.,250.,200.,10., &
              18000.,5400.,975.), weak)
  call expect(era5_wind_alpha(450.,250.,200.,10., &
              18000.,5400.,975.), strong)
  call expect(era5_wind_alpha(350.,250.,200.,10., &
              18000.,5400.,975.), mid)
  ! Preserve weak-only extrapolation near ground for U and V.
  call expect(era5_wind_alpha(450.,250.,200.,10., &
              18000.,5400.,1010.), weak)
  call expect(era5_wind_alpha(450.,250.,200.,10., &
              18000.,5400.,690.), 0.)
  call expect(era5_wind_alpha(1000.,2000.,200.,10., &
              18000.,5400.,850.), weak)
  if (.not. (weak < mid .and. mid < strong)) &
    error stop 'Wind relaxation not increasing smoothly'

  ! U, V and temperature use the EXACT SAME polynomial height weight.
  call expect(smooth_bl_weight(200.,250.,200.),0.)
  call expect(smooth_bl_weight(250.,250.,200.),0.)
  call expect(smooth_bl_weight(350.,250.,200.),0.5)
  call expect(smooth_bl_weight(450.,250.,200.),1.)
  call expect(smooth_bl_weight(500.,250.,200.),1.)
  ! Smoothstep's slope approaches zero at both endpoints.
  if (smooth_bl_weight(250.001,250.,200.) > 1.e-6) &
    error stop 'Non-smooth lower transition endpoint'
  if (1.-smooth_bl_weight(449.999,250.,200.) > 1.e-6) &
    error stop 'Non-smooth upper transition endpoint'

  ! Temperature: in-BL tau=5h, above-BL tau=1.5h, dt=10s.
  t_weak = 1.-exp(-10./(5.*3600.))
  t_strong = 1.-exp(-10./(1.5*3600.))
  t_mid = 1.-exp(-10.*(0.5/(5.*3600.) + 0.5/(1.5*3600.)))
  call expect(era5_temperature_alpha(100.,250.,200.,10., &
            5.*3600.,1.5*3600.,975.),t_weak)
  call expect(era5_temperature_alpha(250.,250.,200.,10., &
            5.*3600.,1.5*3600.,975.),t_weak)
  call expect(era5_temperature_alpha(350.,250.,200.,10., &
            5.*3600.,1.5*3600.,975.),t_mid)
  call expect(era5_temperature_alpha(450.,250.,200.,10., &
            5.*3600.,1.5*3600.,975.),t_strong)
  call expect(era5_temperature_alpha(100.,250.,200.,10., &
            5.*3600.,1.5*3600.,1001.),0.)
  call expect(era5_temperature_alpha(500.,250.,200.,10., &
            5.*3600.,1.5*3600.,690.),0.)
  ! Exact exponential relaxation: two 10s steps equal one 20s step.
  t_step = era5_temperature_alpha(350.,250.,200.,10., &
            5.*3600.,1.5*3600.,975.)
  call expect(1.-(1.-t_step)**2, &
      era5_temperature_alpha(350.,250.,200.,20., &
            5.*3600.,1.5*3600.,975.))
  if (.not.(t_weak < t_mid .and. t_mid < t_strong)) &
      error stop 'Temperature transition not monotonic'
  ! Equal time scales imply exactly equal U, V, and T alpha at
  ! every ERA5-covered model level, including the transition.
  do k=0,40
    zsample=200.+10.*real(k)
    call expect(era5_wind_alpha(zsample,250.,200.,10., &
                18000.,5400.,975.), &
                era5_temperature_alpha(zsample,250.,200.,10., &
                18000.,5400.,975.))
  enddo
  call expect(era5_wind_alpha(350.,250.,200.,10., &
              18000.,5400.,975.),t_mid)

  ! Synthetic pressure profile and winds: U=(1000-p)/10.
  z=[0.,500.,1000.]
  p_pa=[101000.,95000.,89000.]
  plev=[1000.,975.,950.,925.,900.,875.,850.,825., &
        800.,775.,750.,700.]
  do k=1,12
    uera(k)=(1000.-plev(k))/10.
    vera(k)=-uera(k)*0.5
  enddo

  ! BL=50m, offset=200m gives reference at 250m -> 980 hPa.
  call bl_relative_ugvg(250.,z,p_pa,plev,uera,vera, &
                        ug,vg,p_ref,status)
  if (status /= 0) error stop 'Bad interpolated proxy status'
  call expect(p_ref,980.)
  call expect(ug,2.)
  call expect(vg,-1.)

  ! Heights above model top fall back to available ERA5 850 hPa.
  call bl_relative_ugvg(1500.,z,p_pa,plev,uera,vera, &
                        ug,vg,p_ref,status)
  if (status /= 2) error stop 'Missing out-of-column fallback'
  call expect(ug,15.)
  call expect(vg,-7.5)
  call expect(p_ref,850.)

  ! Below 1000 hPa coverage, clamp to 1000, not extrapolate.
  p_pa(1)=102000.
  call bl_relative_ugvg(0.,z,p_pa,plev,uera,vera, &
                        ug,vg,p_ref,status)
  if (status /= 1) error stop 'Bad lower-level clamp status'
  call expect(ug,0.)
  call expect(vg,0.)
  call expect(p_ref,1000.)

  ! A missing bracketing level uses the 850 hPa fallback.
  p_pa(1)=101000.
  uera(2)=-9999.
  call bl_relative_ugvg(250.,z,p_pa,plev,uera,vera, &
                        ug,vg,p_ref,status)
  if (status /= 3) error stop 'Bad missing-value fallback'
  call expect(ug,15.)
  call expect(p_ref,850.)

  ! If even 850 hPa is invalid, signal an error; never return -9999.
  uera(7)=-9999.
  call bl_relative_ugvg(250.,z,p_pa,plev,uera,vera, &
                        ug,vg,p_ref,status)
  if (status /= -1) error stop 'No missing-value fail-fast'

  ! A valid reference bracket still works if only 850 hPa is missing.
  uera(2)=(1000.-plev(2))/10.
  call bl_relative_ugvg(250.,z,p_pa,plev,uera,vera, &
                        ug,vg,p_ref,status)
  if (status /= 0) error stop 'Valid target needs no 850 fallback'
  call expect(ug,2.)
  ! Audit 1.2-1.3: the stored OW fraction is intentionally wrong.
  call canonical_tile_fractions([0.7,0.15,0.],.true.,frac,ok)
  if (.not.ok) error stop 'Valid ice fractions rejected'
  call expect(frac(3),0.15)
  call expect(sum(frac),1.)
  call expect(max_active_bl(frac,[30.,80.,1020.]),1020.)
  call canonical_tile_fractions([1.,0.,1.],.true.,frac,ok)
  if (.not.ok) error stop '100 percent ice rejected'
  call expect(frac(3),0.)
  call expect(max_active_bl(frac,[30.,80.,1020.]),30.)
  call canonical_tile_fractions([0.,0.,0.],.true.,frac,ok)
  if (.not.ok) error stop '100 percent water rejected'
  call expect(frac(3),1.)
  call expect(max_active_bl(frac,[30.,80.,1020.]),1020.)
  call canonical_tile_fractions([0.25],.false.,frac1,ok)
  if (.not.ok) error stop 'Single column rejected'
  call expect(frac1(1),1.)
  call canonical_tile_fractions([0.8,0.4,0.],.true.,frac,ok)
  if (ok) error stop 'Invalid sum of ice fractions accepted'

  ! Audit 1.4-1.5: reference stress 1, threshold 0.05.
  ! Test crossing in the first interval and rotation of stress vector.
  zt_test=[1.,11.,21.,31.,41.]
  uw_test=[1.,0.01,0.,0.,0.]
  vw_test=0.
  call expect(stress_bl_height(zt_test,uw_test,vw_test), &
              1.+10.*(1.-0.05)/(1.-0.01))
  uw_test=[0.,0.1,0.05,0.01,0.]
  vw_test=[1.,0.,0.,0.,0.]
  call expect(stress_bl_height(zt_test,uw_test,vw_test),21.)
  uw_test=1.
  vw_test=0.
  call expect(stress_bl_height(zt_test,uw_test,vw_test),41.)
  uw_test=0.
  call expect(stress_bl_height(zt_test,uw_test,vw_test),0.)
  call expect(bl_transition_width([0.,100.,300.,600.,1000.],100.,200.),1600.)
  call expect(bl_transition_width([0.,100.,300.,600.,1000.],50.,200.),1600.)
  call expect(era5_sample(980.,[1000.,975.],[0.,2.5],-100.,100.),2.)
  call expect(era5_sample(980.,[1000.,975.],[0.,-9999.],-100.,100.),-9999.)
  call hydrostatic_profile(100000.,[0.,100.,200.],[270.,270.,270.],[0.,0.,0.],p_pa)
  if (abs(p_pa(3)-100000.*exp(-9.81*200./(287.*270.)))>2.) error stop "Hydrostatic profile"
  ! Comparison bulk Ri diagnostic: neutral/unstable profiles reach top.
  call expect(bulk_ri_height([0.,10.,110.],[260.,260.,260.], &
              [0.,0.,0.],[0.,1.,4.],[0.,0.,0.]),110.)
  call expect(bulk_ri_height([0.,10.,110.],[260.,260.,259.], &
              [0.,0.,0.],[0.,1.,4.],[0.,0.,0.]),110.)
  ! Linear interpolation of the first critical-Ri crossing.
  call expect(bulk_ri_height([0.,10.,110.],[300.,300.,315.], &
              [0.,0.,0.],[0.,1.,11.],[0.,0.,0.]), &
              10.+100.*0.25/(9.807/300.*15.*100./100.))
  call expect(bulk_ri_height([0.,10.,110.],[260.,-9999.,260.], &
              [0.,0.,0.],[0.,1.,4.],[0.,0.,0.]),-1.)
  ! Regression: smooth constraint at BL top, transition and free air.
  call expect(wind_constraint_weight(1000.,1000.,200.,900.),0.)
  call expect(wind_constraint_weight(1100.,1000.,200.,900.),0.5)
  call expect(wind_constraint_weight(1200.,1000.,200.,900.),1.)
  call expect(wind_constraint_weight(1500.,1000.,200.,699.),0.)
  call expect(wind_constraint_weight(1500.,1000.,200.,1001.),0.)
  ! Momentum row has diffusion and cross-Coriolis coefficients.
  rowlo=[-0.2,0.]; rowdiag=[0.5,-0.001]; rowhi=[-0.2,0.]; rhs=0.4
  call blend_constraint_row(rowlo,rowdiag,rowhi,rhs,1,0.,0.1,3.)
  call expect(rowdiag(2),-0.001)
  call expect(rhs,0.4)
  call blend_constraint_row(rowlo,rowdiag,rowhi,rhs,1,0.5,0.1,3.)
  call expect(rowlo(1),-0.1)
  call expect(rowdiag(1),0.3)
  call expect(rowdiag(2),-0.0005)
  call expect(rhs,0.35)
  call blend_constraint_row(rowlo,rowdiag,rowhi,rhs,1,1.,0.1,3.)
  call expect(sum(abs(rowlo))+sum(abs(rowhi)),0.)
  call expect(rowdiag(2),0.)
  call expect(rhs/rowdiag(1),3.)
  ! Isothermal ERA5 coordinate: exact dry hydrostatic solution.
  call era5_reference_pressure(100000.,[0.,500.,2000.,2200.],[1000.,900.,800.,700.], &
                               [260.,260.,260.,260.],pref_test,ok)
  if (.not.ok) error stop 'ERA5 height mapping failed'
  if (maxval(abs(pref_test-100000.*exp(-9.807*[0.,500.,2000.,2200.]/(287.*260.))))>0.1) &
      error stop 'Incorrect ERA5 pressure-height conversion'
  ! Shared rate helper also accepts non-default namelist times.
  call expect(bl_relaxation_rate(500.,1000.,200.,7200.,900.),1./7200.)
  call expect(bl_relaxation_rate(1100.,1000.,200.,7200.,900.),0.5/7200.+0.5/900.)
  call expect(bl_relaxation_rate(1300.,1000.,200.,7200.,900.),1./900.)
  ! When surface pressure is 990 hPa, 1000 hPa is below ground.
  call era5_wind_target(985.,990.,[1000.,975.,950.],[99.,2.,4.],sample_wind,lowest)
  if (.not.lowest) error stop 'Expected weak lowest-layer fallback'
  call expect(sample_wind,2.)
  call era5_wind_target(960.,990.,[1000.,975.,950.],[99.,2.,4.],sample_wind,lowest)
  if (lowest) error stop 'Unexpected lowest-layer fallback aloft'
  call expect(sample_wind,3.2)
  call era5_wind_target(960.,990.,[1000.,975.,950.],[99.,2.,-9999.],sample_wind,lowest)
  call expect(sample_wind,-9999.)
  ! Surface-connected turbulence: ignore a detached TKE maximum aloft.
  call expect(tke_height([1.,11.,21.,31.,41.],[1.,0.05,0.01,0.8,0.8]),11.)
  ! Numerical TKE floor must be reachable even with tiny surface TKE.
  call expect(tke_height([1.,11.,21.,31.,41.],[1.e-6,1.e-7,1.e-7,1.e-7,1.e-7]),11.)
  call expect(tke_height([1.,11.,21.,31.,41.],[1.e-7,1.e-7,1.e-7,1.e-7,1.e-7]),0.)
  call expect(tke_height([1.,11.,21.,31.,41.],[1.,0.5,0.5,0.5,0.]),41.)
  call expect(tke_height([1.,11.,21.,31.,41.],[1.,-9999.,0.5,0.5,0.]),-1.)
  call expect(mean_active_bl([0.75,0.25,0.],[100.,500.,-9999.]),200.)
  call expect(mean_active_bl([0.75,0.25,0.],[100.,-9999.,200.]),-9999.)
  call expect(max_active_bl([0.75,0.25,0.],[100.,500.,-9999.]),500.)
  ! Check the agreed defaults independently of their implementation.
  call expect(default_nudge_in_bl_hours,1.5)
  call expect(default_nudge_above_bl_hours,0.5)
  call expect(q2m_tau_seconds,18000.)
  call expect(bl_filter_seconds,1800.)
  if (abs(bl_relaxation_rate(500.,1000.,400.,5400.,1800.)-1./5400.)>1.e-9) &
      error stop 'Incorrect in-BL relaxation'
  if (abs(bl_relaxation_rate(1500.,1000.,400.,5400.,1800.)-1./1800.)>1.e-9) &
      error stop 'Incorrect free-air relaxation'
  ! Forcing height is continuous in both directions and respects dt.
  call expect(filtered_forcing_height(100.,1000.,2000.,0.),100.)
  call expect(filtered_forcing_height(100.,1000.,2000.,bl_filter_seconds),1000.-900.*exp(-1.))
  call expect(filtered_forcing_height(1000.,100.,2000.,bl_filter_seconds),100.+900.*exp(-1.))
  call expect(filtered_forcing_height(100.,-1.,2000.,0.),100.)
  call expect(filtered_forcing_height(-1.,100.,2000.,0.),2000.)
  if (abs(filtered_forcing_height(100.,1000.,2000.,10.)- &
          filtered_forcing_height(filtered_forcing_height(100.,1000.,2000.,5.),1000.,2000.,5.))>0.001) &
      error stop 'Forcing height filter timestep mismatch'
  call expect(bl_transition_width([0.,50.,100.,150.,200.],100.,200.),400.)
  call expect(bl_relaxation_rate(1400.,1000.,400.,5400.,1800.),1./1800.)
  call expect(bl_relaxation_rate(1200.,1000.,400.,5400.,1800.),0.5/1800.+0.5/5400.)
  do k=0,40
    zsample=800.+20.*real(k)
    t_step=1.-exp(-10.*bl_relaxation_rate(zsample,1000.,400.,5400.,1800.))
    call expect(era5_wind_alpha(zsample,1000.,400.,10.,5400.,1800.,975.),t_step)
    call expect(era5_temperature_alpha(zsample,1000.,400.,10.,5400.,1800.,975.),t_step)
  enddo
  print *, "PASS: ERA5 relaxation, proxy, tile fraction, BL height and interpolation tests"
contains
  subroutine expect(actual, expected)
    real, intent(in) :: actual, expected
    if (abs(actual-expected) > 2.0e-6) then
      print *, "FAIL actual",actual," expected",expected
      error stop 1
    endif
  end subroutine expect
end program test_wind_nudging
