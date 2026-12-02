program test_wind_nudging
  use wind_nudging, only: era5_wind_alpha,bl_relative_ugvg, &
                           smooth_bl_weight,era5_temperature_alpha
  implicit none
  real :: weak, mid, strong, t_weak, t_strong, t_mid, t_step
  real :: zsample
  real :: z(3), p_pa(3), plev(12), uera(12), vera(12)
  real :: ug, vg, p_ref
  integer :: k, status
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
  print *, "PASS: ERA5 wind coefficient and BL-relative UG/VG tests"
contains
  subroutine expect(actual, expected)
    real, intent(in) :: actual, expected
    if (abs(actual-expected) > 2.0e-6) then
      print *, "FAIL actual",actual," expected",expected
      error stop 1
    endif
  end subroutine expect
end program test_wind_nudging
