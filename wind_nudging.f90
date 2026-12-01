! Wind nudging independent of the temperature relaxation formulation.
! ERA5 pressure levels available in this model are 1000--700 hPa.
module wind_nudging
  implicit none
  private
  public :: era5_wind_alpha, bl_relative_ugvg
contains
  pure real function era5_wind_alpha(z, h_bl, width, dt, tau, p_hpa) result(alpha)
    real, intent(in) :: z, h_bl, width, dt, tau, p_hpa
    real :: alpha_bl, x, smooth

    ! Above 700 hPa we have no supplied reference wind. Do not invent one.
    if (p_hpa < 700.0) then
      alpha = 0.0
      return
    endif

    alpha_bl = 1.0 - exp(-dt / max(tau, tiny(tau)))

    ! Below 1000 hPa coverage, the nearest available 1000 hPa wind
    ! may be used for WEAK nudging only, never as an exact constraint.
    if (p_hpa > 1000.0 .or. z <= h_bl) then
      alpha = alpha_bl
    elseif (z >= h_bl + width) then
      alpha = 1.0
    else
      x = max(0.0, min(1.0, (z - h_bl) / max(width, tiny(width))))
      smooth = x*x*(3.0 - 2.0*x)
      alpha = alpha_bl + (1.0 - alpha_bl)*smooth
    endif
  end function era5_wind_alpha

  ! Shared proxy for geostrophic U/V, sampled at z = Hmax + offset.
  ! Pressure is interpolated from the previous-step, area-mean
  ! column to a common height. ERA5 winds are interpolated in pressure.
  ! status: 0 interpolated, 1 clamped to ERA5 pressure range,
  !         2 fallback 850 hPa (invalid/outside model height),
  !         3 fallback 850 hPa (missing data), -1 no usable wind.
  pure subroutine bl_relative_ugvg(z_ref, z, p_pa, levels_hpa, &
                                  u_era, v_era, ug, vg, p_ref_hpa, status)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real, intent(in) :: z_ref, z(:), p_pa(:), levels_hpa(:)
    real, intent(in) :: u_era(:), v_era(:)
    real, intent(out) :: ug, vg, p_ref_hpa
    integer, intent(out) :: status
    integer :: j, k, n, nl, k850
    real :: frac, p_target, w
    logical :: found

    n = size(z)
    nl = size(levels_hpa)
    ug = 0.
    vg = 0.
    p_ref_hpa = -1.
    status = -1
    if (n < 2 .or. nl < 2) return
    if (size(p_pa) /= n .or. size(u_era) /= nl .or. &
        size(v_era) /= nl) return

    k850 = minloc(abs(levels_hpa - 850.), dim=1)
    ! A valid target can be used even when the 850 hPa fallback is
    ! missing; only the fallback path requires 850 hPa to be valid.
    if (valid_wind(u_era(k850), v_era(k850))) then
      ug = u_era(k850)
      vg = v_era(k850)
      p_ref_hpa = levels_hpa(k850)
      status = 2
    endif

    if (.not. ieee_is_finite(z_ref)) return
    if (z_ref < z(1) .or. z_ref > z(n)) return
    found = .false.
    do j=1,n-1
      if (.not. ieee_is_finite(z(j))) return
      if (.not. ieee_is_finite(z(j+1))) return
      if (.not. ieee_is_finite(p_pa(j))) return
      if (.not. ieee_is_finite(p_pa(j+1))) return
      if (z(j+1) <= z(j) .or. p_pa(j+1) >= p_pa(j)) return
      if (z_ref >= z(j) .and. z_ref <= z(j+1)) then
        frac = (z_ref-z(j))/(z(j+1)-z(j))
        p_target = (p_pa(j)+frac*(p_pa(j+1)-p_pa(j)))/100.
        found = .true.
        exit
      endif
    enddo
    if (.not. found) return

    if (p_target > levels_hpa(1)) then
      k = 1
      status = 1
    elseif (p_target < levels_hpa(nl)) then
      k = nl
      status = 1
    else
      k = 0
      do j=1,nl-1
        if (p_target <= levels_hpa(j) .and. &
            p_target >= levels_hpa(j+1)) then
          k = j
          exit
        endif
      enddo
      if (k == 0) return
      status = 0
    endif

    if (k == nl .or. (k == 1 .and. status == 1)) then
      if (.not. valid_wind(u_era(k), v_era(k))) then
        if (valid_wind(u_era(k850), v_era(k850))) then
          status = 3
        else
          status = -1
        endif
        return
      endif
      ug = u_era(k)
      vg = v_era(k)
      p_ref_hpa = levels_hpa(k)
      return
    endif

    if (.not. valid_wind(u_era(k),v_era(k)) .or. &
        .not. valid_wind(u_era(k+1),v_era(k+1))) then
      if (valid_wind(u_era(k850), v_era(k850))) then
        status = 3
      else
        status = -1
      endif
      return
    endif
    w = (p_target-levels_hpa(k))/ &
        (levels_hpa(k+1)-levels_hpa(k))
    ug = u_era(k) + w*(u_era(k+1)-u_era(k))
    vg = v_era(k) + w*(v_era(k+1)-v_era(k))
    p_ref_hpa = p_target
  contains
    pure logical function valid_wind(u,v)
      real, intent(in) :: u,v
      valid_wind = ieee_is_finite(u) .and. ieee_is_finite(v) &
                   .and. abs(u) < 200. .and. abs(v) < 200.
    end function valid_wind
  end subroutine bl_relative_ugvg
end module wind_nudging
