! ERA5 wind and temperature share the same height-dependent relaxation.
! ERA5 pressure levels available in this model are 1000--700 hPa.
module wind_nudging
  implicit none
  private
  public :: era5_wind_alpha, era5_temperature_alpha
  public :: smooth_bl_weight, bl_relative_ugvg
contains
  ! Common, continuously differentiable BL-to-free-atmosphere weight.
  ! 0 below the active BL top, 1 above the transition. Derivative
  ! is zero at both ends, avoiding discrete changes between levels.
  pure real function smooth_bl_weight(z, h_bl, width) result(w)
    real, intent(in) :: z, h_bl, width
    real :: x
    if (z <= h_bl) then
      w = 0.0
    elseif (z >= h_bl + width) then
      w = 1.0
    else
      x = max(0.0, min(1.0, (z-h_bl)/max(width,tiny(width))))
      w = x*x*(3.0-2.0*x)
    endif
  end function smooth_bl_weight

  ! Shared finite-rate cubic relaxation coefficient, used identically
  ! for U, V, and temperature on ERA5-covered levels. Blend the inverse
  ! timescales, not the timescales, and integrate exactly over dt.
  pure real function bl_relaxation_alpha(z,h_bl,width,dt, &
                                        tau_in,tau_above) result(alpha)
    real, intent(in) :: z,h_bl,width,dt,tau_in,tau_above
    real :: w, rate
    w = smooth_bl_weight(z,h_bl,width)
    rate = (1.0-w)/max(tau_in,tiny(tau_in)) + &
           w/max(tau_above,tiny(tau_above))
    alpha = 1.0 - exp(-max(dt,0.0)*rate)
  end function bl_relaxation_alpha

  pure real function era5_temperature_alpha(z,h_bl,width,dt, &
                                            tau_in,tau_above,p_hpa) &
                                            result(alpha)
    real, intent(in) :: z,h_bl,width,dt,tau_in,tau_above,p_hpa
    ! Do not extrapolate ERA5 temperature below 1000 or above 700 hPa.
    if (p_hpa < 700.0 .or. p_hpa > 1000.0) then
      alpha = 0.0
    else
      alpha = bl_relaxation_alpha(z,h_bl,width,dt,tau_in,tau_above)
    endif
  end function era5_temperature_alpha

  pure real function era5_wind_alpha(z,h_bl,width,dt, &
                                     tau_in,tau_above,p_hpa) result(alpha)
    real, intent(in) :: z,h_bl,width,dt,tau_in,tau_above,p_hpa
    if (p_hpa < 700.0) then
      ! No ERA5 wind reference available above the 700 hPa input.
      alpha = 0.0
    elseif (p_hpa > 1000.0) then
      ! Preserve prior below-1000-hPa behaviour: weakly relax to the
      ! nearest 1000 hPa wind, never strongly constrain it.
      alpha = 1.0 - exp(-max(dt,0.0)/max(tau_in,tiny(tau_in)))
    else
      alpha = bl_relaxation_alpha(z,h_bl,width,dt,tau_in,tau_above)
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
