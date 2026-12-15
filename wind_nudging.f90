! ERA5 U, V and temperature share one geometric transition and relaxation rate.
! ERA5 pressure levels available in this model are 1000--700 hPa.
module wind_nudging
  implicit none
  private
  public :: era5_wind_alpha, era5_temperature_alpha
  public :: smooth_bl_weight, bl_relative_ugvg
  public :: canonical_tile_fractions, max_active_bl, stress_bl_height, mean_active_bl
  public :: era5_sample, hydrostatic_profile, bulk_ri_height, tke_height
  public :: bl_transition_width, wind_constraint_weight, blend_constraint_row
  public :: filtered_forcing_height, bl_filter_seconds
  public :: era5_reference_pressure, bl_relaxation_rate, era5_wind_target
  ! Defaults for the common U/V/temperature namelist times (hours).
  real, parameter, public :: default_nudge_in_bl_hours=1.5, default_nudge_above_bl_hours=0.5
  ! Keep the separate near-surface moisture constraint at its old default.
  real, parameter, public :: q2m_tau_seconds=18000.
  real, parameter :: bl_filter_seconds=1800.
contains
  ! Fixed geometric width for a given model grid, independent of H.
  ! Resolve the transition with at least four intervals on the
  ! coarsest grid. Old 200 m namelists get the new 400 m minimum.
  pure real function bl_transition_width(z,h,minwidth) result(width)
    real,intent(in)::z(:),h,minwidth
    width=max(400.,minwidth)
    if (size(z)>1) width=max(width,4.*maxval(z(2:)-z(:size(z)-1)))
  end function bl_transition_width

  ! Filter forcing height, not raw diagnostic TKE height.
  ! Exact first-order lag, symmetric for growth and decay.
  ! Invalid diagnoses approach the conservative model top.
  pure real function filtered_forcing_height(previous,raw,top,dt) result(h)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real,intent(in)::previous,raw,top,dt
    real::old,target
    old=top
    if (ieee_is_finite(previous)) then
      if (previous>=0.) old=min(top,previous)
    endif
    target=top
    if (ieee_is_finite(raw)) then
      if (raw>=0.) target=min(top,raw)
    endif
    h=target+(old-target)*exp(-max(0.,dt)/bl_filter_seconds)
    h=max(0.,min(top,h))
  end function filtered_forcing_height

  ! Safe linear interpolation on descending pressure levels.
  pure real function era5_sample(p_hpa,levels,values,lo,hi) result(v)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real,intent(in)::p_hpa,levels(:),values(:),lo,hi
    integer :: k,n
    real :: f
    v=-9999.
    n=size(levels)
    if (n<1 .or. size(values)/=n) return
    if (.not.ieee_is_finite(p_hpa)) return
    do k=1,n
      if (abs(p_hpa-levels(k)) <= 1.e-4) then
        if (ieee_is_finite(values(k)) .and. values(k)>=lo .and. values(k)<=hi) v=values(k)
        return
      endif
    enddo
    do k=1,n-1
      if (p_hpa<levels(k) .and. p_hpa>levels(k+1)) then
        if (.not.all(ieee_is_finite(values(k:k+1)))) return
        if (any(values(k:k+1)<lo) .or. any(values(k:k+1)>hi)) return
        f=(p_hpa-levels(k))/(levels(k+1)-levels(k))
        v=(1.-f)*values(k)+f*values(k+1)
        return
      endif
    enddo
  end function era5_sample

  ! Construct the forcing height coordinate from ERA5, not the evolving
  ! model column. Heights are above the ocean surface; without geopotential
  ! this dry hypsometric estimate is the best available approximation.
  ! Ignore below-ground and missing temperature levels. For the lowermost
  ! layer use the lowest valid T, then use layer mean T on log-pressure.
  ! Outside coverage, extend only the coordinate, NEVER the wind targets.
  pure subroutine era5_reference_pressure(ps,z,levels,temp,p,ok)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real,intent(in)::ps,z(:),levels(:),temp(:)
    real,intent(out)::p(:)
    logical,intent(out)::ok
    real::pn(size(levels)+1),zn(size(levels)+1),tn(size(levels)+1)
    real::tv,frac
    integer::k,j,m,last
    ok=.false.
    p=-9999.
    if (size(z)/=size(p) .or. size(levels)/=size(temp)) return
    if (.not.ieee_is_finite(ps) .or. ps<=0.) return
    if (.not.all(ieee_is_finite(z)) .or. any(z<0.)) return
    m=1
    pn(1)=ps
    zn(1)=0.
    tn(1)=-9999.
    do k=1,size(levels)
      if (.not.ieee_is_finite(levels(k))) cycle
      if (.not.ieee_is_finite(temp(k))) cycle
      if (temp(k)<150. .or. temp(k)>350. .or. levels(k)<=0.) cycle
      if (levels(k)*100.>ps) cycle
      if (tn(1)<0.) tn(1)=temp(k)
      if (levels(k)*100.>=pn(m)) cycle
      pn(m+1)=levels(k)*100.
      tn(m+1)=temp(k)
      tv=0.5*(tn(m)+tn(m+1))
      zn(m+1)=zn(m)+287.*tv/9.807*log(pn(m)/pn(m+1))
      m=m+1
    enddo
    if (m<2) return
    do j=1,size(z)
      last=m
      do k=1,m-1
        if (z(j)<=zn(k+1)) then
          last=k
          exit
        endif
      enddo
      if (last<m) then
        frac=(z(j)-zn(last))/(zn(last+1)-zn(last))
        p(j)=pn(last)*exp(frac*log(pn(last+1)/pn(last)))
      else
        p(j)=pn(m)*exp(-9.807*(z(j)-zn(m))/(287.*tn(m)))
      endif
    enddo
    ok=all(ieee_is_finite(p)).and.all(p>0.)
  end subroutine era5_reference_pressure

  ! Never interpolate from a pressure level below the ERA5 surface.
  ! In the uncovered lowest layer use the first above-ground level
  ! as a weak wind target, but never bridge missing data aloft.
  pure subroutine era5_wind_target(p_hpa,ps_hpa,levels,values,target,lowest_layer)
    real,intent(in)::p_hpa,ps_hpa,levels(:),values(:)
    real,intent(out)::target
    logical,intent(out)::lowest_layer
    real::masked(size(values))
    integer::k
    target=-9999.
    lowest_layer=.false.
    if (size(values)/=size(levels)) return
    masked=values
    where(levels>ps_hpa) masked=-9999.
    do k=1,size(levels)
      if (levels(k)>ps_hpa) cycle
      if (p_hpa>levels(k)) then
        lowest_layer=.true.
        target=era5_sample(levels(k),levels,masked,-200.,200.)
      else
        target=era5_sample(p_hpa,levels,masked,-200.,200.)
      endif
      return
    enddo
  end subroutine era5_wind_target

  ! Shared finite relaxation rate in s^-1. Timescales are in seconds.
  ! Target availability and lowest-layer wind fallback are handled
  ! separately in the integrator, not by the geometric rate profile.
  pure real function bl_relaxation_rate(z,h,width,tau_in,tau_above) result(rate)
    real,intent(in)::z,h,width,tau_in,tau_above
    real::weight
    weight=smooth_bl_weight(z,h,width)
    rate=(1.-weight)/max(tau_in,tiny(tau_in))+weight/max(tau_above,tiny(tau_above))
  end function bl_relaxation_rate

  ! Integrate hydrostatic pressure on the geometric height grid.
  pure subroutine hydrostatic_profile(ps,z,t,q,p)
    real,intent(in)::ps,z(:),t(:),q(:)
    real,intent(out)::p(:)
    real :: tv
    integer :: k
    p(1)=ps
    do k=2,size(z)
      tv=0.5*(t(k-1)*(1.+0.608*max(0.,q(k-1)))+t(k)*(1.+0.608*max(0.,q(k))))
      p(k)=p(k-1)*exp(-9.807*(z(k)-z(k-1))/(287.*tv))
    enddo
  end subroutine hydrostatic_profile

  ! Comparison BL diagnostic: first upward crossing of bulk Ri=0.25.
  ! Reference the lowest atmospheric node, not the physical skin.
  ! Use virtual potential temperature and wind-vector differences.
  ! A 0.1 m/s velocity-difference floor avoids singular calm shear.
  ! No crossing means the BL may extend to the model top; invalid
  ! profiles return -1 and trigger conservative weak nudging.
  pure real function bulk_ri_height(z,theta,q,u,v) result(h)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real,intent(in)::z(:),theta(:),q(:),u(:),v(:)
    real,parameter::ri_crit=0.25, shear_floor_sq=0.01
    real :: base,ri,previous,thv
    integer :: k,n
    h=-1.
    n=size(z)
    if (n<3) return
    if (size(theta)/=n .or. size(q)/=n .or. size(u)/=n .or. size(v)/=n) return
    if (.not.all(ieee_is_finite(z(2:n)))) return
    if (.not.all(ieee_is_finite(theta(2:n)))) return
    if (.not.all(ieee_is_finite(q(2:n)))) return
    if (.not.all(ieee_is_finite(u(2:n)))) return
    if (.not.all(ieee_is_finite(v(2:n)))) return
    if (any(z(3:n)<=z(2:n-1))) return
    if (any(theta(2:n)<=0.) .or. any(q(2:n)<0.)) return
    base=theta(2)*(1.+0.608*q(2))
    previous=0.
    do k=3,n
      thv=theta(k)*(1.+0.608*q(k))
      ri=9.807/base*(thv-base)*(z(k)-z(2))/ &
         max(shear_floor_sq,(u(k)-u(2))**2+(v(k)-v(2))**2)
      if (.not.ieee_is_finite(ri)) return
      if (previous<ri_crit .and. ri>=ri_crit) then
        h=z(k-1)+(z(k)-z(k-1))*(ri_crit-previous)/(ri-previous)
        return
      endif
      previous=ri
    enddo
    h=z(n)
  end function bulk_ri_height

  ! Default BL depth: surface-connected TKE, first downward crossing.
  ! Reference TKE at the lowest turbulent (staggered-grid) level.
  ! Use the model TKE floor as a minimum threshold; floor-only
  ! turbulence cannot be interpreted as a resolved mixing layer.
  ! Ignore the extrapolated last stress node. No resolved crossing
  ! means the layer may extend to the top. Invalid profile returns -1.
  pure real function tke_height(z,e) result(h)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real,intent(in)::z(:),e(:)
    real,parameter::tke_floor=1.e-7
    real :: threshold
    integer :: k,n
    h=-1.
    n=size(z)
    if (n<3 .or. size(e)/=n) return
    if (.not.all(ieee_is_finite(z))) return
    if (.not.all(ieee_is_finite(e(1:n-1)))) return
    if (any(z(2:n)<=z(1:n-1)) .or. any(e(1:n-1)<0.)) return
    if (e(1)<=tke_floor) then
      h=0.
      return
    endif
    threshold=max(0.05*e(1),tke_floor)
    do k=2,n-1
      if (e(k-1)>threshold .and. e(k)<=threshold) then
        h=z(k-1)+(z(k)-z(k-1))*(e(k-1)-threshold)/(e(k-1)-e(k))
        return
      endif
    enddo
    h=z(n)
  end function tke_height

  ! Area mean of a diagnostic, using only positive-area tiles.
  ! An invalid active tile invalidates the mean instead of silently
  ! treating a missing depth as zero. Output missing value is -9999.
  pure real function mean_active_bl(fractions,heights) result(h)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real,intent(in)::fractions(:),heights(:)
    real::total
    integer::k
    h=-9999.
    if (size(fractions)/=size(heights)) return
    if (.not.all(ieee_is_finite(fractions)) .or. any(fractions<0.)) return
    total=0.
    do k=1,size(fractions)
      if (fractions(k)<=0.) cycle
      if (.not.ieee_is_finite(heights(k)) .or. heights(k)<0.) return
      total=total+fractions(k)*heights(k)
    enddo
    if (sum(fractions)>0.) h=total/sum(fractions)
  end function mean_active_bl

  ! One canonical set of area weights. The last tiled category is
  ! open water, whose fraction is the residual of the ice fractions.
  ! Reject non-finite or substantially invalid ICE fractions. Correct
  ! only round-off-sized excess ice area; do not silently renormalize
  ! a materially inconsistent set of concentrations.
  pure subroutine canonical_tile_fractions(sic, tiled, fractions, ok)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real, intent(in) :: sic(:)
    logical, intent(in) :: tiled
    real, intent(out) :: fractions(:)
    logical, intent(out) :: ok
    real, parameter :: tol=1.e-6
    real :: ice_sum
    integer :: n
    n=size(sic)
    fractions=0.
    ok=.false.
    if (n < 1 .or. size(fractions) /= n) return
    if (.not. tiled) then
      if (n /= 1) return
      fractions(1)=1.
      ok=.true.
      return
    endif
    if (n < 2) return
    if (.not. all(ieee_is_finite(sic(1:n-1)))) return
    if (any(sic(1:n-1) < -tol) .or. any(sic(1:n-1) > 1.+tol)) return
    fractions(1:n-1)=max(0.,min(1.,sic(1:n-1)))
    ice_sum=sum(fractions(1:n-1))
    if (ice_sum > 1.+tol) return
    if (ice_sum > 1.) then
      fractions(1:n-1)=fractions(1:n-1)/ice_sum
      fractions(n)=0.
    else
      fractions(n)=1.-ice_sum
    endif
    ! Numerical active-area cutoff; transfer tiny fractions to the largest tile.
    ! Retain real small leads (e.g. 0.01 or 0.001 of the grid cell).
    ice_sum=sum(fractions,mask=fractions < 1.e-6)
    where(fractions < 1.e-6) fractions=0.
    fractions(maxloc(fractions,dim=1))=maxval(fractions)+ice_sum
    ok=.true.
  end subroutine canonical_tile_fractions

  ! Preserve the missing-BLH convention (audit 1.6 is separate).
  ! Exclude exactly zero-area categories.
  pure real function max_active_bl(fractions, heights) result(h)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real, intent(in) :: fractions(:), heights(:)
    logical :: active(size(fractions))
    h=-1.
    if (size(fractions) /= size(heights)) return
    active=fractions > 0. .and. heights > 0. .and. ieee_is_finite(heights)
    if (any(fractions > 0. .and. (.not.ieee_is_finite(heights) .or. heights < 0.))) return
    if (any(fractions > 0.)) h=maxval(heights,mask=fractions > 0.)
  end function max_active_bl

  ! First downward crossing of 5% of the reference surface stress.
  ! uw/vw are both kinematic stress components on the same zt grid.
  ! Start at the first stress sample to resolve the lowest interval.
  ! Keep -1 for no crossing; audit 1.6 will distinguish failure types.
  pure real function stress_bl_height(zt,uw,vw) result(h)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real, intent(in) :: zt(:), uw(:), vw(:)
    real :: threshold, previous, current
    integer :: j,n
    h=-1.
    n=size(zt)
    if (n < 3 .or. size(uw) /= n .or. size(vw) /= n) return
    ! Last flux level is an extrapolated/duplicated boundary.
    if (.not. all(ieee_is_finite(zt(1:n-1)))) return
    if (.not. all(ieee_is_finite(uw(1:n-1)))) return
    if (.not. all(ieee_is_finite(vw(1:n-1)))) return
    if (any(zt(2:n-1) <= zt(1:n-2))) return
    previous=hypot(uw(1),vw(1))
    if (previous <= 1.e-12) then
      h=0. ! Calm/vanishing surface stress; separate from invalid profiles.
      return
    endif
    threshold=0.05*previous
    do j=2,n-1
      current=hypot(uw(j),vw(j))
      if (previous > threshold .and. current <= threshold) then
        h=zt(j-1)+(zt(j)-zt(j-1))*(previous-threshold)/(previous-current)
        return
      endif
      previous=current
    enddo
    ! No crossing: boundary layer may extend beyond the resolved domain.
    h=zt(n)
  end function stress_bl_height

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

  ! Smooth weight for the upper boundary row only. Interior momentum
  ! always uses bounded finite relaxation. Outside valid pressure
  ! coverage never constrain.
  pure real function wind_constraint_weight(z,h,width,p_hpa) result(w)
    real,intent(in)::z,h,width,p_hpa
    w=0.
    if (p_hpa<700. .or. p_hpa>1000.) return
    w=smooth_bl_weight(z,h,width)
  end function wind_constraint_weight

  ! Blend a boundary equation with a prescribed value. Do not use
  ! for interior momentum: equivalent relaxation diverges as w->1.
  pure subroutine blend_constraint_row(lo,diag,hi,rhs,component,w,scale,target)
    real,intent(inout)::lo(:),diag(:),hi(:),rhs
    integer,intent(in)::component
    real,intent(in)::w,scale,target
    if (w<=0.) return
    if (w>=1.) then
      lo=0.; diag=0.; hi=0.
      diag(component)=scale
      rhs=scale*target
    else
      lo=(1.-w)*lo
      diag=(1.-w)*diag
      hi=(1.-w)*hi
      diag(component)=diag(component)+w*scale
      rhs=(1.-w)*rhs+w*scale*target
    endif
  end subroutine blend_constraint_row

  ! Shared finite-rate cubic relaxation coefficient, used identically
  ! for U, V, and temperature on ERA5-covered levels. Blend the inverse
  ! timescales, not the timescales, and integrate exactly over dt.
  pure real function bl_relaxation_alpha(z,h_bl,width,dt, &
                                        tau_in,tau_above) result(alpha)
    real, intent(in) :: z,h_bl,width,dt,tau_in,tau_above
    real :: rate
    rate=bl_relaxation_rate(z,h_bl,width,tau_in,tau_above)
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
  ! Pressure is interpolated from the supplied external reference
  ! coordinate. ERA5 winds are interpolated in pressure.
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
