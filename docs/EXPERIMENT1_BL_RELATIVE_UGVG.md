# Experiment 1: constant ERA5 forcing with BL-relative UG/VG

**Branch:** `experiment/bl-relative-ug-vg-20261201`

This branch starts from `experiment/era5-wind-bl-transition-20261125`.
It combines the BL-relative geostrophic-wind proxy with **one common
height-based polynomial relaxation** for U, V and temperature.
All three use 5-hour nudging inside the highest active BL, a smooth
transition, and 90-minute nudging above it where ERA5 forcing exists.
The top wind boundary remains separately prescribed from ERA5 where
applicable.

## Motivation and method

Previously `ug=u_hPa(7)` and `vg=v_hPa(7)` for every column and timestep,
so the momentum solver treated the ERA5 850 hPa wind as geostrophic
at all heights. In this experiment, the two values are computed once
for each geographic grid cell and each timestep:

1. Use the *previous-step, smoothed* tallest diagnosed boundary layer
   among nonzero-area surface categories: `Hmax`.
2. Define `z_ref = Hmax + ug_ref_offset_m` (default **200 m**).
3. Calculate a common pressure profile by area-weighting the
   *previous-step* hydrostatic pressure profiles of active categories.
   This works on the very first timestep when the grid-mean pressure
   array has not yet been initialized.
4. Linearly interpolate that pressure profile to `z_ref` (model metres)
   and then linearly interpolate ERA5 U and V in pressure between the
   existing 1000–700 hPa ERA5 levels.
5. Pass the **same** resulting `ug` and `vg` to every tile in this grid
   cell. They are used in the **existing** momentum equations, where
   the pressure-gradient proxy terms are `-f*vg` and `+f*ug`.

We do **not** remove the large-scale pressure-gradient proxy or Coriolis
terms. U, V and T now share the same finite relaxation timescales and
transition height, while retaining the earlier model-top U/V boundary.

**Initial-step/invalid-BL fallback:** when Hmax is not yet diagnosed,
or the requested reference height exceeds the model vertical grid,
use the previous fixed 850 hPa proxy and record status=2.

**Pressure-range fallback:** if the requested pressure is outside
1000–700 hPa, use the nearest available end pressure, *without
extrapolating*, and record status=1. If a required ERA5 U/V pair is
missing or invalid, revert to 850 hPa (status=3) if available.
If the requested ERA5 U/V pair is valid, it can be used even when
850 hPa is missing. If neither is valid, the run aborts rather
than injecting missing values.

The sampled U/V are **not guaranteed to equal true geostrophic wind**.
They approximate the horizontally driven momentum forcing using a
lower-free-atmosphere ERA5 wind rather than the arbitrary fixed 850 hPa
wind. Future geopotential-gradient forcing remains a separate project.

## Running Experiment 1

```bash
git fetch origin
git switch experiment/bl-relative-ug-vg-20261201
make clean && make
export OMP_NUM_THREADS=1
```

Ensure `setup_info.nml` contains:

```fortran
&forcing_info
  repeat_forcing = -1,
  nudge_level = 0,
  nudge_in_bl = 5.0,          ! U, V, T: 5-hour in-BL relaxation
  nudge_above_bl = 1.5,      ! U, V, T: 90-minute aloft relaxation
  wind_transition_m = 200.0,
  ug_ref_offset_m = 200.0,
  ! retain the other forcing entries already used for Experiment 1
/
```

This is an *illustrative fragment*, **not** a replacement for the full
existing `&forcing_info` namelist. `repeat_forcing=-1` fixes the
ERA5 input fields at their initial timestep, but **UG/VG will still
change** if Hmax changes, since `z_ref` follows the moving BL top.

U and V **no longer snap exactly to ERA5 at every level above the
transition**: like T, they relax toward ERA5 with a finite 90-minute
timescale. The model-top U/V boundary remains exactly prescribed
when that boundary is inside ERA5 coverage and above the transition.
As a controlled comparison, retain identical forcing fields and
physics parameters when testing against the preceding branch.

## New diagnostic fields

`SRFV-ALL.nc` records per-grid-cell values:

- `ug_proxy`, `vg_proxy`: momentum forcing wind proxy (m s-1)
- `ug_ref_z`: requested reference height (m), or -1 before valid BLH
- `ug_ref_p_hpa`: actual pressure level used (hPa)
- `ug_proxy_status`: 0 = valid interpolation; 1 = clamped to endpoint;
  2 = startup/height or pressure-profile fallback to 850 hPa;
  3 = missing-bracket fallback to 850 hPa; -9999 on land

Existing `blht_nudge` is the previous-step common BL top, smoothed to
avoid abrupt decreases. Plot this alongside `ug_ref_z`,
`ug_ref_p_hpa`, `ug_proxy`, `vg_proxy`.

## Requested validation

1. Compile the small pure-module test:
   `gfortran -std=f2008 -Wall -Wextra -fcheck=all wind_nudging.f90 tests/test_wind_nudging.f90 -o /tmp/abl_wind_test && /tmp/abl_wind_test`.
2. Compile the full model on the cluster (using the existing linked
   libraries). Do a one-cell, 100% ice fixed-forcing case first,
   starting with `OMP_NUM_THREADS=1`.
3. Check the first-step proxy is 850 hPa (status 2), and a valid BL
   diagnosis switches to status 0 and a pressure consistent with
   Hmax+200 m.
4. Compare `Met.nc` U and V profiles against `u_from_ERA` and
   `v_from_ERA`, and temperature against its ERA5 reference.
   The three variables now have the **same finite** relaxation
   timescale above the transition; assess residual errors rather
   than expecting exact agreement everywhere. The solver-top U/V
   boundary is still prescribed separately when valid.
5. Plot wind turning, 10–200 m shear, friction velocity and surface
   stress. Compare against the 850 hPa baseline using the **same**
   fixed-forcing inputs, timestep, surface categories and run length.
6. Check for sudden UG/VG changes coincident with changing BL height
   or fallback status; this would reveal sensitivity to vertical shear
   or the moving sampling level.

## Critical limitations

- The baseline branch itself has not yet been validated with a full
  cluster integration, so a successful Fortran unit test is not proof
  the ABL physics or model build is correct.
- Geostrophic flow does not generally equal the ERA5 wind just above
  the BL. Low-level jets and inertial oscillations may make this
  approximation worse than 850 hPa for some cases.
- A changing BL top means `ug,vg` can change even when ERA5 forcing is
  held constant. This is intentional for Version B and must be assessed.
- The temperature and U/V wind-target pressure-coordinate mapping
  remains based on the ABL model's own hydrostatic profile rather than
  ERA5 geopotential height. We are not resolving that separately here.
- The forcing-input status check is conservative: values outside the
  valid range fall back or stop rather than silently extrapolate.
- Existing OpenMP shared state is still serialized around the
  integration call; use one thread for controlled model experiments.
