# ERA5 winds above the tallest active ABL: diagnostic implementation

**BL-relative UG/VG extension (December 2026):** This experimental
branch now samples a shared geostrophic-wind *proxy* at Hmax+200 m
instead of using fixed ERA5 850 hPa winds in the momentum solver.
See [Experiment 1](EXPERIMENT1_BL_RELATIVE_UGVG.md) for the new
method, status diagnostics and fixed-forcing validation.


This branch is an experimental change to the Earth_ABL_model. It is intended
for controlled comparisons with Heather's fixed-ERA5 wind runs. It is not a
validated production momentum-forcing scheme.

## Behaviour

For every geographical cell, the model computes a **common nudging BL top**
from the previous timestep's largest valid BL height among **active**
surface categories (SIC > 1e-8). A missing BL-height diagnosis uses a
conservative no-exact-forcing fallback. Upward changes in the diagnosed BL
top are followed immediately; downward changes are smoothed with a
300-second decay time. Inactive ice/open-water tiles cannot determine
the nudging transition. The model still integrates zero-area tiles but
excludes their diagnostics from the shared BL maximum.

**U, V and temperature use identical relaxation timescales and the same
cubic smoothstep transition:** the default e-folding time is 5 hours
inside the highest active BL, decreases smoothly through the transition,
and reaches 90 minutes in the free atmosphere. The scheme blends
*relaxation rates* (inverse timescales); it does not switch suddenly
between discrete model levels. The transition spans at least 200 m and,
where grid resolution allows, at least three vertical model intervals.
The exact exponential relaxation coefficient is calculated separately
for each vertical level and applied to U, V and temperature.

Where ERA5 pressure-level forcing is available (700--1000 hPa), U, V and
T are relaxed with a **finite** 90-minute timescale above the transition,
not overwritten with ERA5 every timestep. The solver's **uppermost U/V
boundary** remains a separate ERA5 Dirichlet condition only when the
model top is above the transition and has ERA5 coverage. Otherwise its
original zero-shear top boundary remains.

Below 1000 hPa coverage the closest 1000 hPa ERA5 wind is used only
for weak nudging, **never** exact wind prescription. Above the 700 hPa
forcing range winds are not nudged at all. The surface boundary (model
level 1) is not nudged. Thus exact matching outside the supplied ERA5
pressure range is **not** claimed.

`nudge_in_bl` and `nudge_above_bl` now control the **same** relaxation
strengths for U, V and temperature (hours, not inverse hours).
`nudge_grad` is retained as a legacy namelist setting but no longer
controls the transition, which is height-based. On covered pressure
levels, wind and temperature coefficients are identical. Below 1000 hPa,
U/V retain the prior weak-nudging extrapolation toward 1000 hPa winds,
whereas temperature is not nudged; neither is nudged above 700 hPa.
Pressure interpolation uses the updated hydrostatic p(z).

## Code

- `wind_nudging.f90`: pure, testable cubic smoothstep and common finite
  relaxation-rate kernel for U, V and temperature.
- `Command_module_for_NeXtSIM.for_20261001`: updated interpolation
  sequence; separate post-solver wind correction; top-boundary flag;
  use the shared Hmax+200 m ERA5 geostrophic-wind **proxy**
  supplied by the driver, and refresh surface roughness.
- `Physics.for`: conditional ERA5 Dirichlet U/V at the model top;
  otherwise original zero-gradient top.
- `ABL.f90`: shared active-tile BL top and conservative filtering;
  area-weighted ERA5 reference diagnostics; per-thread target scratch
  arrays; temporary OpenMP CRITICAL around the column solver to protect
  shared `physics_vars`. This serializes the expensive part of the model.
- `Makefile_olivia_gfortran`: wind_nudging module compiled before
  the integration routine; original `Makefile` symlink is preserved.
- `setup_info.nml`: shared `nudge_in_bl=5.0` and
  `nudge_above_bl=1.5` hours, plus `wind_transition_m=200.0`.
  The obsolete `wind_tau_bl_hours` setting has been removed.
- `tests/test_wind_nudging.f90`: small regression test for blending
  inside, across, and above the BL, and outside ERA5 coverage.

Both original repository symlinks, `Makefile` and
`Command_module_for_NeXtSIM.for`, are preserved, and their targets
are modified instead. `master` is unchanged.

## Tests to run before scientific interpretation

Compile the isolated blending regression test:

```sh
gfortran -Wall -Wextra -fcheck=all \
  wind_nudging.f90 tests/test_wind_nudging.f90 -o /tmp/test_wind
/tmp/test_wind
```

Then rebuild the full project with `make clean && make`, using the
existing cluster libraries. Start with `OMP_NUM_THREADS=1`, fixed ERA5
forcing (`repeat_forcing=-1`), and `nudge_level=0`.

1. Run a single column and 100%-sea-ice category for a short test.
   `do_tiling=1` still integrates zero-area tiles; use `do_tiling=0`
   if exactly one column is desired. `do_si_ics=3` can change SIC
   over time; verify actual concentrations.
2. Plot U and V separately from `Met.nc` against `u_from_ERA`
   and `v_from_ERA`. ERA5 comparison fields are now weighted using
   the same active-tile concentrations as the model mean winds.
3. Plot `blht_nudge` from `SRFV-ALL.nc`, and the height where
   the transition ends. The diagnosed BL height is from the previous
   timestep, updated at the end of the current one.
4. Above the transition, **U, V and T share a 90-minute relaxation**
   on ERA5-covered levels; they are not constrained to match ERA5 to
   roundoff. Quantify each component's departure and recovery time.
   Where the separate solver-top Dirichlet wind boundary is active,
   the uppermost U/V model level should still match ERA5.
5. Below the BL top, compare wind turning, vertical shear, friction
   velocity and surface stress, not just ERA5 mismatch. The ABL is
   supposed to respond independently to its surface.
6. Test convergence and avoid oscillations near the BL top when the
   diagnosed height varies. Compare 200 m and 400 m transition widths,
   and 3 h vs 5 h in-BL weak relaxation.

## Scientific and numerical limitations

- The model now treats ERA5's U/V at Hmax+200 m as a **proxy**
  for geostrophic wind (850 hPa on startup or when necessary).
  Computing pressure-gradient forcing from geopotential remains
  separate future work.
- An invalid BL diagnosis places the transition above the model top,
  leaving the available levels at the weak in-BL relaxation rate.
- If the highest BL reaches the model top, no free-atmospheric
  90-minute relaxation region exists inside the model domain.
- There is no ERA5 reference above 700 hPa; extrapolation is avoided.
- Nudging introduces an external momentum and heat tendency; its
  magnitude should be monitored to assess the physical influence.
  The conditional model-top U/V Dirichlet condition remains distinct
  from the finite relaxation applied below it.
- OpenMP serialization is a temporary correctness safeguard;
  shared module state needs a future per-column refactor for efficient
  multi-threaded production.
- The local stand-alone coefficient test is not a full dynamical model
  validation; cluster compilation and numerical runs are still needed.
