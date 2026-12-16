# Experiment 1: conventional surface tiling / common-ABL control

Branch: `experiment/conventional-surface-tiling-20261216`. Based on the
15 December audit commit `c796a90d36fa58f9877636988c7f6571fda8a036`.

## Why this is a different experiment

Periodic merging in the legacy approach solves the full ABL separately
over each surface before averaging the results. That is not conventional
surface tiling, which first combines the surface exchange laws, then
solves a single atmospheric column. The latter is implemented here without
altering the legacy integration routine or its default settings.

The new implementation retains each active tile's albedo, emissivity,
roughness, saturated skin humidity, snow/ice temperatures and energy
balance. All air variables above the skin and all prognostic TKE nodes
are common in the conventional configuration. Radiation in the atmosphere
is unchanged (transparent atmosphere, prescribed incoming radiation).
ERA5 pressure mapping, geostrophic proxy, nudging rates, smoothed BL
height and upper boundary are as in the December audit branch.

## Algorithm (one grid cell, one time step)

1. Initialize the single atmospheric state from the area-weighted active
   profiles; after the first step it is identical across the tile output
   arrays. Use the area-mean physical skin to calculate hydrostatic pressure.
2. Apply the existing E-l closure once in the common atmosphere. For
   each tile evaluate only the first stress level of the same closure
   using the common lowest atmospheric air node and common first-level
   TKE, but the tile's own skin temperature, saturation humidity,
   roughness and previous surface flux. No per-tile atmospheric solve.
3. Aggregate the linear lower-face flux laws. With a_i tile area,
   k_i lagged eddy diffusivity, D=dedzt(1)/deta and x_2 the common
   (implicitly solved) first air-node value,

       F_i = D k_i (x_s,i - x_2)
       F_cell = sum_i a_i F_i
              = D k_eff (x_s,eff - x_2)
       k_eff = sum_i a_i k_i
       x_s,eff = sum_i a_i k_i x_s,i / k_eff

   The existing implicit COEFFI/SOLVE matrix can therefore receive the
   effective boundary state and aggregate diffusivity. Crucially these
   represent the sum of **flux laws**, not an area-averaged skin.
   Momentum uses zero surface velocity, scalar diffusivity is used for
   theta/q/qi. Only one common TKE solution is obtained, with aggregate
   surface momentum and heat exchange, weighted diffusivities, and a
   harmonic first-face dissipation length. For the interior closure use
   area-mean roughness and skin temperature for the existing reduced
   roughness/buoyancy coefficients; these are documented modelling
   choices, not a resolved blending-height or form-drag scheme.
4. Reconstruct the exact applied tile fluxes from the implicit solution
   (before saturation adjustment), then use one common air density for
   the conversion to W m^-2. Each surface gets its own net longwave,
   net shortwave, sensible/latent flux and SOILTDM conduction update.
   No energy or skin-state averaging before these surface solves.
5. Replicate the common air profiles above z=0 into the existing
   per-category output layout. At z=0 retain the actual individual
   surface temperature/humidity; at stress face 1 retain each tile's
   applied flux and diffusivity. Common BL depth, including common
   stress-derived depth, controls the next reference height.

The old solver recalculates surface fluxes after the atmospheric solve,
whereas the new operator uses the same flux in the atmosphere and surface
energy budgets. To separate the architectural effect from that change in
coupling time discretisation, mode 2 runs the *same new operator* on each
tile individually, exactly as mode 1 does with a one-element tile array.
The previous branch's independent-column results remain useful as a
regression comparison but are not the cleanest matched control.

## Heather: run the Experiment 1 pair

Use your existing Olivia compiler/modules and forcing, grid, date,
surface fractions, thicknesses, roughnesses, snow cover, timestep,
and output intervals. Do not substitute the repository's example forcing
or geometry for your actual experiment. Back up your existing namelist
before switching branches if it is locally modified.

```bash
git fetch origin
git switch experiment/conventional-surface-tiling-20261216
make clean && make
# If using the Olivia-specific makefile directly:
# make -f Makefile_olivia_gfortran clean
# make -f Makefile_olivia_gfortran
export OMP_NUM_THREADS=1
```

For both NEW runs retain `do_tiling=1`, `merge_seconds=-1` and your
current `n_surf_cat` in `&merge_info`, and add ONE key:

```fortran
surface_tiling_mode = 1, ! CONVENTIONAL_TILING: one common ABL
```

For the matched independent experiment change only this key:
```fortran
surface_tiling_mode = 2, ! MATCHED_INDEPENDENT: one ABL per active tile
```

Mode 0 (default; or omit the new key) is the previous code path.
It respects legacy merge_seconds. Neither new mode periodically merges.

Required for the new modes: `do_si_coupling=-1` (fixed geometry;
soil temperatures still evolve), `do_si_ics=1` (constant prescribed
geometry) or 2 (fixed geometry initialised from file). Changing areas,
legacy interactive melt and alternative ice thermodynamic modes are not
supported by the new modes; the executable explicitly rejects them.
Experiment 3 should continue using the existing mode 0 until extended.

Retain the same forcing settings in both runs:
```fortran
repeat_forcing = -1,
nudge_in_bl = 1.5,
nudge_above_bl = 0.5,
wind_transition_m = 400.0,
ug_ref_offset_m = 200.0,
```
Run separate directories to avoid overwriting NetCDF outputs. The program
prints the configuration on startup. For the first pair choose the actual
winter thick_200cm case, then the summer case and other Experiment 1
cases. For completeness keep one legacy mode-0 run with the same namelist
and compare it to mode 2. If only one surface is present, the new modes
must agree; choose a multi-surface case to test the hypothesis.

## Checks and diagnostics

- At z>0 the active Met_SI category air profiles must be identical in
  mode 1, and their profiles may differ in mode 2. Skin temperatures
  (z=0) and applied first-face fluxes are still tile-specific in mode 1.
- For momentum, heat, humidity and condensate the code checks the area-weighted reconstructed
  flux against the exact lower-boundary expression each step, within
  floating-point tolerance.
- SRFV-BALANCE files contain the actual fluxes used for the individual
  thermodynamic updates. Existing output names are retained. In the new
  modes the first-face turbulent diagnostics represent the applied flux,
  not a recomputation with the newly updated skin.
- Check area means of H, LE, surface energy terms, 2-m T, 10-m wind,
  TKE, BL height, and atmospheric/ice temperature profiles. Use
  above-skin height interpolation, not the skin node as 2 m.
- Repeat selected cases with 5 s and 10 s steps. Check converged
  behaviour after spin-up. A zero-area category contributes no flux.
- Mode 1 vs 2 may also change the diagnosed forcing height (and thus UG/VG
  and nudging profile) through the changed ABL; this is a feedback of the
  current framework. Retain those diagnostics to identify the contribution.
- This is a fixed-geometry Experiment 1 implementation, not yet a general
  conservative changing-area common-ABL model or a full moist-energy
  budget closure (the legacy humidity clipping, melt-energy constraints
  and transparent atmosphere still apply).

A standalone regression using the actual solver and SOILTDM:
```bash
bash tests/run_surface_flux_tiling.sh
```
This requires only gfortran; it does not read forcing or use NetCDF.
It tests identical surfaces, zero-area tiles, permutation, homogeneous
air profiles, different heterogeneous skins and fluxes, matched
independent divergence, five-day fixed winter forcing, a six-hour timestep
comparison and a one-day summer stability case. These synthetic forcing
cases are numerical tests, not substitutes for Heather's Experiment 1.

## Local verification (16 December 2026)

GNU Fortran 14.2.0: the new module, legacy physics/solver, initialization,
I/O module and main driver compiled successfully (including OpenMP driver).
The existing wind-nudging regression passed. The standalone production
mosaic regression passed with bounds checking at -O2:

- Identical tiles / single active category: 0 K maximum air-temperature
  difference after 1 h; modes 1 and 2 identical for a single active tile.
- Reversing tile order: 0.00046 K maximum air-temperature difference
  after 1 h.
- Common-mode air/TKE profiles exactly equal across active tiles through
  the five-day synthetic winter test; distinct surface temperatures and
  fluxes, while matched independent columns diverged.
- Six-hour 5 s versus 10 s timestep comparison: 0.0094 K maximum
  atmospheric temperature difference.
- One-day synthetic summer run: finite, bounded profiles.

These are numerical checks with idealised forcing, not validated physical
results. A linked build against Heather's exact Olivia dependencies and
the actual ERA5 Experiment 1 run remain to be checked on Olivia.
