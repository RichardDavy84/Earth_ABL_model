# Conventional surface tiling / common-ABL control for the experiment suite

Branch: `experiment/conventional-surface-tiling-20261216`. Based on the
15 December audit commit `c796a90d36fa58f9877636988c7f6571fda8a036`.

## Why this is a different experiment

Periodic merging in the legacy approach solves the full ABL separately
over each surface before averaging the results. That is not conventional
surface tiling, which first combines the surface exchange laws, then
solves a single atmospheric column. The branch now contains **only**
the conventional surface tiling benchmark (mode 1) and matched independent
columns (mode 2). The old integration routine and instantaneous/periodic
profile-merging code have been removed. An explicit mode is mandatory.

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
Historical results from the earlier integration are not part of the new
paired experiment design; compare only modes 1 and 2 in production.

## Heather: run paired simulations

Use your existing Olivia compiler/modules and forcing, grid, date,
surface fractions, thicknesses, roughnesses, snow cover, timestep,
and output intervals. Do not substitute the repository's example forcing
or geometry for your actual experiment. Back up your existing namelist
before switching branches if it is locally modified.

```bash
git fetch origin
git switch experiment/conventional-surface-tiling-20261216
git pull --ff-only
make clean && make
# If using the Olivia-specific makefile directly:
# make -f Makefile_olivia_gfortran clean
# make -f Makefile_olivia_gfortran
export OMP_NUM_THREADS=1
```

For both runs retain `do_tiling=1` and your current `n_surf_cat` in
`&merge_info`. **Delete `merge_seconds` from your namelist**, even if set
to -1. Set the mandatory configuration key:

```fortran
surface_tiling_mode = 1, ! CONVENTIONAL_TILING: one common ABL
```

For the matched independent experiment change only this key:
```fortran
surface_tiling_mode = 2, ! MATCHED_INDEPENDENT: one ABL per active tile
```

There are no other atmospheric configurations. If the mode is omitted,
set to 0, or outside 1–2, the executable stops before forcing I/O.
The obsolete `merge_seconds` key is rejected rather than silently ignored.
The geometry flag `do_tiling` is not an atmospheric method switch.
Both modes share the area remapper, profile forcing and the same integration
routine. Each NetCDF output file has the global attributes
`surface_tiling_mode` and `atmosphere_configuration` for provenance.

Required for both new modes: `do_si_coupling=-1` (prescribed ice and
snow thickness; soil temperatures still evolve). These modes now support
`do_si_ics=1` (constant prescribed geometry), 2 (fixed geometry
initialised from file) and 3 (the prescribed Experiment 3 area pulse).
Use the same ice/forcing namelist in the two modes. The optional
single-surface configuration uses `do_tiling=0, n_surf_cat=1,
do_si_ics=1`; provide one entry for each category-specific constant.
There is no need to force a tiling layout for homogeneous cases. In a
tiled constant-geometry run the last category is the residual open-water
area as before. Active ice categories must have positive ice/snow
thickness; inactive prescribed categories retain their specified geometry.

| Experiment | Settings for paired modes 1 and 2 |
| --- | --- |
| 1: fixed winter/summer and relaxation | `do_si_ics=1`, `repeat_forcing=-1`; vary relaxation times between pairs only |
| 2: surface fractions, thin/thick ice, snow, roughness, meteorology/radiation | `do_si_ics=1`; vary existing category constants/forcing as designed |
| 3: changing ice concentration | `do_si_ics=3`, `repeat_forcing=-1`; the final supplied SIC list is the open-water plateau |
| 4: changing ERA5 meteorology | `repeat_forcing=0` (or 1 for the repeating daily cycle), `do_si_ics=1` or 2 for prescribed or file-initialised geometry |
| Independent evaluation | Same modes when driven with the available matched ERA5-style forcing; a GABLS-specific prescribed-boundary driver is not provided |

For Experiment 3 with three categories, for example, use
`const_sic_init=0.6,0.2,0.2` for the reduced-ice plateau, or
`0.8,0.0,0.2` for a two-surface case in the three-category layout.
The fractions must sum to one. With two categories use `0.8,0.2`.
Supply positive ice/snow thickness for category 1. The first five
elapsed model days are closed (100% ice); at day 5 the surface opens
at 1 percentage point/minute until the prescribed water fraction is
reached; at day 6 it closes at the same rate. Intervening ice categories
remain fixed. The schedule is calculated from elapsed time rather
than accumulated increments so the plateau and closure are exact to
floating-point precision. Both new modes use this same schedule.

The donor-area remapper preserves the area-weighted air state (above
the physical skin; all TKE levels), with double-precision weights
and a difference-form weighted mean. Mode 1 retains an identical common
air profile when area is redistributed; mode 2 gives newly covered or
exposed areas their donor atmosphere and then allows the recipient column
to adjust. Surface skin/moisture boundary conditions are restored for the
recipient surface; soil remapping is an approximate temperature
inheritance on physical depths, not an ice enthalpy budget. No reset of
the smoothed ABL forcing height occurs at tile activation in either new
mode; the next valid active-column depth enters the existing 30-minute
filter. Inactive tile flux outputs are zero, and inactive per-tile
profiles must be masked using the ice-concentration output.

Interactive melt, alternative legacy ice thermodynamic schemes and
arbitrary time series of externally prescribed fraction/thickness remain
outside these offline experiment paths. The driver still only *initializes*
geometry from external files (`do_si_ics=2`); `repeat_forcing=0`
advances atmospheric forcing, not sea-ice input files. Prescribed
geometry no longer requires unused Moorings files; the file-initialised
path reads the selected product and, if requested, Moorings SST.
For `repeat_forcing=1` the two new modes now repeat the first 24
elapsed hours of forcing, correctly wrapping even when the run
starts at a non-midnight UTC hour.

Retain the same forcing settings within each paired run (fixed-forcing baseline shown):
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
cases. If only one surface is present, the two modes must agree;
choose a multi-surface case to test the hypothesis.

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
- During Experiment 3, check that area changes do not directly alter
  the common air profile, that the independent-column remapping preserves
  grid-cell mean prognostics before surface adjustment, and that the
  filtered forcing height and UG/VG proxy evolve without an artificial
  reset. The approximate ice-temperature remap does not constitute a
  conservative ice enthalpy or full moist-energy budget closure (the
  legacy humidity clipping, melt-energy constraints and transparent
  atmosphere still apply).

A standalone regression using the actual solver and SOILTDM:
```bash
bash tests/run_surface_flux_tiling.sh
# After building the full executable, test fail-closed namelist validation:
bash tests/test_tiling_mode_selection.sh ./ABL.x
```
The standalone surface regression requires only gfortran; it does not read forcing or use NetCDF.
It tests identical surfaces, zero-area tiles, permutation, homogeneous
air profiles, different heterogeneous skins and fluxes, matched
independent divergence, five-day fixed winter forcing, a six-hour timestep
comparison, a one-day summer stability case, the eight-day prescribed
opening/resealing pulse in both modes, and varying atmospheric inputs. These synthetic forcing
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


## Extension verification (20 December 2026)

GNU Fortran 14.2.0: the updated atmospheric mosaic, actual area
remapper and main Fortran driver compiled with bounds checking. The
full standalone numerical regression passed, including the original
fixed-forcing cases. Both modes completed an eight-day synthetic
winter experiment (five days closed, 20-minute opening to 20% water,
one day of the pulse, 20-minute closure, then recovery), followed by a
day of varying atmospheric reference profiles and longwave forcing.
The maximum difference in area-weighted atmospheric temperature
immediately across remapping (before the atmospheric/surface update)
was 6.1e-6 K; U, V, specific humidity, condensate and TKE passed their
respective conservation checks. The common atmospheric profiles
remained identical at remapping, and the filtered height evolved
without a model-top reset. The prescribed thicknesses did not change.
The matched solver produced finite, bounded states in both modes.
The linked driver was also exercised using a one-point synthetic
NetCDF grid and ERA-style forcing files (all 12 pressure levels,
surface pressure, humidity and radiation). All eight smoke runs
completed successfully:
- Single prescribed surface in both modes, 24 hours: netCDF temperature
  profiles were identical (0 K maximum difference).
- File-initialised ERA ice concentration with time-varying atmospheric
  forcing in both modes, 24 hours: the pressure-level temperature record
  varied by the prescribed 4 K range; temperatures remained finite.
- Eight-day Experiment 3 in both modes: hourly NetCDF output reproduced
  the 0/20/0% water pulse and constant 20% intermediate ice; maximum
  sum-of-fractions error was 1.5e-8. Inactive-water sensible flux was
  exactly zero; mode 1 atmospheric temperature above the skin was
  identical across surface categories at all output times.
- Repeating-day forcing, both modes, 48 hours starting at 06 UTC:
  two identical sets of 24 hourly forcing records (0 K repeat error);
  first-day values agreed with the expected interpolation and wrap
  to 1.7e-5 K, including a deliberately nonperiodic test input.

These are synthetic integration and I/O checks; Heather's actual ERA5
cases still need a clean Olivia build and physical verification. The
legacy time driver's day-block termination convention is unchanged
and neither external changing ice geometry nor an atmospheric restart
workflow was tested.

## Two-configuration cleanup verification (21 December 2026)

The full driver was compiled and linked without the retired integration
module, using GNU Fortran 14.2.0 and bounds checking. The standalone
production solver regression passed unchanged. The linked driver passed
the eight one-point NetCDF simulations above again (single surface,
time-varying meteorology/file-initialised ice, eight-day area pulse, and
repeating-day forcing, each for modes 1 and 2). Every numeric variable
in every output file was exactly equal to its counterpart from commit
`89cb8d31ebe487a19fcfefc33d54e14e08852000` under the same forcing and
geometry (1,584 variable comparisons, including coordinates). Both global
configuration attributes were checked in every new NetCDF file.

The new fail-closed startup regression rejected a missing mode, modes 0,
3 and -1, a noninteger mode, and an obsolete merge interval of either 10
or -1 seconds. No invalid configuration reached forcing I/O or created
NetCDF output. Actual Olivia science cases still need verification after
a clean build; the two supported numerical integration paths are unchanged.
