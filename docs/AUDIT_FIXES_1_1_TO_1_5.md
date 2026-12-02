# Audit fixes 1.1–1.5 (2026-12-02)

- fnqs now uses Pa for both saturation vapour pressure and air pressure.
  At 273.15 K and 100000 Pa, expect approximately 0.003826 kg/kg.
  Active fnqs callers in Physics.for pass model pressure in Pa.
- canonical_tile_fractions uses ice-category concentrations and derives
  open water as their residual; one non-tiled column has unit weight.
  Round-off-only excess is corrected; grossly invalid ice fractions stop.
  The driver synchronizes SIC at initialization, before/after prescribed
  changes, and after interactive melting, and uses the same weights for
  reinitialization inputs, pressure averaging, and atmospheric averaging.
  Zero-weight columns are skipped in averages but still integrated.
- max_active_bl uses the same canonical weights, with any positive
  fraction active; zero-area categories never determine the maximum.
  Existing invalid-BLH sentinel and temporal filter are unchanged.
- stress_bl_height uses full stress-vector magnitude at every flux
  level, a 5% threshold, and starts the downward-crossing search
  with stress at zt(1), not zero. The duplicated final flux level is
  excluded. Linear interpolation returns the first resolved crossing.
  Calm/no-crossing/invalid profiles still return -1; distinct status
  handling is deferred to audit item 1.6.

No change to the UG/VG proxy formula or U/V/T relaxation times.
No new redistribution physics, surface boundary changes, or other
audit fixes. The full build still requires Reinitialization_of_columns.f90
and the cluster dependencies.

## Regression checks
```sh
gfortran -std=f2008 -Wall -Wextra -fcheck=all wind_nudging.f90 \
  tests/test_wind_nudging.f90 -o /tmp/abl_wind_test
/tmp/abl_wind_test
```
The regression checks exercise existing relaxation and proxy
routines plus inconsistent stored open-water SIC, 100% ice/water,
one column, invalid total ice fraction, the 5% stress crossing,
a first-interval crossing, a calm column and no crossing.
Test fnqs independently at 273.15 K and 100000 Pa. A full model run
is needed to quantify changes to humidity, latent heating,
turbulence, BL height and the ERA5 forcing reference.

For the constant-SIC summer/winter comparison, preserve the original
commit and namelist, and rerun under identical conditions using
one OpenMP thread. Compare specific humidity, condensation, surface
latent heat flux, BL heights, ug/vg, and full U/V/T profiles.
