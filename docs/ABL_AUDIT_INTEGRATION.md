# ABL audit integration branch (2026-12-02)

Experimental branch based on 0dcf02e. Rebuild before use.

* Implicit U/V/potential-temperature relaxation, common reference pressure
  from the previous area-weighted column rescaled to current ERA5 surface
  pressure. Prefer sp if supplied; otherwise msl for the ocean domain.
  Fixed ERA5 forcing remains fixed.
* Hydrostatic layer-mean virtual-temperature integration; physical skin
  saturation humidity and weak q2m relaxation at the nearest interior
  node. Initial humidity uses an RH estimate, not 3-D ERA5 humidity.
* Continuously varying cubic transition width, instantaneous BL-height
  increases and existing five-minute decay for decreases. The primary
  BL definition is now the first upward crossing of bulk Ri=0.25,
  relative to the lowest atmospheric node, with virtual potential
  temperature and a 0.1 m/s wind-difference floor. No crossing means
  model-top BL depth; invalid active profiles trigger weak forcing.
  The maximum active bulk Ri height controls both nudging and UG/VG.
  blht and blht_col* now report bulk Ri depths; rif_blht is an alias.
  blht_stress (5% stress) and blht_tke remain comparison diagnostics.
* Recompute turbulence after atmospheric/skin updates. Surface heat flux
  output is the flux used for that step; final turbulence describes the
  final state. Report actual implicit nudging rates/tendencies and
  threshold in Met.nc and SRFV-ALL.nc.
* Column redistribution follows actual area gains/losses, with
  proportional transfer when the true category transition matrix is
  unknown. Preserve area-weighted primitive atmospheric variables at
  reclassification, not mass or energy over subsequent evolution.
  Numerical area cutoff 1e-6. Physical-depth soil temperature remapping,
  freezing-bounded new ice. Skip inactive tiles in fixed-thickness mode.
* The merged experiment is intended to approximate a conventional
  climate-model tiled surface: common atmospheric state, distinct
  surface properties and fluxes. Do not replace this with separate
  freely evolving atmospheres. Existing integrate-then-merge method
  retained; restoring each skin before the next solve preserves the
  physical surface boundary. A common solve driven by area-weighted
  surface fluxes would be a closer mathematical analogue, but is a
  separate redesign and has not been implemented.
* Retain one OpenMP thread pending a full thread-safety review.
* No new UG/VG configuration choices, ice volume conservation,
  merging-energy correction or conservative mass/enthalpy redistribution.
  Legacy time loop and solar geometry remain unchanged.

Validation status: source changes are experimental and require compiling
and running with the cluster NetCDF/NCIO and datetime libraries and
forcing files. No full model validation has been completed. Compare
against experiment/bl-relative-ug-vg-20261201 with identical constant
forcing and SIC, then test opening/refreezing leads. Inactive tile
profiles may be stale; mask them using category area.


## Wind-profile regression (2026-12-07)

The original UG/VG experiment prescribed ERA5 U/V above the smooth
transition. Finite 90-minute nudging replaced that prescription,
while the single BL-relative geostrophic proxy continued to drive the
entire momentum column. Even constant ERA5 forcing can then produce
a non-ERA5 steady-state wind profile because the geostrophic proxy
does not represent the vertically varying pressure-gradient force.

Restore the original free-air wind constraint inside the implicit
solver (not a post-solve overwrite). For valid paired ERA5 winds and
nudge_level=0, blend each momentum row with an ERA5 prescribed-value
row using the existing cubic weight: zero within the highest active
bulk-Ri BL, one above the transition. In the transition blend the
finite-nudged physical equation with the constraint, scaled by 1/dt.
The top wind boundary similarly blends from zero shear to ERA5.
Missing/out-of-range targets cannot activate the constraint; the weak
1000-hPa fallback is unchanged. Temperature retains finite relaxation.
If the BL/transition reaches the model top, there is no fully
constrained free-atmospheric interior; do not force the BL shallower.

Met.nc: wind_constraint gives the actual row weight (0--1);
lambda_uv is the finite-rate component before row blending, not the
total effective rate. nudge_du/dv include the constraint acceleration
from the discrete momentum residual, except at boundary rows.
No changes to UG/VG sampling, BL diagnosis, or surface physics.

The full atmospheric model still requires a clean build and rerun.
Compare the actual output ERA5 references, wind_constraint, blht_nudge,
transition_width and simulated U/V before concluding that a plotted
height-mapping error has been resolved.


## Follow-up wind regression (2026-12-07)

The latest plot has a highest BL near 1770 m in a 2000 m model.
Thus almost the entire column receives the previous five-hour wind
relaxation; agreement above the transition cannot fix that region.
Use 1-hour wind relaxation below Hmax and 5-minute relaxation aloft,
with a cubic rate transition and exact valid ERA5 wind rows above it.
These wind-specific constants deliberately leave temperature/q2m
timescales unchanged. No additional namelist switches. The row
blend uses the free-air rate as scale instead of 1/dt, avoiding an
unintentionally nearly instantaneous constraint at the transition base.
U and V masks, relaxation rates and row constraints are independent.
Temperature no longer masks valid winds at a given pressure level.

The shared ERA5 reference coordinate is now calculated from ERA5
pressure-level temperature and surface pressure via the dry
hypsometric equation, independent of the simulated columns. Below
ground levels are excluded from height integration; the first valid
temperature approximates the lowest layer. Without ERA5 geopotential
and humidity this is an approximation, not exact geometric height.
Extend the coordinate beyond the model top for the Hmax+offset
proxy; do not switch to 850 hPa solely because this height lies
above the numerical domain. No new pressure-gradient physics.
The nearest-level wind fallback below 1000 hPa is still weak relative
to free-air forcing. Invalid targets disable that component alone.

Met.nc adds p_from_ERA (Pa), lambda_v and wind_constraint_v.
Existing lambda_uv and wind_constraint now describe U; nudge_du/dv
are the diagnosed component tendencies. Compare the actual reference
profiles and rates with the solution; do not infer a height shift
solely from disagreement in the weakly constrained BL.

The previous scalar geostrophic proxy is still an approximation.
The strong within-BL wind relaxation may suppress real surface-driven
wind anomalies, so compare surface fluxes and the wind tendency budget.
No changes to BL definition or surface physics. Full compile and
Heather's forcing run remain necessary.

Pressure levels beneath the ERA5 surface are also masked before U/V/T
interpolation. In the uncovered lowest atmospheric layer, each valid
wind component uses its first above-ground pressure level with the
in-BL rate only; missing targets aloft are not filled.


## Surface-connected TKE as the default BL depth (2026-12-08)

Supersedes the earlier choice of bulk Ri as the forcing diagnostic.
Use the first downward crossing of max(5% of lowest turbulent-level
TKE, 1e-7 m2 s-2), on the staggered zt grid. The absolute threshold
is the existing solver's TKE floor. A floor-only lowest level gives
zero resolved surface-connected BL depth; ignore a detached turbulent
layer above the first crossing. No crossing gives the physical model
top, not the extrapolated last stress node. Invalid profiles trigger
the existing all-weak-forcing fallback. This is a working diagnostic,
not a validated universal definition of convective/stable BL depth.

The maximum active TKE depth, with the existing asymmetric filter,
controls wind/temperature nudging and the UG/VG proxy. No changes to
wind timescales, ERA5 interpolation, pressure forcing, or merged design.

All three definitions are written automatically in SRFV-ALL.nc (m):
- blht, blht_tke: area-weighted TKE depth; blht_colN and blht_tke_colN
  are identical per-tile depths.
- blht_ri, rif_blht: area-weighted bulk Ri=0.25 depth; blht_ri_colN
  is the per-tile depth. rif_blht is no longer an alias of blht.
- blht_stress, blht_stress_colN: 5% momentum-stress depth.
- blht_tke_max, blht_ri_max, blht_stress_max: raw maximum active depth
  for each definition, before filtering.
- blht_nudge, blht_next: actual current and next filtered TKE-based
  forcing heights; transition_width is unchanged.
Per-tile outputs are snapshots before merging, with inactive or invalid
tiles marked -9999. Means and maxima are missing if an active tile
has an invalid diagnosis; inactive tiles do not affect them.

The 5% TKE reference is deliberately kept close to the previous
comparison diagnostic. A convective TKE maximum can be elevated, and
a relative threshold may still be sensitive to the closure or grid.
Compare the three depths and vertical TKE, shear and stratification
profiles for both summer and winter before treating TKE as validated.


## Smooth forcing coordinate and bounded wind relaxation (2026-12-15)

The existing code already interpolated ERA5 U/V/T from pressure levels
onto model heights using the independent ERA5 hypsometric coordinate.
The cubic transition was already evaluated at model heights, not at
discrete ERA5 pressure levels (for nudge_level=0).

- Use a fixed geometric width of max(400 m, wind_transition_m,
  four times the largest model height interval), independent of BL
  height. Older 200 m namelists get the new minimum.
- The interior momentum equations retain diffusion, Coriolis and
  finite ERA5 relaxation. Cubic interpolation of 1/5400 and 1/1800
  s^-1; no exact prescribed-value interior rows. Previously the row
  blend implied an extra rate proportional to w/(1-w), diverging
  at the upper end of the transition.
- Only the top wind boundary retains the smooth blend to ERA5.
  Temperature top boundary is unchanged. Pressure coverage masks
  and independent U/V targets are unchanged.
- Raw TKE depth is unchanged. The maximum active BL height used
  by nudging and UG/VG is filtered exponentially with the same 30 min
  timescale for growth and decay. Startup begins at model top, matching
  the original initial all-weak forcing. Invalid raw heights approach
  the top smoothly. Newly active categories retain the immediate
  conservative all-weak reset.

Met.nc lambda_uv and lambda_v are actual finite interior rates.
wind_constraint and wind_constraint_v now record only top boundary
blend (zero in interior). Compare nudge_du/dv, U/V targets,
blht_tke_max (raw), blht_nudge (used), blht_next (filtered),
transition_width, ug_proxy/vg_proxy and ug_ref_z around each blip.
The scalar geostrophic proxy still changes with the filtered height.

Tradeoff: strong but finite relaxation does not guarantee exact
free-air ERA5 agreement, and a short lag can allow some stronger
forcing into a rapidly growing physical BL. The 5% TKE diagnostic
itself is unchanged. Validate both stable and convective cases.


### Revised working timescales (2026-12-15)

Wind relaxation is 90 min within the highest ABL and 30 min above
its transition. The forcing-height lag is 30 min in both directions.
These supersede all earlier wind and BL-filter timescales above.
The weaker, less contrasted relaxation is intended to reduce sensitivity
to movements of the forcing height while allowing local surface response.
Temperature/q2m settings, raw TKE diagnosis, geometric width, ERA5 targets
and the upper boundary treatment are unchanged. The wind defaults are
compiled constants; no namelist edits are required. Full-model validation
is still needed, especially to assess residual free-air wind errors.


### Shared U/V/temperature namelist timescales (2026-12-15)

Supersedes the wind-only compiled timescales above. In &forcing_info,
set nudge_in_bl=1.5 and nudge_above_bl=0.5 (hours). These entries now
control U, V and potential-temperature relaxation together, using one
rate helper and the same geometric cubic transition. Defaults apply
when entries are omitted, but existing namelists with explicit old
values MUST be updated: those values now also control the winds.
Keep wind_transition_m=400.0 (the actual width is at least four grid
intervals). Both directions of forcing-height smoothing remain 30 min.

The independent component validity checks, weak-only lowest-layer
wind fallback, temperature pressure mask and different upper boundary
conditions are unchanged; equal timescales do not imply equal forcing
where reference coverage differs. To avoid unintentionally changing
near-surface moisture forcing, q2m retains its previous default 5 h
relaxation, now independent of nudge_in_bl (no extra namelist switch).
This changes the behaviour of any previous non-default q2m timescale
which was implicitly tied to nudge_in_bl. The model prints effective
timescales at startup. Rebuild before running. Full model validation
remains necessary.
