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
