# Earth ABL model — paired sea-ice experiment branch

This experiment branch supports exactly two atmospheric configurations, using
one shared surface-exchange, ice thermodynamics, and ABL solver:

- `surface_tiling_mode = 1`: conventional surface tiling (area-weighted
  surface flux laws, one shared ABL). This is the benchmark.
- `surface_tiling_mode = 2`: separate ABL over each active surface type
  (thick ice, thin ice and open water), with no periodic profile merging.
  Cell-mean profiles are diagnostic only.

The choice is **mandatory** in `&merge_info` and is saved in every NetCDF
output as the global attributes `surface_tiling_mode` and
`atmosphere_configuration`. The former `merge_seconds` key must be removed
from existing namelists; omitted/invalid mode values and obsolete merging
settings abort before forcing I/O. Keep all other settings identical within
each experiment pair. The explicit `do_tiling` key specifies surface geometry,
not the atmospheric method (0 for one prescribed surface, 1 for two or three
categories).

See [the paired experiment guide](docs/EXPERIMENT1_CONVENTIONAL_TILING.md)
for settings covering the fixed-geometry, opening/resealing, and changing
meteorology experiments and regression commands. Older audit documents
describe historical implementations, not additional selectable modes.

## Existing dependency and machine notes

== Prerequsites ==
NCIO: https://github.com/alex-robinson/ncio
datetime-fotran: https://github.com/wavebitscientific/datetime-fortran

== Data sets ==
ERA5 test: https://ige-meom-opendap.univ-grenoble-alpes.fr/thredds/fileServer/meomopendap/extract/SASIP/model-forcings/atmo_forcing/ERA5_Arctic/ERA5_msl_y2007.nc
Grid test: https://ige-meom-opendap.univ-grenoble-alpes.fr/thredds/fileServer/meomopendap/extract/SASIP/grids/NH_PS/25km_NH.nc

== RUNNING ON FRAM ==
The model is able to run on Fram with the following extra files:

- prerequisites from NCIO and datetime-fortran, as follows:
-- libncio.a, libdatetime.a, ncio_transpose.o, ncio_transpose.mod, ncio.o and ncio.mod from /cluster/projects/nn9878k/hregan/ABL/prerequisites/ncio
-- datetime_module.mod from /cluster/projects/nn9878k/hregan/ABL/prerequisites/datetime-fortran/build/include
These should be copied into the run directory

- a machine-specific make.macro.
-- there is a working one here: /cluster/projects/nn9878k/hregan/ABL/Earth_ABL_model/make.macro. In there, the tmp_dir should be set to something related to the user

- grid, initial and forcing files sufficient to run for 10 days are available here (all of the symbolic links):
/cluster/projects/nn9878k/hregan/ABL/Earth_ABL_model/data/ 



