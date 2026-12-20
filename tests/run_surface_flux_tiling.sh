#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
cd "$build"
FC=${FC:-gfortran}
# FC may be a compiler wrapper; FC_FLAGS can provide local compiler options.
read -r -a flags <<< "${FC_FLAGS:--O2 -g -fcheck=bounds -fbacktrace}"
"$FC" "${flags[@]}" -c "$root/physics_vars.f90" "$root/wind_nudging.f90" "$root/surface_flux_tiling.f90" "$root/Reinitialization_of_columns.f90"
"$FC" "${flags[@]}" -ffixed-form -c "$root/Physics.for" "$root/Solver.for" "$root/Initialization_module_NeXtSIM.for"
"$FC" "${flags[@]}" "$root/tests/test_surface_flux_tiling.f90" ./*.o -o test_surface_flux_tiling
./test_surface_flux_tiling
