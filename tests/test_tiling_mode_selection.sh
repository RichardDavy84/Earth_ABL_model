#!/usr/bin/env bash
# Reject obsolete or ambiguous experiment settings before any forcing I/O.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
exe=$(realpath "${1:-$root/ABL.x}")
if [[ ! -x "$exe" ]]; then
    echo "Build the model first or give the path to ABL.x" >&2
    exit 1
fi
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
template="$root/setup_info.nml"
run_invalid() {
    local name=$1 pattern=$2 replacement=$3 expected=$4
    mkdir "$name"
    sed -E "s|$pattern|$replacement|" "$template" > "$name/setup_info.nml"
    (
        cd "$name"
        if "$exe" >run.log 2>&1; then
            echo "FAIL: $name unexpectedly succeeded" >&2
            exit 1
        fi
        grep -Fq "$expected" run.log || { cat run.log >&2; exit 1; }
        if compgen -G '*.nc' >/dev/null; then
            echo "FAIL: $name created output before validation" >&2
            exit 1
        fi
    )
    echo "PASS: $name rejected"
}
pattern='^[[:space:]]*surface_tiling_mode[[:space:]]*=.*$'
msg='Explicit surface_tiling_mode=1 (conventional) or 2 (independent) is required'
run_invalid missing_mode "$pattern" '' "$msg"
run_invalid rejected_mode_0 "$pattern" 'surface_tiling_mode = 0,' "$msg"
run_invalid rejected_mode_3 "$pattern" 'surface_tiling_mode = 3,' "$msg"
run_invalid rejected_mode_negative "$pattern" 'surface_tiling_mode = -1,' "$msg"
run_invalid obsolete_merge_interval "$pattern" 'surface_tiling_mode = 1, merge_seconds = 10,' 'Remove merge_seconds'
run_invalid obsolete_merge_disabled "$pattern" 'surface_tiling_mode = 2, merge_seconds = -1,' 'Remove merge_seconds'
run_invalid non_integer_mode "$pattern" 'surface_tiling_mode = 1.5,' 'Invalid &merge_info'
