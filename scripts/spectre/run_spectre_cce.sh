#!/bin/bash
#SBATCH --job-name=spectre-cce
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=%x-%j.out
#
# Run SpECTRE's CCE on the worldtubes that `write_teukolsky_worldtube.jl` wrote, one
# radius after the other:
#
#     sbatch --export=ALL,SPECTRE=/path/to/CceExecutables,DATA=/path/to/data \
#         scripts/spectre/run_spectre_cce.sh
#
# It is a plain script too: `SPECTRE=... DATA=... bash run_spectre_cce.sh`. Add the
# account and the partition of your machine on sbatch's command line. SpECTRE's CCE runs
# on one core.
#
# SPECTRE  the unpacked release tarball; or give the three executables themselves.
# DATA     the directory of TeukolskyCceR0050.h5 and TeukolskyCceR0100.h5; each radius
#          is run in a directory below it, R0050 and R0100, which must not exist.
# INPUTS   the directory of the YAML files; under SLURM the script runs from a copy, so
#          by default it is looked for below the directory sbatch was called in.
# RADII    the radii, four digits each.
# POINTS_LMAX  the LMax of the files, for the list of points.

set -euo pipefail

: "${SPECTRE:=}"
: "${DATA:?set DATA to the directory of the worldtube files}"
: "${RADII:=0050 0100}"
: "${POINTS_LMAX:=12}"
: "${CHARACTERISTIC_EXTRACT:=$SPECTRE/CharacteristicExtract}"
: "${PREPROCESS:=$SPECTRE/PreprocessCceWorldtube/PreprocessCceWorldtube}"
: "${WRITE_COORDS:=$SPECTRE/PreprocessCceWorldtube/WriteCceWorldtubeCoordsToFile}"
if [ -z "${INPUTS:-}" ]; then
    if [ -n "${SLURM_SUBMIT_DIR:-}" ]; then
        INPUTS="$SLURM_SUBMIT_DIR/scripts/spectre"
    else
        INPUTS="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    fi
fi

fail() { echo "error: $*" >&2; exit 1; }

# Everything is checked before anything runs.
for exe in "$CHARACTERISTIC_EXTRACT" "$PREPROCESS" "$WRITE_COORDS"; do
    [ -x "$exe" ] || fail "no executable $exe; set SPECTRE, or CHARACTERISTIC_EXTRACT," \
        "PREPROCESS and WRITE_COORDS"
done
for yaml in PreprocessCceWorldtube.yaml CharacteristicExtract.yaml; do
    [ -f "$INPUTS/$yaml" ] || fail "no $INPUTS/$yaml; set INPUTS"
done
DATA="$(cd "$DATA" && pwd)"
for r in $RADII; do
    [ -f "$DATA/TeukolskyCceR$r.h5" ] || fail "no $DATA/TeukolskyCceR$r.h5"
    [ ! -e "$DATA/R$r" ] || fail "$DATA/R$r exists; move it away first"
done

for r in $RADII; do
    echo "=== radius $r"
    mkdir "$DATA/R$r"
    cd "$DATA/R$r"
    ln -s "../TeukolskyCceR$r.h5" .
    for yaml in PreprocessCceWorldtube.yaml CharacteristicExtract.yaml; do
        sed "s/XXXX/$r/g" "$INPUTS/$yaml" > "$yaml"
    done
    # For `check_spectre_points.jl`. The radius without its leading zeros.
    "$WRITE_COORDS" -r "$((10#$r))" -L "$POINTS_LMAX" -o "points_R$r.txt"
    "$PREPROCESS" --input-file PreprocessCceWorldtube.yaml
    "$CHARACTERISTIC_EXTRACT" --input-file CharacteristicExtract.yaml
    [ -f CharacteristicExtractReduction.h5 ] || fail "CharacteristicExtract left no output"
done

echo "=== done; next, where Julia is, in the checkout of GravitationalWaveExtraction:"
for r in $RADII; do
    echo "julia --project=test scripts/check_spectre_points.jl" \
        "$DATA/R$r/points_R$r.txt $((10#$r)) $POINTS_LMAX"
done
echo "julia --project=test scripts/compare_strain.jl" \
    $(for r in $RADII; do echo "$DATA/R$r/CharacteristicExtractReduction.h5 $((10#$r))"; done)
