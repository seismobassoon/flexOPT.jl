#!/usr/bin/env bash
# dev/stencilKernel/validateLumping3D.sh -- perf step 3: lumped explicit step vs SPECFEM3D
#
# Standard-size run3D.jl (OPT3 cut-cell) with FLEXOPT_MARCH=lumped (extrapolated start,
# k corrections) for the plane cases, then compare3D.jl, which draws the lumped runs (dotted)
# next to the BiCGStab ones and SPECFEM3D, raw amplitudes, errors in outputs/compare3D/errors.csv.
#
#   FLEXOPT_CPU_RECIPE=1 bash dev/stencilKernel/validateLumping3D.sh ["flat3D oblique10 oblique20"] [k]
set -uo pipefail
CASES=${1:-"flat3D oblique10 oblique20"}
K=${2:-2}
cd "$(dirname "$0")/../.."
OUT=data/dev/stencilKernel/lumping; mkdir -p "$OUT"
for C in $CASES; do
    echo "=== $C: FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=$K"
    FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=$K FLEXOPT_GUESS=extrap \
        julia --project=. -t auto dev/cutCells/run3D.jl "$C" 2>&1 | tee "$OUT/${C}_standard_extrap_k$K.log"
done
FLEXOPT_COMPARE_LUMPED=$K julia --project=. dev/cutCells/compare3D.jl $CASES 2>&1 | tee "$OUT/compare3D_k$K.log"
echo; echo "=== march times (lumped k=$K)"
grep -H "^  march\|vs BiCGStab" $OUT/*_standard_extrap_k$K.log
