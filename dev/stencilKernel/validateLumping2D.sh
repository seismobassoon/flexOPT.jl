#!/usr/bin/env bash
# dev/stencilKernel/validateLumping2D.sh -- perf step 3: lumped explicit step vs LU vs SPECFEM2D (2-D)
#
# tiltedPlane cases (dev/cutCells/README.md §2) with FLEXOPT_MARCH=lumped (condensed system,
# extrapolated start, k corrections; dev/stencilKernel/lumpedMarch.jl) for OPT3 and OPT5 cut cell,
# then compareAll.jl: the lumped runs are drawn dotted next to the LU runs and SPECFEM2D,
# raw amplitudes, errors in dev/cutCells/outputs/compareAll/errors.csv.
#
#   FLEXOPT_CPU_RECIPE=1 bash dev/stencilKernel/validateLumping2D.sh ["tilt0 tilt10 tilt20 tilt30 hill"] [k]
set -uo pipefail
CASES=${1:-"tilt0 tilt10 tilt20 tilt30 hill"}
K=${2:-2}
cd "$(dirname "$0")/../.."
OUT=data/dev/stencilKernel/lumping; mkdir -p "$OUT"
for S in OPT3 OPT5; do
    echo "=== $S cut cell, FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=$K: $CASES"
    FLEXOPT_CUT_SCHEME=$S FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=$K \
        julia --project=. -t auto dev/cutCells/run.jl tiltedPlane $CASES 2>&1 | tee "$OUT/tilt2D_${S}_k$K.log"
done
FLEXOPT_COMPARE_LUMPED=$K julia --project=. dev/cutCells/compareAll.jl $CASES 2>&1 | tee "$OUT/compareAll_k$K.log"
echo; echo "=== lumped march times"; grep -h "lumped march\|propagation:" $OUT/tilt2D_*_k$K.log
