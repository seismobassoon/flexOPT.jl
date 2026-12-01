#!/usr/bin/env bash
# dev/stencilKernel/runLumping.sh -- perf step 3: explicit lumped step + k Richardson corrections
#
# Runs dev/cutCells/run3D.jl with FLEXOPT_MARCH=lumped and FLEXOPT_CORRECTIONS=k for each k, and
# FLEXOPT_GUESS=extrap (default: x0 = 2u^n - u^(n-1)) | pb (x0 = P b). Compares the raw traces with the BiCGStab (tol 1e-10) reference of the same case and size
# (run once without FLEXOPT_MARCH if it is not cached). Costs: k products Ar per step vs ~18.
#
#   FLEXOPT_CPU_RECIPE=1 bash dev/stencilKernel/runLumping.sh [case] [--small|--tiny|--standard] ["0 1 2 3"]
set -uo pipefail
CASE=${1:-oblique10}
SIZE=${2:---small}
[ "$SIZE" = "--standard" ] && SIZE=""
KS=${3:-"0 1 2 3"}
cd "$(dirname "$0")/../.."
OUT=data/dev/stencilKernel/lumping; mkdir -p "$OUT"
G=${FLEXOPT_GUESS:-extrap}
for K in $KS; do
    echo "=== FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=$K FLEXOPT_GUESS=$G"
    FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=$K FLEXOPT_GUESS=$G julia --project=. -t auto dev/cutCells/run3D.jl "$CASE" $SIZE --redo \
        2>&1 | tee "$OUT/${CASE}${SIZE}_${G}_k$K.log"
done
echo; echo "=== summary ($CASE $SIZE, guess $G)"
for K in $KS; do
    printf "k=%s  " "$K"
    grep -h "vs BiCGStab\|blow-up\|stopping\|ERROR" "$OUT/${CASE}${SIZE}_${G}_k$K.log" | tail -1
    grep -h "^  march" "$OUT/${CASE}${SIZE}_${G}_k$K.log" | tail -1
done
