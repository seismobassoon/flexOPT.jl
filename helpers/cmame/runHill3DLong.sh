#!/bin/bash
# helpers/cmame/runHill3DLong.sh (Claude, 20 Dec 2026; Nobu: 3-D ghosts on a long march of the 3-D hill,
# 10× the 6 s window, no sponge, max|u| per slice). OPT3, 500 m, CFL 0.3, matrix-free, Metal, cubic receivers;
# ghosts first, then the legacy aggregation for comparison.
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost3D
for gh in 1 0; do
  env FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=OPT3 \
    FLEXOPT_OPERATOR_CACHE=0 FLEXOPT_3D_DX=500 CMAME_CFL=0.3 FLEXOPT_MATRIX_FREE=1 FLEXOPT_GPU=metal \
    FLEXOPT_REC_INTERP=cubic FLEXOPT_GHOST=$gh FLEXOPT_SPONGE=none FLEXOPT_3D_DURATION=60 \
    /usr/bin/time -l julia --project=. -t 8 dev/cutCells/run3D.jl hill3D --redo > $LOG/hill3D_long60_ghost$gh.log 2>&1
  echo "ghost=$gh exit $?"
done
