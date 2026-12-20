#!/bin/bash
# helpers/cmame/runGhost3DQueue.sh (Claude, 20 Dec 2026; Nobu: 3-D runs at CFL 0.3 with the σ·n = 0 ghosts and
# cubic receivers, for Table 8 and the 3-D figures). Matrix-free, Metal Float32, 8 threads for the construction.
# Timing rerun (E reduced to the rows read by a stencil); waits for runGhostTilt.sh.
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost3D; Q=$LOG/ghost3d_times.log
until grep -q "queue done" helpers/cmame/outputs/cost/logs/ghost_tilt.log 2>/dev/null; do sleep 30; done
run() { local case=$1 sch=$2 dx=$3 name=$4; shift 4
  echo "[$(date +%T)] $case $sch dx=$dx $*" >> $Q
  env FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$sch \
    FLEXOPT_OPERATOR_CACHE=0 FLEXOPT_3D_DX=$dx CMAME_CFL=0.3 FLEXOPT_MATRIX_FREE=1 FLEXOPT_GPU=metal \
    FLEXOPT_REC_INTERP=cubic FLEXOPT_GHOST=1 "$@" /usr/bin/time -l julia --project=. -t 8 dev/cutCells/run3D.jl $case --redo \
    > $LOG/$name 2>&1 || echo "  FAILED" >> $Q; }
P27="FLEXOPT_PREDICTOR=near27"
run flat3D OPT3 375 flex_dx375_cfl0.3_mfmetal_ghost.log
run flat3D OPT3 250 flex_dx250_cfl0.3_mfmetal_ghost.log
run flat3D OPT5 500 opt5_dx500_cfl0.3_mfmetal_ghost.log $P27
run flat3D OPT5 375 opt5_dx375_cfl0.3_mfmetal_ghost.log $P27
run layer3D OPT3 500 layer3D_OPT3_dx500_cfl0.3_harm_mfmetal_ghost.log FLEXOPT_MATERIAL_AVG=harmonic
run layer3D OPT3 375 layer3D_OPT3_dx375_cfl0.3_harm_mfmetal_ghost.log FLEXOPT_MATERIAL_AVG=harmonic
run layer3D OPT5 500 layer3D_OPT5_dx500_cfl0.3_harm_mfmetal_ghost.log FLEXOPT_MATERIAL_AVG=harmonic $P27
run layer3D OPT5 375 layer3D_OPT5_dx375_cfl0.3_harm_mfmetal_ghost.log FLEXOPT_MATERIAL_AVG=harmonic $P27
echo "[$(date +%T)] queue done" >> $Q
