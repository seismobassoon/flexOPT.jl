#!/bin/bash
# helpers/cmame/runFinal3D.sh (Claude, 20 Dec 2026): final 3-D timing runs (σ·n = 0 ghosts band 5, E reduced to the rows
# read by a stencil, cubic receivers, CFL 0.3, matrix-free, Metal Float32), cut-cell rows recomputed (FLEXOPT_ROWS_CACHE=0),
# each run waiting until the 1-min load is below 6 (at most 20 min). Waits for runQuietTimes2D.sh.
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost3D; Q=$LOG/final3d_times.log
until grep -q "queue done" helpers/cmame/outputs/cost/logs/quiet2d_times.log 2>/dev/null; do sleep 30; done
load1() { uptime | sed 's/.*averages: //' | awk '{print int($1)}'; }
run() { local case=$1 sch=$2 dx=$3 name=$4; shift 4
  for i in $(seq 1 40); do [ "$(load1)" -lt 6 ] && break; sleep 30; done
  echo "[$(date +%T)] $case $sch dx=$dx $* (load $(uptime | sed 's/.*averages: //'))" >> $Q
  env FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$sch \
    FLEXOPT_OPERATOR_CACHE=0 FLEXOPT_ROWS_CACHE=0 FLEXOPT_3D_DX=$dx CMAME_CFL=0.3 FLEXOPT_MATRIX_FREE=1 FLEXOPT_GPU=metal \
    FLEXOPT_REC_INTERP=cubic FLEXOPT_GHOST=1 "$@" /usr/bin/time -l julia --project=. -t 8 dev/cutCells/run3D.jl $case --redo \
    > $LOG/$name 2>&1 || echo "  FAILED" >> $Q; }
P27="FLEXOPT_PREDICTOR=near27"
run flat3D OPT3 500 flex_dx500_cfl0.3_mfmetal_ghost.log
run flat3D OPT3 375 flex_dx375_cfl0.3_mfmetal_ghost.log
run flat3D OPT3 250 flex_dx250_cfl0.3_mfmetal_ghost.log
run flat3D OPT5 500 opt5_dx500_cfl0.3_mfmetal_ghost.log $P27
run flat3D OPT5 375 opt5_dx375_cfl0.3_mfmetal_ghost.log $P27
run layer3D OPT3 500 layer3D_OPT3_dx500_cfl0.3_harm_mfmetal_ghost.log FLEXOPT_MATERIAL_AVG=harmonic
run layer3D OPT3 375 layer3D_OPT3_dx375_cfl0.3_harm_mfmetal_ghost.log FLEXOPT_MATERIAL_AVG=harmonic
run layer3D OPT5 500 layer3D_OPT5_dx500_cfl0.3_harm_mfmetal_ghost.log FLEXOPT_MATERIAL_AVG=harmonic $P27
run layer3D OPT5 375 layer3D_OPT5_dx375_cfl0.3_harm_mfmetal_ghost.log FLEXOPT_MATERIAL_AVG=harmonic $P27
echo "[$(date +%T)] queue done" >> $Q
