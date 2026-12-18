#!/bin/bash
# helpers/cmame/runCost3DMF_rows.sh (Claude, 18 Dec 2026): the runs of runCost3DMF.sh whose cut-cell rows
# came from the disk cache, again with the rows recomputed (FLEXOPT_ROWS_CACHE=0), for honest construction
# times; FLEXOPT_GPU_PROFILE=1 adds a per-operation timing after the march (not in the march time).
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost3D; Q=$LOG/mf_queue.log
run() { local case=$1 sch=$2 dx=$3 cfl=$4 name=$5; shift 5
  echo "[$(date +%T)] (rows recomputed) $case $sch dx=$dx cfl=$cfl $*" >> $Q
  env FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$sch \
    FLEXOPT_OPERATOR_CACHE=0 FLEXOPT_3D_DX=$dx CMAME_CFL=$cfl FLEXOPT_MATRIX_FREE=1 FLEXOPT_GPU=metal \
    FLEXOPT_REC_INTERP=cubic FLEXOPT_ROWS_CACHE=0 FLEXOPT_GPU_PROFILE=1 "$@" /usr/bin/time -l julia --project=. -t 8 dev/cutCells/run3D.jl $case --redo \
    > $LOG/$name 2>&1 || { echo "  FAILED, retried" >> $Q; env FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=lumped \
    FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$sch FLEXOPT_OPERATOR_CACHE=0 FLEXOPT_3D_DX=$dx CMAME_CFL=$cfl \
    FLEXOPT_MATRIX_FREE=1 FLEXOPT_GPU=metal FLEXOPT_REC_INTERP=cubic FLEXOPT_ROWS_CACHE=0 FLEXOPT_GPU_PROFILE=1 "$@" \
    /usr/bin/time -l julia --project=. -t 8 dev/cutCells/run3D.jl $case --redo > $LOG/$name 2>&1 || echo "  FAILED again" >> $Q; }; }
# 18 Dec 2026, 09:25: all nine runs again (device march with warm-up outside the timing, no per-step host sync, device initialisation timed apart; a run that crashes at start-up is retried once)
run flat3D OPT3 500 0.5 flex_dx500_cfl0.5_mfmetal.log
run flat3D OPT3 375 0.5 flex_dx375_cfl0.5_mfmetal.log
run flat3D OPT3 250 0.5 flex_dx250_cfl0.5_mfmetal.log
run flat3D OPT5 500 0.3 opt5_dx500_cfl0.3_mfmetal.log FLEXOPT_PREDICTOR=near27
run flat3D OPT5 375 0.3 opt5_dx375_cfl0.3_mfmetal.log FLEXOPT_PREDICTOR=near27
run layer3D OPT3 500 0.5 layer3D_OPT3_dx500_cfl0.5_harm_mfmetal.log FLEXOPT_MATERIAL_AVG=harmonic
run layer3D OPT3 375 0.5 layer3D_OPT3_dx375_cfl0.5_harm_mfmetal.log FLEXOPT_MATERIAL_AVG=harmonic
run layer3D OPT5 500 0.3 layer3D_OPT5_dx500_cfl0.3_harm_mfmetal.log FLEXOPT_MATERIAL_AVG=harmonic FLEXOPT_PREDICTOR=near27
run layer3D OPT5 375 0.3 layer3D_OPT5_dx375_cfl0.3_harm_mfmetal.log FLEXOPT_MATERIAL_AVG=harmonic FLEXOPT_PREDICTOR=near27
echo "[$(date +%T)] rows queue done" >> $Q
