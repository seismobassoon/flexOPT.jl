#!/bin/bash
# helpers/cmame/runCFL3DSame.sh (Claude, 20 Dec 2026): 3-D runs of Fig. 14/16 at one CFL for all schemes
# (Nobu, 20 Dec: same CFL everywhere). OPT5 (near27) runs at CFL 0.3, so OPT3 is rerun at 0.3:
# flat3D 500/375/250 m and layer3D (harmonic) 500/375 m; matrix-free, Metal Float32, tricubic receivers,
# as runCost3DMF.sh. Waits for the 2-D queue runCFL06Queue.sh (one GPU).
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost3D; Q=$LOG/cfl3d_queue.log
until grep -q "queue done" helpers/cmame/outputs/cost/logs/cfl06_queue.log 2>/dev/null; do sleep 30; done
run() { local case=$1 sch=$2 dx=$3 cfl=$4 name=$5; shift 5
  echo "[$(date +%T)] $case $sch dx=$dx cfl=$cfl $*" >> $Q
  env FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$sch \
    FLEXOPT_OPERATOR_CACHE=0 FLEXOPT_3D_DX=$dx CMAME_CFL=$cfl FLEXOPT_MATRIX_FREE=1 FLEXOPT_GPU=metal \
    FLEXOPT_REC_INTERP=cubic "$@" /usr/bin/time -l julia --project=. -t 8 dev/cutCells/run3D.jl $case --redo \
    > $LOG/$name 2>&1 || echo "  FAILED" >> $Q; }
run flat3D OPT3 500 0.3 flex_dx500_cfl0.3_mfmetal.log
run flat3D OPT3 375 0.3 flex_dx375_cfl0.3_mfmetal.log
run flat3D OPT3 250 0.3 flex_dx250_cfl0.3_mfmetal.log
run layer3D OPT3 500 0.3 layer3D_OPT3_dx500_cfl0.3_harm_mfmetal.log FLEXOPT_MATERIAL_AVG=harmonic
run layer3D OPT3 375 0.3 layer3D_OPT3_dx375_cfl0.3_harm_mfmetal.log FLEXOPT_MATERIAL_AVG=harmonic
echo "[$(date +%T)] queue done" >> $Q
