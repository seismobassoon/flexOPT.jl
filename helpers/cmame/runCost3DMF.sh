#!/bin/bash
# helpers/cmame/runCost3DMF.sh (Claude-authored, 18 Dec 2026; owner: fig. 14 with the matrix-free
# operators and the GPU march, and the Cerjan velocity sponge): flat3D OPT3 500/375/250 m (CFL 0.5),
# OPT5 500/375 m (CFL 0.3, near27), then layer3D (Backus) OPT3 500/375, OPT5 500/375; tricubic
# receivers, Metal Float32, FLEXOPT_SPONGE=velocity (default).
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost3D; Q=$LOG/mf_queue.log
run() { local case=$1 sch=$2 dx=$3 cfl=$4 name=$5; shift 5
  echo "[$(date +%T)] $case $sch dx=$dx cfl=$cfl $*" >> $Q
  env FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$sch \
    FLEXOPT_OPERATOR_CACHE=0 FLEXOPT_3D_DX=$dx CMAME_CFL=$cfl FLEXOPT_MATRIX_FREE=1 FLEXOPT_GPU=metal \
    FLEXOPT_REC_INTERP=cubic "$@" /usr/bin/time -l julia --project=. -t 8 dev/cutCells/run3D.jl $case --redo \
    > $LOG/$name 2>&1 || echo "  FAILED" >> $Q; }
run flat3D OPT3 500 0.5 flex_dx500_cfl0.5_mfmetal.log
run flat3D OPT3 375 0.5 flex_dx375_cfl0.5_mfmetal.log
run flat3D OPT5 500 0.3 opt5_dx500_cfl0.3_mfmetal.log FLEXOPT_PREDICTOR=near27
run flat3D OPT5 375 0.3 opt5_dx375_cfl0.3_mfmetal.log FLEXOPT_PREDICTOR=near27
run flat3D OPT3 250 0.5 flex_dx250_cfl0.5_mfmetal.log
for s in "OPT3 500 0.5" "OPT3 375 0.5"; do set -- $s
  run layer3D $1 $2 $3 layer3D_$1_dx$2_cfl$3_harm_mfmetal.log FLEXOPT_MATERIAL_AVG=harmonic; done
for d in 500 375; do
  run layer3D OPT5 $d 0.3 layer3D_OPT5_dx${d}_cfl0.3_harm_mfmetal.log FLEXOPT_MATERIAL_AVG=harmonic FLEXOPT_PREDICTOR=near27; done
echo "[$(date +%T)] queue done" >> $Q
