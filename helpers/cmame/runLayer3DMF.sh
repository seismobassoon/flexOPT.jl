#!/bin/bash
# helpers/cmame/runLayer3DMF.sh (Claude-authored, 18 Dec 2026; owner: layer3D to be redone after the
# matrix-free / GPU change): layer3D, Backus (harmonic) cell average, matrix-free operators, march on
# Metal (Float32), tricubic receivers; OPT3 500/375 m (CFL 0.5), OPT5 500/375 m (CFL 0.3, near27).
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost3D; Q=$LOG/layer3D_queue.log
fx() { echo "[$(date +%T)] flexOPT $1 dx=$2 cfl=$3 harmonic matrix-free metal cubic-rec $4" >> $Q
  env FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$1 \
    FLEXOPT_OPERATOR_CACHE=0 FLEXOPT_3D_DX=$2 CMAME_CFL=$3 FLEXOPT_MATERIAL_AVG=harmonic \
    FLEXOPT_MATRIX_FREE=1 FLEXOPT_GPU=metal FLEXOPT_REC_INTERP=cubic $4 \
    /usr/bin/time -l julia --project=. -t 8 dev/cutCells/run3D.jl layer3D --redo \
    > $LOG/layer3D_$1_dx$2_cfl$3_harm_mfmetal.log 2>&1 || echo "  FAILED" >> $Q; }
fx OPT3 500 0.5
fx OPT3 375 0.5
fx OPT5 500 0.3 FLEXOPT_PREDICTOR=near27
fx OPT5 375 0.3 FLEXOPT_PREDICTOR=near27
echo "[$(date +%T)] matrix-free queue done" >> $Q
