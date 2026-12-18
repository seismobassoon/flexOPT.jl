#!/bin/bash
# helpers/cmame/runLayer3DHarm.sh (Claude-authored, 18 Dec 2026): layer3D OPT3 500/375 m with the
# Backus (harmonic) average of the moduli over the cell of each node (FLEXOPT_MATERIAL_AVG=harmonic).
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost3D; Q=$LOG/layer3D_queue.log
fx() { echo "[$(date +%T)] flexOPT $1 dx=$2 cfl=$3 harmonic $4" >> $Q
  env FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$1 \
    FLEXOPT_OPERATOR_CACHE=0 FLEXOPT_3D_DX=$2 CMAME_CFL=$3 FLEXOPT_MATERIAL_AVG=harmonic $4 \
    /usr/bin/time -l julia --project=. -t 8 dev/cutCells/run3D.jl layer3D --redo \
    > $LOG/layer3D_$1_dx$2_cfl$3_harm.log 2>&1 || echo "  FAILED" >> $Q; }
fx OPT3 500 0.5
fx OPT3 375 0.5
echo "[$(date +%T)] harmonic done" >> $Q
