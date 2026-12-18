#!/bin/bash
# helpers/cmame/runLayer3DQueue2.sh (Claude-authored, 18 Dec 2026): layer3D with the moduli averaged
# over the cell of each node (case3DModuli; the first runs sampled the material at the node, which
# puts the 500-m node on the interface in the half-space), then the SPECFEM3D 0.5 km reference
# (postponed: the machine was shared). Waits for runLayer3DQueue.sh.
cd "$(dirname "$0")/../.."
export SPECFEM3D_ROOT=/Users/nobuaki/Documents/Github/othersPackages/specfem3d_build20261216
LOG=helpers/cmame/outputs/cost3D; Q=$LOG/layer3D_queue.log
while ! grep -q "queue done" $Q; do sleep 20; done
fx() { echo "[$(date +%T)] flexOPT $1 dx=$2 cfl=$3 cell-averaged $4" >> $Q
  env FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$1 \
    FLEXOPT_OPERATOR_CACHE=0 FLEXOPT_3D_DX=$2 CMAME_CFL=$3 $4 \
    /usr/bin/time -l julia --project=. -t 8 dev/cutCells/run3D.jl layer3D --redo \
    > $LOG/layer3D_$1_dx$2_cfl$3_avg.log 2>&1 || echo "  FAILED" >> $Q; }
fx OPT3 500 0.5
fx OPT3 375 0.5
fx OPT5 500 0.3 FLEXOPT_PREDICTOR=near27
echo "[$(date +%T)] specfem el=500 np=4,2" >> $Q
FLEXOPT_REDO_SPECFEM=1 FLEXOPT_SF3_ELEMENT=500 FLEXOPT_SF3_NPROC=4,2 julia --project=. dev/cutCells/specfem3DCases.jl layer3D \
  > $LOG/specfem3d_layer3D_el500_np4x2.log 2>&1 || echo "  FAILED" >> $Q
echo "[$(date +%T)] queue2 done" >> $Q
