#!/bin/bash
# helpers/cmame/runLayer3DQueue.sh (Claude-authored, 17 Dec 2026, owner's request): 3-D benchmark
# with heterogeneity and the free surface (layer3D: 4-km low-velocity layer over the half-space).
# SPECFEM3D 1 km (1 core) and 0.5 km (8 MPI, reference), then flexOPT OPT3 500/375 m (CFL 0.5)
# and OPT5 500 m (CFL 0.3, near27 predictor), lumped march, 2 corrections. One run at a time.
cd "$(dirname "$0")/../.."
export SPECFEM3D_ROOT=/Users/nobuaki/Documents/Github/othersPackages/specfem3d_build20261216
LOG=helpers/cmame/outputs/cost3D; Q=$LOG/layer3D_queue.log
sf() { echo "[$(date +%T)] specfem el=$1 np=$2" >> $Q
  FLEXOPT_SF3_ELEMENT=$1 FLEXOPT_SF3_NPROC=$2 julia --project=. dev/cutCells/specfem3DCases.jl layer3D \
    > $LOG/specfem3d_layer3D_el$1_np${2/,/x}.log 2>&1 || echo "  FAILED" >> $Q; }
fx() { echo "[$(date +%T)] flexOPT $1 dx=$2 cfl=$3 $4" >> $Q
  env FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$1 \
    FLEXOPT_OPERATOR_CACHE=0 FLEXOPT_3D_DX=$2 CMAME_CFL=$3 $4 \
    /usr/bin/time -l julia --project=. -t 8 dev/cutCells/run3D.jl layer3D --redo \
    > $LOG/layer3D_$1_dx$2_cfl$3.log 2>&1 || echo "  FAILED" >> $Q; }
fx OPT3 500 0.5
sf 1000 1,1
sf 500 4,2
fx OPT3 375 0.5
fx OPT5 500 0.3 FLEXOPT_PREDICTOR=near27
echo "[$(date +%T)] queue done" >> $Q
