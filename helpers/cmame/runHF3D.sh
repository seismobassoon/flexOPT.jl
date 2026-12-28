#!/bin/bash
# helpers/cmame/runHF3D.sh (Claude, 20 Dec 2026 evening): 3-D benchmark v2 (CMAME_3D_SET=hf, dev/cutCells/geometryCases3D.jl):
# Ricker 1 Hz, σ = 375 m, source at 3 km depth, box ±12 km, 4 s (N. Fuji: more phases, higher frequency, no absorbing-
# boundary trouble in the window). 1) SPECFEM3D references (8 MPI, not timed): 375 m elements (reference) and 500 m
# (check), flat and hill (mesh following the hill). 2) Timed runs, one at a time, 1-min load < 6: SPECFEM3D 1 core
# (1 km and 1.5 km elements), flexOPT flat (lumped explicit, GPU), flexOPT hill (implicit BiCGStab, CPU; explicit OPT3 as a test).
cd "$(dirname "$0")/../.."
export CMAME_3D_SET=hf SPECFEM3D_ROOT=/Users/nobuaki/Documents/Github/othersPackages/specfem3d
LOG=helpers/cmame/outputs/hf3D; Q=$LOG/queue.log; mkdir -p $LOG
load1() { uptime | sed 's/.*averages: //' | awk '{print int($1)}'; }
calm() { for i in $(seq 1 40); do [ "$(load1)" -lt 6 ] && break; sleep 30; done; }
sf() { local case=$1 el=$2 np=$3
  echo "[$(date +%T)] SPECFEM3D $case el=$el np=$np (load $(uptime | sed 's/.*averages: //'))" >> $Q
  env FLEXOPT_SF3_ELEMENT=$el FLEXOPT_SF3_NPROC=$np julia --project=. dev/cutCells/specfem3DCases.jl $case > $LOG/sf3_${case}_el${el}.log 2>&1 \
    || echo "  FAILED" >> $Q; }
fx() { local case=$1 sch=$2 dx=$3 march=$4; shift 4
  calm; echo "[$(date +%T)] flexOPT $case $sch dx=$dx $march $* (load $(uptime | sed 's/.*averages: //'))" >> $Q
  env FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=$march FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$sch \
    FLEXOPT_OPERATOR_CACHE=0 FLEXOPT_ROWS_CACHE=0 FLEXOPT_3D_DX=$dx CMAME_CFL=0.3 FLEXOPT_MATRIX_FREE=1 \
    FLEXOPT_REC_INTERP=cubic FLEXOPT_GHOST=1 "$@" /usr/bin/time -l julia --project=. -t 8 dev/cutCells/run3D.jl $case --redo \
    > $LOG/${case}_${sch}_dx${dx}_${march}.log 2>&1 || echo "  FAILED" >> $Q; }
# restart after the hill tail fix (21 Dec 00:30): RESUME=hill skips what is done
if [ "$RESUME" != "hill" ]; then
sf flat3D 375 4,2; sf flat3D 500 4,2; sf hill3D 375 4,2; sf hill3D 500 4,2
calm; sf flat3D 1000 1,1; calm; sf flat3D 1500 1,1; calm; sf hill3D 1000 1,1; calm; sf hill3D 1500 1,1
fi
GPU="FLEXOPT_GPU=metal"; P27="FLEXOPT_PREDICTOR=near27"
if [ "$RESUME" != "hill" ]; then
fx flat3D OPT3 500 lumped $GPU; fx flat3D OPT3 375 lumped $GPU; fx flat3D OPT3 250 lumped $GPU
fx flat3D OPT5 500 lumped $GPU $P27; fx flat3D OPT5 375 lumped $GPU $P27
fi
fx hill3D OPT3 500 bicgstab; fx hill3D OPT5 500 bicgstab; fx hill3D OPT3 375 bicgstab; fx hill3D OPT5 375 bicgstab
fx hill3D OPT3 250 bicgstab
fx hill3D OPT3 500 lumped $GPU
echo "[$(date +%T)] queue done" >> $Q
# SPECFEM3D hill again with the cut tail (h < 1 m), for exact consistency (after the layer queue)
until grep -q "layer queue done" $Q; do sleep 60; done
export FLEXOPT_REDO_SPECFEM=1
sf hill3D 375 4,2; sf hill3D 500 4,2; calm; sf hill3D 1000 1,1; calm; sf hill3D 1500 1,1
echo "[$(date +%T)] hill SPECFEM redo done" >> $Q
