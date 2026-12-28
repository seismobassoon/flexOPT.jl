#!/bin/bash
# helpers/cmame/runHF3D_layer.sh (Claude, 20 Dec 2026): layer3D in the hf set (2.5 km layer, harmonic cell averages),
# after runHF3D.sh. Same conventions as runHF3D.sh.
cd "$(dirname "$0")/../.."
export CMAME_3D_SET=hf SPECFEM3D_ROOT=/Users/nobuaki/Documents/Github/othersPackages/specfem3d
LOG=helpers/cmame/outputs/hf3D; Q=$LOG/queue.log
until grep -q "queue done" $Q 2>/dev/null; do sleep 60; done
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
    FLEXOPT_REC_INTERP=cubic FLEXOPT_GHOST=1 FLEXOPT_MATERIAL_AVG=harmonic "$@" /usr/bin/time -l julia --project=. -t 8 dev/cutCells/run3D.jl $case --redo \
    > $LOG/${case}_${sch}_dx${dx}_${march}.log 2>&1 || echo "  FAILED" >> $Q; }
sf layer3D 375 4,2; sf layer3D 500 4,2; calm; sf layer3D 1000 1,1; calm; sf layer3D 1500 1,1
GPU="FLEXOPT_GPU=metal"; P27="FLEXOPT_PREDICTOR=near27"
fx layer3D OPT3 500 lumped $GPU; fx layer3D OPT3 375 lumped $GPU; fx layer3D OPT3 250 lumped $GPU
fx layer3D OPT5 500 lumped $GPU $P27; fx layer3D OPT5 375 lumped $GPU $P27
echo "[$(date +%T)] layer queue done" >> $Q
