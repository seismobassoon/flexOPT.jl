#!/bin/bash
# helpers/cmame/runPh3Drest.sh (Claude, 21 Dec 2026): rest of runPh3D.sh / runPh3Dfine.sh after the interruption of 09:43. Start detached:
#   nohup helpers/cmame/runPh3Drest.sh > /dev/null 2>&1 &
cd "$(dirname "$0")/../.."
export CMAME_3D_SET=ph SPECFEM3D_ROOT=${SPECFEM3D_ROOT:-/Users/nobuaki/Documents/Github/othersPackages/specfem3d}
LOG=helpers/cmame/outputs/ph3D; Q=$LOG/queue.log; mkdir -p $LOG
load1() { uptime | sed 's/.*averages: //' | awk '{print int($1)}'; }
calm() { for i in $(seq 1 40); do [ "$(load1)" -lt 4 ] && break; sleep 30; done; }
say() { echo "[$(date +%T)] $* (load $(uptime | sed 's/.*averages: //'))" >> $Q; }
sf() { say "SPECFEM3D $1 el=$2 np=$3"
  FLEXOPT_REDO_SPECFEM=1 FLEXOPT_SF3_ELEMENT=$2 FLEXOPT_SF3_NPROC=$3 julia --project=. dev/cutCells/specfem3DCases.jl $1 > $LOG/sf3_$1_el$2.log 2>&1 || echo "  FAILED" >> $Q; }
fx() { local case=$1 sch=$2 dx=$3 march=$4; shift 4; calm; say "flexOPT $case $sch dx=$dx $march $*"
  env FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=$march FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$sch \
    FLEXOPT_OPERATOR_CACHE=0 FLEXOPT_ROWS_CACHE=0 FLEXOPT_3D_DX=$dx CMAME_CFL=0.3 FLEXOPT_MATRIX_FREE=1 \
    FLEXOPT_REC_INTERP=cubic FLEXOPT_GHOST=1 FLEXOPT_ROWS_RECIPE=1 FLEXOPT_MATERIAL_AVG=harmonic "$@" \
    /usr/bin/time -l julia --project=. -t 8 dev/cutCells/run3D.jl $case --redo > $LOG/${case}_${sch}_dx${dx}_${march}.log 2>&1 || echo "  FAILED" >> $Q; }
G="FLEXOPT_GPU=metal"; N="FLEXOPT_PREDICTOR=near27"
while pgrep -f "dev/cutCells/run3D.jl|nitsche3D/test3D.jl" > /dev/null; do sleep 10; done
fx layer3D OPT5 375 lumped $G $N
for dx in 500 375 250; do fx hill3D OPT3 $dx bicgstab; done
fx hill3D OPT5 500 bicgstab; fx hill3D OPT5 375 bicgstab
say "main runs done"
fx hill3D OPT5 250 bicgstab
for c in flat3D layer3D; do fx $c OPT5 250 lumped $G $N; done
fx hill3D OPT3 187.5 bicgstab
for c in flat3D layer3D; do fx $c OPT3 125 lumped $G; done
say "queue done"
