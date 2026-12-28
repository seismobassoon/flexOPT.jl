#!/bin/bash
# helpers/cmame/runPh3D.sh (Claude, 21 Dec 2026): 3-D benchmark with separated phases (CMAME_3D_SET=ph,
# dev/cutCells/geometryCases3D.jl; N. Fuji: "show benchmarks where one sees P, S, ..."). Same conventions as runHF3D.sh.
# Stage 1: references SPECFEM3D 0.5 km (8 MPI, not timed). Stage 2 (one run at a time, 1-min load < 4 or 20 min of
# waiting; the load is written in queue.log): SPECFEM3D 1 core, flexOPT flat and layer (GPU), hill (implicit, 8 threads).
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
if [ "$1" = refs ]; then for c in flat3D layer3D hill3D; do sf $c 500 4,2; done; say "references done"; exit; fi
# SKIP="flat3D_1500 ...": SPECFEM3D runs already timed
for c in flat3D layer3D hill3D; do for el in 1500 1000; do [[ " $SKIP " == *" ${c}_$el "* ]] && continue; calm; sf $c $el 1,1; done; done
G="FLEXOPT_GPU=metal"; N="FLEXOPT_PREDICTOR=near27"
for c in flat3D layer3D; do
  for dx in 500 375 250 187.5; do fx $c OPT3 $dx lumped $G; done
  for dx in 500 375; do fx $c OPT5 $dx lumped $G $N; done
done
for dx in 500 375 250; do fx hill3D OPT3 $dx bicgstab; done
fx hill3D OPT5 500 bicgstab; fx hill3D OPT5 375 bicgstab
say "main runs done"
# finer OPT3 (N. Fuji, 21 Dec: more accuracy with OPT3 in the table and the waveforms)
for c in flat3D layer3D; do fx $c OPT3 125 lumped $G; done
fx hill3D OPT3 187.5 bicgstab
say "queue done"
