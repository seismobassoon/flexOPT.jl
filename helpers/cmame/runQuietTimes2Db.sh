#!/bin/bash
# helpers/cmame/runQuietTimes2Db.sh (Claude, 20 Dec 2026): 2-D CPU timing runs with the volume-operator time printed
# (dev/cutCells/tiltedPlane.jl), calm machine (load < 6); waits for runFinal3D.sh.
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost/logs; Q=$LOG/quiet2d_times.log
until grep -q "queue done" helpers/cmame/outputs/cost3D/final3d_times.log 2>/dev/null; do sleep 30; done
# flat3D OPT5 375 m again: the first final run had the test option FLEXOPT_P27_GHOST on by default
L3=helpers/cmame/outputs/cost3D
echo "[$(date +%T)] flat3D OPT5 dx=375 (rerun, near27 as in the paper)" >> $L3/final3d_times.log
env FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=OPT5 \
  FLEXOPT_OPERATOR_CACHE=0 FLEXOPT_ROWS_CACHE=0 FLEXOPT_3D_DX=375 CMAME_CFL=0.3 FLEXOPT_MATRIX_FREE=1 FLEXOPT_GPU=metal \
  FLEXOPT_REC_INTERP=cubic FLEXOPT_GHOST=1 FLEXOPT_PREDICTOR=near27 /usr/bin/time -l julia --project=. -t 8 dev/cutCells/run3D.jl flat3D --redo \
  > $L3/opt5_dx375_cfl0.3_mfmetal_ghost.log 2>&1
load1() { uptime | sed 's/.*averages: //' | awk '{print int($1)}'; }
go() { for i in $(seq 1 40); do [ "$(load1)" -lt 6 ] && break; sleep 30; done
  echo "[$(date +%T)] (b) $1 $2 dx=$3 cpu (load $(uptime | sed 's/.*averages: //'))" >> $Q
  env FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$2 FLEXOPT_TILT_DX=$3 CMAME_CFL=0.6 \
    FLEXOPT_REC_INTERP=cubic FLEXOPT_GHOST=1 FLEXOPT_GHOST_BAND=5 FLEXOPT_SRC_MOMENTS=1 FLEXOPT_GPU= \
    julia --project=. --threads=8 helpers/cmame/costFlexOPT.jl $1 > $LOG/gt_${1}_${2}_dx${3}_cpu.log 2>&1 || echo "  FAILED" >> $Q; }
for s in OPT3 OPT5; do for d in 500 375 250; do go tilt0 $s $d; done; go hill $s 500; done
echo "[$(date +%T)] (b) queue done" >> $Q
