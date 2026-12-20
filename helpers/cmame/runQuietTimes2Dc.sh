#!/bin/bash
# helpers/cmame/runQuietTimes2Dc.sh (Claude, 20 Dec 2026): 2-D CPU timing runs, volume operator and ghost values built twice
# (FLEXOPT_TIME_TWICE=1: the second time, without the compilation of the first call), calm machine (load < 6).
# (dev/cutCells/tiltedPlane.jl), calm machine (load < 6); waits for runFinal3D.sh.
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost/logs; Q=$LOG/quiet2d_times.log

load1() { uptime | sed 's/.*averages: //' | awk '{print int($1)}'; }
go() { for i in $(seq 1 40); do [ "$(load1)" -lt 6 ] && break; sleep 30; done
  echo "[$(date +%T)] (c) $1 $2 dx=$3 cpu (load $(uptime | sed 's/.*averages: //'))" >> $Q
  env FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$2 FLEXOPT_TILT_DX=$3 CMAME_CFL=0.6 \
    FLEXOPT_REC_INTERP=cubic FLEXOPT_GHOST=1 FLEXOPT_GHOST_BAND=5 FLEXOPT_SRC_MOMENTS=1 FLEXOPT_GPU= FLEXOPT_TIME_TWICE=1 \
    julia --project=. --threads=8 helpers/cmame/costFlexOPT.jl $1 > $LOG/gt_${1}_${2}_dx${3}_cpu.log 2>&1 || echo "  FAILED" >> $Q; }
for s in OPT3 OPT5; do for d in 500 375 250; do go tilt0 $s $d; done; go hill $s 500; done
echo "[$(date +%T)] (c) queue done" >> $Q
