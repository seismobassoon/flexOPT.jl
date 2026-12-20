#!/bin/bash
# helpers/cmame/runQuietTimes2D.sh (Claude, 20 Dec 2026): CPU timing reruns of the final 2-D version (as runGhost2DTimes.sh)
# for the runs made on a loaded machine; each run waits until the 1-min load is below 6 (at most 20 min). Waits for the 3-D times.
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost/logs; Q=$LOG/quiet2d_times.log
until grep -q "queue done" helpers/cmame/outputs/cost3D/ghost3d_times.log 2>/dev/null; do sleep 30; done
load1() { uptime | sed 's/.*averages: //' | awk '{print int($1)}'; }
go() { # case scheme dx
  for i in $(seq 1 40); do [ "$(load1)" -lt 6 ] && break; sleep 30; done
  echo "[$(date +%T)] $1 $2 dx=$3 cpu (load $(uptime | sed 's/.*averages: //'))" >> $Q
  env FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$2 FLEXOPT_TILT_DX=$3 CMAME_CFL=0.6 \
    FLEXOPT_REC_INTERP=cubic FLEXOPT_GHOST=1 FLEXOPT_GHOST_BAND=5 FLEXOPT_SRC_MOMENTS=1 FLEXOPT_GPU= \
    julia --project=. --threads=8 helpers/cmame/costFlexOPT.jl $1 > $LOG/gt_${1}_${2}_dx${3}_cpu.log 2>&1 || echo "  FAILED" >> $Q
}
go tilt0 OPT5 375; go tilt0 OPT5 250; go hill OPT5 500; go tilt0 OPT3 375; go tilt0 OPT3 250; go tilt0 OPT5 500
echo "[$(date +%T)] queue done" >> $Q
