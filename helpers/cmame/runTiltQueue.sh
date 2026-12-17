#!/bin/bash
# helpers/cmame/runTiltQueue.sh (Claude-authored, 17 Dec 2026): tilted planes 10/20/30 deg with the
# current code (lumped explicit march, 2 corrections), OPT3 and OPT5 cut cell, dx 500 m, for 4.6.
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost/logs; Q=$LOG/tilt_queue.log; mkdir -p $LOG
run() { echo "[$(date +%T)] $*" >> $Q; }
go() { run "$1 $2 dx=$3 cfl=$4"
  env FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$2 FLEXOPT_TILT_DX=$3 CMAME_CFL=$4 \
    julia --project=. --threads=8 helpers/cmame/costFlexOPT.jl $1 > $LOG/tilt_${1}_${2}_dx${3}.log 2>&1 || echo "  FAILED" >> $Q; }
for c in tilt10 tilt20 tilt30; do go $c OPT3 500 0.3,0.6; go $c OPT5 500 0.3,0.6; done
run "queue done"
