#!/bin/bash
# helpers/cmame/runTilt30Res.sh (Claude-authored, 17 Dec 2026, owner's OK): \todo of 4.6 —
# 30 deg plane, OPT5 cut cells at 375 / 250 m (resolution test of the shallow-line error) and
# OPT5 staircase (zigzag) at 500 m for the three planes; lumped march, 2 corrections, CFL 0.6.
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost/logs; Q=$LOG/tilt30res_queue.log; mkdir -p $LOG
run() { echo "[$(date +%T)] $*" >> $Q; }
go() { run "$1 $2 dx=$3 geom=$4"
  env FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$2 \
    FLEXOPT_TILT_DX=$3 FLEXOPT_CUT_GEOMETRY=$4 CMAME_CFL=0.6 \
    julia --project=. --threads=8 helpers/cmame/costFlexOPT.jl $1 > $LOG/tilt_${1}_${2}_dx${3}_${4}.log 2>&1 || echo "  FAILED" >> $Q; }
go tilt30 OPT5 375 cut; go tilt30 OPT5 250 cut
for c in tilt10 tilt20 tilt30; do go $c OPT5 500 zigzag; done
run "queue done"
