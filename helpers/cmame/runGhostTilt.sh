#!/bin/bash
# helpers/cmame/runGhostTilt.sh (Claude, 20 Dec 2026): tilted planes of Fig. topo2D with the ghosts (errors only),
# CPU 8 threads, CFL 0.6, cubic receivers, k = 2. Waits for runGhost2DTimes.sh.
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost/logs; Q=$LOG/ghost_tilt.log
until grep -q "queue done" $LOG/ghost2d_times.log 2>/dev/null; do sleep 30; done
go() { echo "[$(date +%T)] $1 $2 dx=$3" >> $Q
  env FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$2 FLEXOPT_TILT_DX=$3 CMAME_CFL=0.6 \
    FLEXOPT_REC_INTERP=cubic FLEXOPT_GHOST=1 FLEXOPT_GHOST_BAND=5 FLEXOPT_SRC_MOMENTS=1 \
    julia --project=. --threads=8 helpers/cmame/costFlexOPT.jl $1 > $LOG/gtilt_${1}_${2}_dx${3}.log 2>&1 || echo "  FAILED" >> $Q; }
for s in OPT5 OPT3; do for t in tilt10 tilt20 tilt30; do go $t $s 500; done; done
go tilt30 OPT5 375; go tilt30 OPT5 250
echo "[$(date +%T)] queue done" >> $Q
