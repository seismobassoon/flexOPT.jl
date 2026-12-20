#!/bin/bash
# helpers/cmame/runGhost2DTimes.sh (Claude, 20 Dec 2026): 2-D timing runs for Fig. 15–17 / Table 7 with the final
# version (σ·n = 0 ghosts band 5, cubic receivers, source weights with corrected moments, k = 2, CFL 0.6), CPU 8 threads and Metal. Waits for the 3-D queue.
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost/logs; Q=$LOG/ghost2d_times.log
until grep -q "queue done" helpers/cmame/outputs/cost3D/ghost3d_queue.log 2>/dev/null; do sleep 30; done
go() { # case scheme dx gpu(""|metal)
  echo "[$(date +%T)] $1 $2 dx=$3 gpu=$4 (load $(uptime | sed 's/.*averages: //'))" >> $Q
  env FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=$2 FLEXOPT_TILT_DX=$3 CMAME_CFL=0.6 \
    FLEXOPT_REC_INTERP=cubic FLEXOPT_GHOST=1 FLEXOPT_GHOST_BAND=5 FLEXOPT_SRC_MOMENTS=1 FLEXOPT_GPU=$4 \
    julia --project=. --threads=8 helpers/cmame/costFlexOPT.jl $1 > $LOG/gt_${1}_${2}_dx${3}_${4:-cpu}.log 2>&1 || echo "  FAILED" >> $Q
}
for g in metal ""; do
  for s in OPT3 OPT5; do for d in 500 375 250; do go tilt0 $s $d "$g"; done; go hill $s 500 "$g"; done
done
echo "[$(date +%T)] queue done" >> $Q
