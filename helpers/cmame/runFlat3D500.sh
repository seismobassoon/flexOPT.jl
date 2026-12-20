#!/bin/bash
# helpers/cmame/runFlat3D500.sh (Claude, 20 Dec 2026): flat3D OPT3 500 m timing rerun (as runGhost3DTimes.sh); waits for runQuietTimes2D.sh.
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost3D
until grep -q "queue done" helpers/cmame/outputs/cost/logs/quiet2d_times.log 2>/dev/null; do sleep 30; done
echo "[$(date +%T)] flat3D OPT3 dx=500 (load $(uptime | sed 's/.*averages: //'))" >> $LOG/ghost3d_times.log
env FLEXOPT_PKG=1 FLEXOPT_CPU_RECIPE=1 FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=OPT3 \
  FLEXOPT_OPERATOR_CACHE=0 FLEXOPT_3D_DX=500 CMAME_CFL=0.3 FLEXOPT_MATRIX_FREE=1 FLEXOPT_GPU=metal \
  FLEXOPT_REC_INTERP=cubic FLEXOPT_GHOST=1 /usr/bin/time -l julia --project=. -t 8 dev/cutCells/run3D.jl flat3D --redo \
  > $LOG/flex_dx500_cfl0.3_mfmetal_ghost.log 2>&1
echo "[$(date +%T)] flat3D 500 done" >> $LOG/ghost3d_times.log
