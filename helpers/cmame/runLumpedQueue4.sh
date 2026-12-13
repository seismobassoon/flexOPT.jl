#!/bin/bash
# helpers/cmame/runLumpedQueue4.sh (Claude-authored): OPT5 Δx=250 lumped k=2 at smaller CFL; set-up profile (after queue 3).
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost/logs
until grep -q "queue done" $LOG/lumped_queue3.log 2>/dev/null; do sleep 20; done
echo "[$(date +%T)] lumped k=2 OPT5 dx=250 cfl=0.6,0.45" >> $LOG/lumped_queue4.log
env FLEXOPT_MARCH=lumped FLEXOPT_CORRECTIONS=2 FLEXOPT_CUT_SCHEME=OPT5 FLEXOPT_TILT_DX=250 CMAME_CFL=0.6,0.45 \
  julia --project=. --threads=8 helpers/cmame/costFlexOPT.jl tilt0 > $LOG/q4_lumped2_OPT5_dx250.log 2>&1 || echo "  FAILED" >> $LOG/lumped_queue4.log
echo "[$(date +%T)] profile set-up OPT5 dx=500" >> $LOG/lumped_queue4.log
env CMAME_PROFILE_SETUP=1 FLEXOPT_CUT_SCHEME=OPT5 FLEXOPT_TILT_DX=500 \
  julia --project=. --threads=8 helpers/cmame/profileCutCell.jl tilt0 > $LOG/profile_setup_OPT5.log 2>&1 || echo "  FAILED" >> $LOG/lumped_queue4.log
echo "[$(date +%T)] queue done" >> $LOG/lumped_queue4.log
