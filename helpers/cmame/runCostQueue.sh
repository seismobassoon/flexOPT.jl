#!/bin/zsh
# helpers/cmame/runCostQueue.sh  (Claude-authored, Dec 2026)
# Cost vs SPECFEM2D: every run sequentially on this machine, after the 2-D benchmark has finished.
# SPECFEM2D runs go to data/specfem2d_benchmarks/ of THIS checkout (git-ignored) and their traces to
# dev/cutCells/outputs/references/ of this checkout (git-ignored); nothing of the main checkout is touched.
cd "$(dirname "$0")/../.."
LOG=helpers/cmame/outputs/cost/logs
mkdir -p $LOG
while pgrep -f "julia --project=. helpers/cmame/bench2D.jl" >/dev/null; do sleep 30; done
export SPECFEM2D_ROOT=/Users/nobuaki/Documents/Github/othersPackages/specfem2d
stamp() { echo "[$(date +%H:%M:%S)] $*" | tee -a $LOG/queue.log; }

for el in 2000 1000 500; do
  stamp "SPECFEM2D element $el"
  FLEXOPT_REDO_SPECFEM=1 FLEXOPT_SPECFEM_ELEMENT=$el julia --project=. dev/cutCells/specfemCases.jl tilt0 hill > $LOG/specfem_el$el.log 2>&1 || stamp "  FAILED"
done

run() {  # scheme dx case threads extra-env
  stamp "flexOPT $1 dx=$2 $3 threads=$4 $5"
  env FLEXOPT_CUT_SCHEME=$1 FLEXOPT_TILT_DX=$2 $5 julia --project=. --threads=$4 helpers/cmame/costFlexOPT.jl $3 > $LOG/flex_$1_$3_dx$2_t$4.log 2>&1 || stamp "  FAILED"
}
run OPT3 500 tilt0 8 CMAME_UNCACHED_RECIPE=1
run OPT3 500 hill 8
run OPT3 500 tilt0 1
run OPT3 375 tilt0 8
run OPT5 500 tilt0 8 CMAME_UNCACHED_RECIPE=1
run OPT5 500 hill 8
run OPT3 250 tilt0 8
run OPT5 375 tilt0 8
run OPT5 250 tilt0 8
stamp "queue done"
