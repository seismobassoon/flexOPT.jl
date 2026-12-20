#!/bin/bash
# helpers/cmame/runCFLquiet.sh (Claude, 20 Dec 2026): the 2-D CFL 0.6 runs and 3-D CFL 0.3 runs, started only when
# no other julia computation runs on the machine (the first 2-D pass ran at load ~50, with the spherical25D runs of
# another session: timings unusable, kept in outputs/cost/loaded_cfl06_20261220). Ignores long-idle processes (0% CPU).
cd "$(dirname "$0")/../.."
busy() { ps -Ao pcpu,command | awk '/julia --project/ && !/awk/ && $1 > 20' | grep -q .; }
while busy; do sleep 60; done
echo "[$(date +%T)] machine quiet, load $(sysctl -n vm.loadavg)" >> helpers/cmame/outputs/cost/logs/cfl06_queue.log
sed -i '' 's/^/# /' helpers/cmame/outputs/cost/logs/cfl06_queue.log
helpers/cmame/runCFL06Queue.sh
helpers/cmame/runCFL3DSame.sh
