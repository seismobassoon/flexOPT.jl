#!/usr/bin/env bash
# dev/rawil_dec2026/runAll.sh -- the run sequence of README.md "Status and plan", with one log per step
# (bash, not zsh: run it as `bash dev/rawil_dec2026/runAll.sh <part>` from the flexOPT root).
#   part1  whole box, OPT3 time, cut + zigzag, step3 + compare (source fixed, v3)
#   part2  sub-box: SPECFEM3D + frequency-domain self-check (RAWIL_FREQ_CHECK=1)
#   part3  sub-box: OPT3/OPT5 × cut/zigzag × time/frequency, then compare
set -euo pipefail
cd "$(dirname "$0")/../.."
L=dev/rawil_dec2026/outputs; mkdir -p "$L"
export FLEXOPT_CPU_RECIPE=1
run() { local log="$1"; shift; echo "== $(date +%H:%M) $* -> $L/$log"; julia --project=. -t auto dev/rawil_dec2026/run.jl "$@" 2>&1 | tee "$L/$log"; }
SUB=2572,2632,1106,1166,-30
case "${1:-part1}" in
part1)
  unset RAWIL_SUBBOX   # whole box, even if the shell still exports a sub-box
  RAWIL_GEOMETRY=cut    run step2_tiny_OPT3_cut.log    step2 tiny
  RAWIL_GEOMETRY=zigzag run step2_tiny_OPT3_zigzag.log step2 tiny
  RAWIL_GEOMETRY=cut    run step3_tiny_OPT3_cut.log    step3 tiny
  RAWIL_GEOMETRY=zigzag run step3_tiny_OPT3_zigzag.log step3 tiny
  run compare_tiny.log compare tiny ;;
part2)
  export RAWIL_SUBBOX=$SUB
  run specfem_sub.log specfem tiny
  RAWIL_FREQ_CHECK=1 run freqcheck_sub_OPT3.log freq tiny ;;
part3)
  export RAWIL_SUBBOX=$SUB
  for S in OPT3 OPT5; do for G in cut zigzag; do
    FLEXOPT_CUT_SCHEME=$S RAWIL_GEOMETRY=$G run step2_sub_${S}_${G}.log step2 tiny
    FLEXOPT_CUT_SCHEME=$S RAWIL_GEOMETRY=$G run step3_sub_${S}_${G}.log step3 tiny
    FLEXOPT_CUT_SCHEME=$S RAWIL_GEOMETRY=$G run freq_sub_${S}_${G}.log  freq tiny
  done; done
  run compare_sub.log compare tiny ;;
test_sub)
  export RAWIL_SUBBOX=$SUB
  RAWIL_GEOMETRY=cut run step2_sub_OPT3_cut.log step2 tiny
  RAWIL_GEOMETRY=cut run step3_sub_OPT3_cut.log step3 tiny
  run compare_sub.log compare tiny
  RAWIL_FREQ_CHECK=1 run freqcheck_sub_OPT3.log freq tiny ;;
compare_sub)
  export RAWIL_SUBBOX=$SUB
  run compare_sub.log compare tiny ;;
*) echo "usage: bash dev/rawil_dec2026/runAll.sh part1|part2|part3|test_sub|compare_sub"; exit 1 ;;
esac
