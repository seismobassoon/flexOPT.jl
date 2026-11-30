#!/usr/bin/env bash
# dev/cutCells/checkOperatorCache.sh -- validation of the volume-operator cache (perf step 1)
#
# Three --tiny runs of one 3-D case (default flat3D), from the flexOPT root:
#   1. FLEXOPT_OPERATOR_CACHE=0      operator built, no cache          -> reference traces
#   2. FLEXOPT_OPERATOR_CACHE=redo   operator built and written to disk
#   3. default                       operator read from data/operators/
# then checks that the traces of 2 and 3 are bit-identical to 1, and prints the timings.
#
#   FLEXOPT_CPU_RECIPE=1 bash dev/cutCells/checkOperatorCache.sh [case] [--small]
set -euo pipefail
CASE=${1:-flat3D}
SIZE=${2:---tiny}
cd "$(dirname "$0")/../.."
OUT=data/dev/cutCells/checkOperatorCache; mkdir -p "$OUT"
run() {  # $1 = label, $2 = FLEXOPT_OPERATOR_CACHE value
    echo "=== run $1 (FLEXOPT_OPERATOR_CACHE=$2)"
    FLEXOPT_OPERATOR_CACHE=$2 julia --project=. -t auto dev/cutCells/run3D.jl "$CASE" "$SIZE" --redo \
        | tee "$OUT/$1.log"
    f=$(grep -o 'data/dev/cutCells/run3D_[0-9a-f]*\.jld2' "$OUT/$1.log" | tail -1)
    cp "$f" "$OUT/$1.jld2"
}
run nocache 0
run build redo
run load 1
julia --project=. -e '
using JLD2
out = ARGS[1]
ref = load(joinpath(out, "nocache.jld2"))
ok = true
for lab in ("build", "load")
    r = load(joinpath(out, "$lab.jld2"))
    same = keys(r["traces"]) == keys(ref["traces"]) && all(keys(ref["traces"])) do k
        a, b = ref["traces"][k], r["traces"][k]
        a.u1 == b.u1 && a.u2 == b.u2 && a.un == b.un
    end
    same &= r["solverIterations"] == ref["solverIterations"]
    println(rpad(lab, 6), same ? " : traces and BiCGStab iterations bit-identical to the run without cache" :
        " : DIFFERENT from the run without cache")
    global ok &= same
end
ok || exit(1)' "$OUT"
echo "--- timings"
grep -h "volume operator" "$OUT"/nocache.log "$OUT"/build.log "$OUT"/load.log
