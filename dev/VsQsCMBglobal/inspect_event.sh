#!/bin/bash
# Read-only inspection of one event across the dataset folders on stella.
# Changes nothing. Usage:
#   bash inspect_event.sh /path/to/DISK_juillet_2025 evdp400b 20160527_0408 > inspect_out.txt 2>&1
if [ $# -lt 1 ]; then echo "usage: bash inspect_event.sh /path/to/DISK_juillet_2025 [evdp400b] [20160527_0408]"; exit 1; fi
ROOT=$1; BIN=${2:-evdp400b}; EV=${3:-20160527_0408}
REPO=$(cd "$(dirname "$0")/../.." && pwd)
[ -d "$ROOT/cmbdff.cp1" ] || echo "WARNING: $ROOT/cmbdff.cp1 not found -- is ROOT the DISK_juillet_2025 folder?"
echo "== ROOT=$ROOT  BIN=$BIN  EV=$EV"; date; hostname
for d in cmbdff.cp1 cmbdff.cp0 axisem.cp0.cp lm22.cp0 asem_lm22.cp0; do
  p="$ROOT/$d/$BIN/$EV"
  echo; echo "################ $d"
  ls "$ROOT/$d" 2>/dev/null | head -5
  if [ -d "$p" ]; then
    echo "-- $p : $(ls "$p" | wc -l) entries"; ls -la "$p" | head -25
    sub=$(find "$p" -mindepth 1 -maxdepth 1 -type d | head -1)
    [ -n "$sub" ] && { echo "-- first subdir $sub"; ls -la "$sub" | head -15; }
    f=$(find "$p" -type f | head -1); echo "-- first file: $f"; file "$f" 2>/dev/null
    if command -v saclst >/dev/null; then
      find "$p" -type f | head -6 | xargs saclst knetwk kstnm kcmpnm npts delta b e o a t0 t1 t2 kt0 kt1 gcarc az baz evdp idep f
    else echo "(saclst not found)"; fi
  else
    echo "-- $p does not exist; event-like entries:"; find "$ROOT/$d" -maxdepth 3 -name "$EV*" 2>/dev/null | head -5
  fi
done
echo; echo "################ scardec"; ls "$ROOT/scardec" | head; find "$ROOT/scardec" -maxdepth 3 -name "*${EV:0:8}*" | head -10
echo; echo "################ readme-like files"; find "$ROOT" -maxdepth 2 \( -iname "*read*" -o -iname "*.txt" \) | head
echo; echo "################ julia / flexOPT"
which julia && julia --version
echo "flexOPT repo: $REPO"; (cd "$REPO" && git log --oneline -1)
julia --project="$REPO" -e 'using Pkg; Pkg.status()' 2>&1 | head -30
