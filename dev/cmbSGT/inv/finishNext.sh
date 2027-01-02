#!/bin/bash
# Completes each half-year of SKS, SKKS or ScS when its download task ends (finishHalfYear.py; Claude, 1 Jan 2027): horizontals missing, events left by the time limit of 48 h, envelopes again.
#   sbatch -d afterany:ARRAY_T ... --wrap "bash dev/cmbSGT/inv/finishNext.sh FAMILY ARRAY T"   from the repository root on stella; queues itself for T + 1 first (not with LAST=T). T=y2000: the year 2000, once.
F=$1; R=$2; T=$3; source ~/venvs/cmb/bin/activate; for v in $(env | grep -o '^SLURM_[A-Z_0-9]*'); do unset $v; done; S=/gpfs/scratch/nobuaki/cmb_precursors_all; L=/gpfs/scratch/nobuaki/cmb_precursors_catchup/logs; P=dev/cmbSGT/inv
if [ $T = y2000 ]; then a=2000-01-01; z=2001-01-01; else N=$((T + 1))
  [ -z "$AGAIN" ] && [ $T -lt ${LAST:-49} ] && sbatch --parsable -p ncpu,ncpum -d afterany:${R}_$N -J inv_fin -c 4 --mem=24G -t 48:00:00 -o $L/finish_${F}_$N.log --wrap "bash $P/finishNext.sh $F $R $N"
  Y=$((2025 - T / 2)); if [ $((T % 2)) = 0 ]; then a=$Y-07-01; z=$((Y + 1))-01-01; else a=$Y-01-01; z=$Y-07-01; fi; fi
K=${AGAIN:-0}; f=$L/finish_${F}_$T.log; [ $K -gt 0 ] && f=$L/finish_${F}_${T}_again$K.log          # AGAIN: this half-year goes on (events left by the job before), no chain to the next one
DONEDIR=$L python -u $P/finishHalfYear.py $F $a $z $S/$F; e=$?
[ $e = 3 ] && [ $K -lt 8 ] && AGAIN=$((K + 1)) sbatch --parsable --export=ALL -p ncpu,ncpum -J inv_fin -c 4 --mem=24G -t 48:00:00 -o $L/finish_${F}_${T}_again$((K + 1)).log --wrap "bash $P/finishNext.sh $F $R $T"
echo "$(date '+%Y-%m-%d %H:%M') | finish $F | $a to $z | exit $e | $(grep -ac '^DONE' $f) events, $(grep -a '^DONE' $f | awk '{s += $5 - $3} END {print s + 0}') new traces, $(grep -ac '^ENV' $f) envelopes again, $(grep -ac '^FAILED' $f) failed" >> $L/../CATCHUP.txt
