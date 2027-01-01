#!/bin/bash
# Catch-up of the failed data centres after each half-year of one family (catchup.py; Claude, 1 Jan 2027).   sbatch -d afterany:ARRAY_T ... --wrap "bash dev/cmbSGT/inv/catchNext.sh FAMILY ARRAY T"
# from the repository root on stella. Queues itself for task T + 1 first (not with LAST=T, nor for PKP, where autoUpdate.sh calls it before the gradient). New files only in cmb_precursors_catchup/FAMILY.
F=$1; R=$2; T=$3; source ~/venvs/cmb/bin/activate; for v in $(env | grep -o '^SLURM_[A-Z_0-9]*'); do unset $v; done; S=/gpfs/scratch/nobuaki; X=${CATCH:-$S/cmb_precursors_catchup}; mkdir -p $X/logs; N=$((T + 1)); P=dev/cmbSGT/inv
[ $F != PKP ] && [ $T -lt ${LAST:-49} ] && sbatch --parsable -p ncpu,ncpum -d afterany:${R}_$N -J inv_cat -c 1 --mem=4G -t 24:00:00 -o $X/logs/${F}_$N.log --wrap "bash $P/catchNext.sh $F $R $N"
Y=$((2025 - T / 2)); if [ $((T % 2)) = 0 ]; then a=$Y-07-01; z=$((Y + 1))-01-01; else a=$Y-01-01; z=$Y-07-01; fi
python -u $P/catchup.py $F $a $z $S/cmb_precursors_all/$F $X/$F /gpfs/users/nobuaki/github/flexOPT.jl/dev/seismology/global/cmbPrecursors/scripts/logs/cmb_${R}_$T.log; e=$?
echo "$(date '+%Y-%m-%d %H:%M') | $F | $a to $z | exit $e | $(grep -h -A99 "^$F $a" $X/logs/${F}_$T.log 2>/dev/null | grep 'events answered' | tr '\n' ';')" >> $X/CATCHUP.txt
