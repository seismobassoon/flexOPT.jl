#!/bin/bash
# Half-years from the newest to the oldest, 2025 to 2001 (year 2000: all_years.sbatch, task 0). Per family:
#   sbatch --array=0-49%1 --export=ALL,FAM=PKP -J cmb_PKP newest_first.sbatch
# task t: year 2025 - t/2, July-December when t is even, January-June when odd.
#SBATCH -J cmb
#SBATCH -t 48:00:00
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -o logs/cmb_%A_%a.log
source ~/venvs/cmb/bin/activate
cd /gpfs/users/nobuaki/github/flexOPT.jl/dev/seismology/global/cmbPrecursors/scripts
T=$SLURM_ARRAY_TASK_ID; Y=$((2025 - T / 2)); OUT=/gpfs/scratch/nobuaki/cmb_precursors_all/$FAM
if [ $((T % 2)) -eq 0 ]; then A=$Y-07-01; Z=$((Y+1))-01-01; else A=$Y-01-01; Z=$Y-07-01; fi
echo "family $FAM: $A to $Z"
python download_precursors.py --family $FAM --start $A --end $Z --minmag 6 --outdir $OUT
python make_envelopes.py --family $FAM --outdir $OUT
du -sh $OUT
