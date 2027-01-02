#!/bin/bash
# PcP at 30-70 deg, half-years from the newest (2025) to the oldest (2001), same pipeline as newest_first.sbatch (Claude, 2 Jan 2027). NOT STARTED: waits for the yes of N. Fuji.
#   mkdir -p /gpfs/scratch/nobuaki/cmb_inv/PcP_far/logs; sbatch --array=0-49%1 pcpFar.sbatch
# Copy of the scripts with PcP at 30-70 deg (made by the first task). Data: cmb_precursors_all/PcP_far/PcP. The S/N test of make_envelopes.py takes its noise 110-30 s before PcP, where P arrives beyond about 50 deg: envelopes to be made again with another noise window.
#SBATCH -p ncpu,ncpum -J cmb_PcPfar -t 48:00:00 -c 4 --mem=16G
#SBATCH -o /gpfs/scratch/nobuaki/cmb_inv/PcP_far/logs/far_%A_%a.log
source ~/venvs/cmb/bin/activate; S=/gpfs/users/nobuaki/github/flexOPT.jl/dev/seismology/global/cmbPrecursors/scripts; C=/gpfs/scratch/nobuaki/cmb_inv/PcP_far/scripts; OUT=${OUT:-/gpfs/scratch/nobuaki/cmb_precursors_all/PcP_far}
mkdir -p $C; cp $S/{phases,download_precursors,make_envelopes}.py $C/; sed -i 's/ref=\["PcP"\], dist=(5.0, 30.0)/ref=["PcP"], dist=(30.0, 70.0)/' $C/phases.py; cd $C; grep -q 'ref=\["PcP"\], dist=(30.0, 70.0)' phases.py || { echo "phases.py: distance of PcP not changed"; exit 1; }
T=$SLURM_ARRAY_TASK_ID; Y=$((2025 - T / 2)); if [ $((T % 2)) -eq 0 ]; then A=$Y-07-01; Z=$((Y + 1))-01-01; else A=$Y-01-01; Z=$Y-07-01; fi
echo "PcP 30-70 deg: $A to $Z"; python -u download_precursors.py --family PcP --start $A --end $Z --minmag 6 --outdir $OUT $DRY; [ -n "$DRY" ] || python -u make_envelopes.py --family PcP --outdir $OUT
