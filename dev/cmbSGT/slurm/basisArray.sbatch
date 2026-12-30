#!/bin/bash
# sbatch --array=0-(N-1) dev/cmbSGT/slurm/basisArray.sbatch N key=value ...
#SBATCH -p ncpu
#SBATCH -t 12:00:00
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -o /gpfs/scratch/nobuaki/cmb_sgt/logs/%x_%A_%a.log
N=$1; shift
export OPENBLAS_NUM_THREADS=1
echo "$SLURM_JOB_NAME chunk $SLURM_ARRAY_TASK_ID/$N on $SLURM_NODELIST $(date): $*"
$HOME/.julia/juliaup/julia-1.12.7+0.x64.linux.gnu/bin/julia --project=. -t "$SLURM_CPUS_PER_TASK" dev/cmbSGT/run.jl basis nearRows=clippedFamily source=gamma omegai=1e-4 chunk=$SLURM_ARRAY_TASK_ID nchunk=$N "$@"
echo "exit $? $(date)"
