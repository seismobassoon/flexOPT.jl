#!/bin/bash
# sbatch [options] dev/cmbSGT/slurm/sgt.sbatch STAGE key=value ...   (stella, from the repository root)
#SBATCH -J sgt
#SBATCH -p ncpushort
#SBATCH -t 2:00:00
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -o /gpfs/scratch/nobuaki/cmb_sgt/logs/%x_%j.log
JULIA=${JULIA:-$HOME/.julia/juliaup/julia-1.12.7+0.x64.linux.gnu/bin/julia}
echo "$SLURM_JOB_NAME $SLURM_JOB_ID on $SLURM_NODELIST, $SLURM_CPUS_PER_TASK cpus, $(date): $*"
export OPENBLAS_NUM_THREADS=1
"$JULIA" --project=. -t "$SLURM_CPUS_PER_TASK" dev/cmbSGT/run.jl "$@"
rc=$?; echo "exit $rc $(date)"; exit $rc
