#!/bin/bash
# sbatch -J name -c N --mem=XG -t TIME dev/cmbSGT/inv/inv.sbatch stage key=value ...   (from the repository root on stella)
#SBATCH -p ncpu
#SBATCH -o /gpfs/scratch/nobuaki/cmb_inv/2010pkp/logs/%x_%j.log
export OPENBLAS_NUM_THREADS=1
echo "$SLURM_JOB_NAME $SLURM_JOB_ID on $SLURM_NODELIST $(date): $*"
$HOME/.julia/juliaup/julia-1.12.7+0.x64.linux.gnu/bin/julia --project=. -t "$SLURM_CPUS_PER_TASK" dev/cmbSGT/inv/run.jl "$@"
e=$?; echo "exit $e $(date)"; exit $e
