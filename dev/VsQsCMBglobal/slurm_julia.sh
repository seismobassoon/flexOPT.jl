#!/bin/bash
# Run a flexOPT Julia script on a stella compute node (never on the login nodes stella*).
# From the repository root (sbatch must be called there: the log goes to dev/VsQsCMBglobal/tmp_log/, gitignored):
#   sbatch dev/VsQsCMBglobal/slurm_julia.sh                                  # = run.jl v1
#   sbatch dev/VsQsCMBglobal/slurm_julia.sh dev/VsQsCMBglobal/run.jl v1 --redo=disks
#   sbatch dev/VsQsCMBglobal/slurm_julia.sh dev/VsQsCMBglobal/cc_event.jl DATA_DIR SYNTH_DIR --out cc.csv
#   sbatch -p ncpu --time=1-00:00:00 dev/VsQsCMBglobal/slurm_julia.sh ...    # longer runs (ncpushort: 2 h max)
# Partitions (S-CAPAD guide): ncpushort 2 h, ncpu 2 d, ncpum 4 GB/core, ngpua*/ngpuah = GPU (not used:
# the 1-D spherical solvers are sparse LU on the CPU, and the recipes are built on the CPU by design).
#SBATCH --job-name=vsqs
#SBATCH --output=dev/VsQsCMBglobal/tmp_log/vsqs-%j.out
#SBATCH --partition=ncpushort
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=02:00:00

cd "$SLURM_SUBMIT_DIR"
mkdir -p dev/VsQsCMBglobal/tmp_log
echo "node $SLURM_NODELIST, cpus $SLURM_CPUS_PER_TASK, dir $(pwd), $(date)"
JULIA=${JULIA:-$HOME/.juliaup/bin/julia}
[ $# -eq 0 ] && set -- dev/VsQsCMBglobal/run.jl v1
"$JULIA" --project=. -t "${SLURM_CPUS_PER_TASK:-1}" "$@"
