#!/bin/bash
# Run one Asama step on a stella compute node (never on the login nodes).
# From the repository root (the log goes to dev/asama_dec2026/outputs/slurm/, not in git; create that folder
# once before the first sbatch, SLURM opens the log before the script runs: mkdir -p dev/asama_dec2026/outputs/slurm):
#   sbatch dev/asama_dec2026/slurm_asama.sh wave tiny
#   sbatch -p ncpu --time=1-00:00:00 dev/asama_dec2026/slurm_asama.sh injection tiny     # longer runs (ncpushort: 2 h max)
#   sbatch --mem=120G dev/asama_dec2026/slurm_asama.sh freq tiny
# `model` and `stations` need the internet (GMT relief, CRUST1.0, NIED, the Hi-net list): run them on a
# machine that has it, or copy data/dev/asama_dec2026/ (and data/crust1.0, data/topoViaGMT) to stella first.
# Recipes are built on the CPU in Float64 (FLEXOPT_CPU_RECIPE=1), as on the Mac.
#SBATCH --job-name=asama
#SBATCH --output=dev/asama_dec2026/outputs/slurm/asama-%j.out
#SBATCH --partition=ncpushort
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=02:00:00

cd "$SLURM_SUBMIT_DIR"
mkdir -p dev/asama_dec2026/outputs/slurm
echo "node $SLURM_NODELIST, cpus $SLURM_CPUS_PER_TASK, dir $(pwd), $(date)"
JULIA=${JULIA:-$HOME/.juliaup/bin/julia}
[ $# -eq 0 ] && set -- wave tiny
FLEXOPT_CPU_RECIPE=1 "$JULIA" --project=. -t "${SLURM_CPUS_PER_TASK:-1}" dev/asama_dec2026/run.jl "$@"
