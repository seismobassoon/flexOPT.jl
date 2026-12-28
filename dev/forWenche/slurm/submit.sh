#!/bin/bash
# dev/forWenche/slurm/submit.sh -- usage, from the repository root, on the login node:
#   bash dev/forWenche/slurm/submit.sh my_config.jl NDISKS NEVENTS
# NDISKS and NEVENTS are printed by step w0 (1 receiver + number of source depths; events).
# Edit the partition, the times and the memory first (memory of w2: see w0).
set -euo pipefail
CFG=$(realpath "$1"); ND=$2; NE=$3; ROOT=$(pwd)
PART=your_partition; DEPOT=${JULIA_DEPOT_PATH:?export JULIA_DEPOT_PATH first}
RUN="cd $ROOT && export JULIA_DEPOT_PATH=$DEPOT && julia +1.12 --project=. -t \$SLURM_CPUS_PER_TASK dev/forWenche/run.jl"
mkdir -p logs
j1=$(sbatch --parsable -p $PART -J sgt -c 32 --mem=64G -t 24:00:00 --array=1-$ND -o logs/w1_%a.out \
     --wrap "$RUN w1 --config=$CFG --job=\$SLURM_ARRAY_TASK_ID")
j2=$(sbatch --parsable -p $PART -J kernelA -c 32 --mem=64G -t 24:00:00 --array=1-$NE -o logs/w2_%a.out \
     --dependency=afterok:$j1 --wrap "$RUN w2 --config=$CFG --job=\$SLURM_ARRAY_TASK_ID")
echo "SGTs: job $j1; A: job $j2 (starts when all the SGTs are done). A job cut by its time limit resumes: submit again."
