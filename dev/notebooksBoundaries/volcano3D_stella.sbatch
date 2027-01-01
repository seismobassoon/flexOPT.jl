#!/bin/bash
# dev/notebooksBoundaries/volcano3D_stella.sbatch -- OPT5 (or OPT7, trial) on the 3-D Kirishima or Aso of volcano3D.jl, on a stella ncpum node
# 1. on a machine with the NIED files (writes the model, computes nothing): MODEL=Kirishima.jld2 SCHEMES="" julia --project=. dev/notebooksBoundaries/volcano3D.jl Kirishima
# 2. copy Kirishima.jld2, and Kirishima_OPT3.jld2, Kirishima_SPECFEM.jld2 to compare with, to $OUTPUT on stella
# 3. from the root of the clone: OUTPUT=/gpfs/scratch/nobuaki/volcano3D SCHEMES=OPT5 sbatch dev/notebooksBoundaries/volcano3D_stella.sbatch Kirishima
#    SPECFEM3D: SCHEMES=SPECFEM LABEL=_el200_m16 ELEMENT=200 MARGIN=16000 REFINE=4 SPECFEM3D_NPROC=8,8 SPECFEM3D_ROOT=... sbatch --cpus-per-task=64 --mem=400G ...
#    (SPECFEM3D_MPIRUN: the mpirun it was compiled with; "mpirun --oversubscribe --bind-to none" inside a one-task job)
# Check --mem against the peak that the small case prints before a full one. Cores: 8, 16, 32 or 64 (processors of 64).
#SBATCH --job-name=volcano3D
#SBATCH --partition=ncpum
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=300G
#SBATCH --time=12:00:00
#SBATCH --output=volcano3D-%j.out
set -eu
unset LD_LIBRARY_PATH                      # the Intel MPI loaded at login breaks Julia 1.13
export PATH=$HOME/.juliaup/bin:$PATH
volcano=${1:-Kirishima}
export OUTPUT=${OUTPUT:-/gpfs/scratch/nobuaki/volcano3D} SCHEMES=${SCHEMES:-OPT5} OPENBLAS_NUM_THREADS=1
export SPECFEM_RUNS=${SPECFEM_RUNS:-$OUTPUT/specfem_runs}
export MODEL=${MODEL:-$OUTPUT/$volcano.jld2}
[ -f "$MODEL" ] || { echo "no model $MODEL: see step 1"; exit 1; }
julia +1.13 -t "${SLURM_CPUS_PER_TASK:-8}" --project=. dev/notebooksBoundaries/volcano3D.jl "$volcano"
