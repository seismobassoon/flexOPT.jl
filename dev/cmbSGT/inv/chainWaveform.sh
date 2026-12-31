#!/bin/bash
# Waveform gradient of the 2010 PKP precursors on stella, from the repository root:
#   bash dev/cmbSGT/inv/chainWaveform.sh "BASIS_JOBS" "REF_JOBS" DATA_JOB        (ids joined by ':')
I=/gpfs/scratch/nobuaki/cmb_inv/2010pkp; L="-o $I/logs/%x_%j.log"; V="source ~/venvs/cmb/bin/activate; python dev/cmbSGT/inv/plotGradient.py $I"
J="export OPENBLAS_NUM_THREADS=1; $HOME/.julia/juliaup/julia-1.12.7+0.x64.linux.gnu/bin/julia --project=. -t \$SLURM_CPUS_PER_TASK dev/cmbSGT/inv"
h=$(sbatch --parsable -p ncpu -d afterok:$3,afterany:$1:$2 -J inv_how -c 12 --mem=36G -t 2:00:00 $L --wrap "$J/figures.jl out=$I")
hp=$(sbatch --parsable -p ncpu -d afterok:$h -J inv_howP -c 2 --mem=6G -t 0:20:00 $L --wrap "$V howto")
t=$(sbatch --parsable -p ncpu -d afterany:$1 -J inv_fine -c 12 --mem=60G -t 4:00:00 $L --wrap "$J/run.jl tables set=fine out=$I")
c=$(sbatch --parsable -p ncpu -d afterok:$t:$3,afterany:$2 -J inv_test -c 8 --mem=24G -t 1:00:00 $L --wrap "$J/gradient.jl out=$I event=20100524T161829 maxtr=60 inject=17")
g=""; for n in 0 1 2 3 4 5 6 7; do g=$g:$(sbatch --parsable -p ncpu -d afterok:$t:$3,afterany:$2 -J inv_grad -c 12 --mem=24G -t 12:00:00 $L --wrap "$J/gradient.jl out=$I chunk=$n nchunk=8"); done
m=$(sbatch --parsable -p ncpu -d afterok$g -J inv_gmap -c 2 --mem=24G -t 1:00:00 $L --wrap "$V map")
echo "how $h $hp tables $t test $c gradient $g map $m"
