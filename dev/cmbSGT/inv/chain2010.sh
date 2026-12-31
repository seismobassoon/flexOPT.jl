#!/bin/bash
# Whole 2010 PKP inversion on stella, from the repository root:  bash dev/cmbSGT/inv/chain2010.sh "BASIS_JOBS" "REF_JOBS"   (ids joined by ':')
I=/gpfs/scratch/nobuaki/cmb_inv/2010pkp; s=dev/cmbSGT/inv/inv.sbatch; V="source ~/venvs/cmb/bin/activate"
t=$(sbatch --parsable -d afterany:$1 -J inv_tab -c 12 --mem=48G -t 4:00:00 $s tables)
# events converted by the 2010 job, then those of the early conversion for the events it has not reached
d=$(sbatch --parsable -d afterok:$t -p ncpushort -J inv_data -c 1 --mem=4G -t 0:30:00 -o $I/logs/%x_%j.log --wrap "$V; mkdir -p $I/h5; ln -sf /gpfs/scratch/nobuaki/cmb_precursors_2010early/envelopes_fixed/*.h5 $I/h5/; ls /gpfs/scratch/nobuaki/cmb_precursors/PKP/envelopes/*.h5 >/dev/null 2>&1 && ln -sf /gpfs/scratch/nobuaki/cmb_precursors/PKP/envelopes/*.h5 $I/h5/; python dev/cmbSGT/inv/prepareData.py $I/h5 $I/moment_tensors.csv $I/data")
k=""; for c in 0 1 2 3; do k=$k:$(sbatch --parsable -d afterok:$d:$2 -J inv_ker -c 12 --mem=12G -t 6:00:00 $s kernels chunk=$c nchunk=4); done
v=$(sbatch --parsable -d afterok$k -J inv_map -c 12 --mem=24G -t 3:00:00 -o $I/logs/%x_%j.log --wrap "$V; export OPENBLAS_NUM_THREADS=12 OMP_NUM_THREADS=12; python dev/cmbSGT/inv/invert.py $I")
echo "tables $t data $d kernels $k map $v"
