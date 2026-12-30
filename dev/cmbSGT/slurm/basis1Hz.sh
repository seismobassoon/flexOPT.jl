#!/bin/bash
# Compact SGT basis up to 1 Hz, 1000 km above the CMB (N. Fuji, 31 Dec 2026). From the repository root on stella:
#   bash dev/cmbSGT/slurm/basis1Hz.sh
# h chosen for strain errors below about 1 % at the top of each band. Finished files are kept: run again to complete.
B=/gpfs/scratch/nobuaki/cmb_sgt; O=$B/basis1Hz; mkdir -p $O; s=dev/cmbSGT/slurm/basisArray.sbatch
sbatch -J sgt_b1 --array=0-1   $s 2  h=0.625 fmin=0.0 fmax=0.2 out=$O
sbatch -J sgt_b2 --array=0-7   $s 8  h=0.35  fmin=0.2 fmax=0.5 out=$O
sbatch -J sgt_b3 --array=0-31  $s 32 h=0.2   fmin=0.5 fmax=1.0 out=$O
