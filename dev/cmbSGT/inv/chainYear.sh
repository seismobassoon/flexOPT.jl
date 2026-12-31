#!/bin/bash
# Whole precursor gradient (signal, noise control, maps) of one year, unattended:  bash dev/cmbSGT/inv/chainYear.sh OUT [OTHER_OUT ...]   from the repository root on stella
# PART=partition; AFTER=job id the last job also waits for (gradients of another year still running).
# OUT has moment_tensors.csv and data/ (prepareData.py). With OTHER_OUT, a last job makes the maps of all years together in OUT_all. Results: SUMMARY_*.txt, figures_waveform_g_w7/
I=$1; shift; mkdir -p $I/logs; L="-o $I/logs/%x_%j.log"; s="dev/cmbSGT/inv/inv.sbatch"; q="sbatch --parsable -p ${PART:-ncpu}"; V="source ~/venvs/cmb/bin/activate"
J="export OPENBLAS_NUM_THREADS=1; $HOME/.julia/juliaup/julia-1.12.7+0.x64.linux.gnu/bin/julia --project=. -t \$SLURM_CPUS_PER_TASK dev/cmbSGT/inv"
r=""; for c in 0 1; do r=$r:$($q $L -J inv_ref -c 16 --mem=10G -t 3:00:00 $s ref chunk=$c nchunk=2 out=$I); done
t=$($q $L -J inv_tab -c 32 --mem=80G -t 2:00:00 $s tables out=$I)
f=$($q $L -J inv_fine -c 32 --mem=80G -t 2:00:00 $s tables set=fine out=$I)
k=""; for c in 0 1 2 3; do k=$k:$($q $L -d afterok:$t$r -J inv_ker -c 32 --mem=20G -t 6:00:00 $s kernels chunk=$c nchunk=4 out=$I); done
w=$($q $L -d afterok$k -J inv_wei -c 4 --mem=14G -t 0:15:00 --wrap "$V; python dev/cmbSGT/inv/checkWeights.py $I")
g=""; for x in "g_w7 noise=0" "n_w7 noise=16.5"; do for n in 0 1 2 3 4 5 6 7; do g=$g:$($q $L -d afterok:$f:$w$r -J inv_g_${x: -1} -c 32 --mem=24G -t 6:00:00 --wrap "$J/gradient.jl out=$I node=0 nodes=$I/node_boxes.csv gr=${x% *} ${x#* } chunk=$n nchunk=8"); done; done
A=${I}_all; m=$($q $L -d afterok$g${AFTER:+:$AFTER} -J inv_mapY -c 2 --mem=30G -t 1:00:00 --wrap "$V; P=dev/cmbSGT/inv; python \$P/plotGradient.py $I map g_w7; python \$P/plotControl.py $I g_w7 n_w7 none none; for x in g_w7 n_w7; do mkdir -p $A/\$x; for y in $I $*; do ln -sf \$y/\$x/[gh]_*.bin $A/\$x/; ln -sf \$y/\$x/fine.bin \$y/\$x/coarse.csv $A/\$x/; done; done; python \$P/plotGradient.py $A map g_w7; python \$P/plotControl.py $A g_w7 n_w7; python \$P/plotSphere.py $A map g_w7; python \$P/betweenEvents.py $A g_w7 n_w7 > $A/SUMMARY_between.txt; python \$P/energyFoci.py $A g_w7 n_w7 > $A/SUMMARY_energy.txt; python \$P/testPoint.py $A > $A/SUMMARY_testPoint.txt")
echo "ref $r tables $t fine $f kernels $k weights $w gradients $g maps $m"
