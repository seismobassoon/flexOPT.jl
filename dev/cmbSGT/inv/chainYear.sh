#!/bin/bash
# Whole precursor gradient (signal, noise control, maps) of one year, unattended:  bash dev/cmbSGT/inv/chainYear.sh OUT [OTHER_OUT ...]   from the repository root on stella
# OUT has moment_tensors.csv and data/ (prepareData.py). With OTHER_OUT, a last job makes the maps of all years together in OUT_all. Results: SUMMARY_*.txt, figures_waveform_gradient_coherence/
I=$1; shift; mkdir -p $I/logs; L="-o $I/logs/%x_%j.log"; s="dev/cmbSGT/inv/inv.sbatch"; q="sbatch --parsable -p ncpu"; V="source ~/venvs/cmb/bin/activate"
J="export OPENBLAS_NUM_THREADS=1; $HOME/.julia/juliaup/julia-1.12.7+0.x64.linux.gnu/bin/julia --project=. -t \$SLURM_CPUS_PER_TASK dev/cmbSGT/inv"
r=""; for c in 0 1; do r=$r:$($q $L -J inv_ref -c 16 --mem=10G -t 3:00:00 $s ref chunk=$c nchunk=2 out=$I); done
t=$($q $L -J inv_tab -c 24 --mem=80G -t 2:00:00 $s tables out=$I)
f=$($q $L -J inv_fine -c 24 --mem=80G -t 2:00:00 $s tables set=fine out=$I)
k=""; for c in 0 1 2 3; do k=$k:$($q $L -d afterok:$t$r -J inv_ker -c 24 --mem=20G -t 6:00:00 $s kernels chunk=$c nchunk=4 out=$I); done
w=$($q $L -d afterok$k -J inv_wei -c 4 --mem=14G -t 0:15:00 --wrap "$V; python dev/cmbSGT/inv/checkWeights.py $I")
g=""; for x in "gradient_coherence noise=0" "gradient_noise noise=16.5"; do for n in 0 1 2 3 4 5 6 7; do g=$g:$($q $L -d afterok:$f:$w$r -J inv_g_${x: -1} -c 24 --mem=24G -t 6:00:00 --wrap "$J/gradient.jl out=$I node=0 nodes=$I/node_boxes.csv gr=${x% *} ${x#* } chunk=$n nchunk=8"); done; done
A=${I}_all; m=$($q $L -d afterok$g -J inv_mapY -c 2 --mem=30G -t 1:00:00 --wrap "$V; P=dev/cmbSGT/inv; python \$P/plotGradient.py $I map gradient_coherence; python \$P/plotControl.py $I gradient_coherence gradient_noise none none; for x in gradient_coherence gradient_noise; do mkdir -p $A/\$x; for y in $I $*; do ln -sf \$y/\$x/[gh]_*.bin $A/\$x/; ln -sf \$y/\$x/fine.bin \$y/\$x/coarse.csv $A/\$x/; done; done; python \$P/plotGradient.py $A map gradient_coherence; python \$P/plotControl.py $A gradient_coherence gradient_noise; python \$P/plotSphere.py $A map")
echo "ref $r tables $t fine $f kernels $k weights $w gradients $g maps $m"
