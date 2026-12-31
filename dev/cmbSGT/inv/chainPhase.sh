#!/bin/bash
# PKIKP residual gradient of the years whose tables are ready (chainYear.sh), with its exchange control, then the maps of all of them together (stella, repository root):
#   bash dev/cmbSGT/inv/chainPhase.sh ALL_OUT OUT1[:JOBS_TO_WAIT_FOR,...] OUT2 ...
A=$1; shift; q="sbatch --parsable -p ${PART:-ncpu}"; g=""; l=""; mkdir -p $A/logs; P=dev/cmbSGT/inv
for y in "$@"; do I=${y%%:*}; d=""; [ "$I" != "$y" ] && d="-d afterok:${y#*:}"; l="$l $I"; d=${d//,/:}
  for x in "gradient_PKIKP swap=0" "gradient_PKIKP_swap swap=1"; do for n in 0 1 2 3 4 5 6 7; do
    g=$g:$($q $d -J inv_pk_${x: -1} -c 32 --mem=24G -t 6:00:00 -o $I/logs/%x_%j.log --wrap "export OPENBLAS_NUM_THREADS=1; $HOME/.julia/juliaup/julia-1.12.7+0.x64.linux.gnu/bin/julia --project=. -t \$SLURM_CPUS_PER_TASK $P/${GRAD:-gradient.jl} out=$I node=0 nodes=$I/node_boxes.csv phase=PKIKP gr=${x% *} ${x#* } chunk=$n nchunk=8"); done; done; done
m=$($q -d afterok$g -J inv_pkmap -c 2 --mem=30G -t 1:00:00 -o $A/logs/%x_%j.log --wrap "source ~/venvs/cmb/bin/activate; for x in gradient_PKIKP gradient_PKIKP_swap; do mkdir -p $A/\$x; for y in $l; do ln -sf \$y/\$x/[gh]_*.bin $A/\$x/; [ -f \$y/\$x/fine.bin ] && ln -sf \$y/\$x/fine.bin \$y/\$x/coarse.csv $A/\$x/; done; done; python $P/plotGradient.py $A map gradient_PKIKP; python $P/plotControl.py $A gradient_PKIKP gradient_PKIKP_swap none none")
echo "gradients $g maps $m"
