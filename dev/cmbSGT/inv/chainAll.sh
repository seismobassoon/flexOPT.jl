#!/bin/bash
# One map with every earthquake available, corrected for ellipticity (Claude, 1 Jan 2027).   bash dev/cmbSGT/inv/chainAll.sh NEW NAME OLD1 [OLD2 ...]   from the repository root on stella
# NEW: folder with moment_tensors.csv and raw/PKP/events.csv only; its waveforms come from the download folder (links). OLD: folders with their kernels already computed.
# Gradients g_ell, n_ell (20 to 7 s before the PKIKP peak, noise control 16.5 s earlier), finished earthquakes are skipped. Maps of all folders in NAME_all next to NEW.
X=${CATCH:-/gpfs/scratch/nobuaki/cmb_precursors_catchup}/PKP; I=$1; A=$(dirname $I)/${2}_all; shift 2; C=${DOWN:-/gpfs/scratch/nobuaki/cmb_precursors_all/PKP}; W=/gpfs/users/nobuaki/github/flexOPT.jl/dev/seismology/global/cmbPrecursors/scripts
mkdir -p $I/logs $I/raw/stations $I/raw/PKP/waveforms $I/raw/PKP/envelopes $A/logs; s="dev/cmbSGT/inv/inv.sbatch"; P=dev/cmbSGT/inv; q="sbatch --parsable --kill-on-invalid-dep=yes -p ${PART:-ncpu,ncpum}"; V="source ~/venvs/cmb/bin/activate"; L="-o $I/logs/%x_%j.log"
J="export OPENBLAS_NUM_THREADS=1; $HOME/.julia/juliaup/julia-1.12.7+0.x64.linux.gnu/bin/julia --project=. -t \$SLURM_CPUS_PER_TASK $P"
for e in $(tail -n +2 $I/moment_tensors.csv | cut -d, -f1); do w=$I/raw/PKP/waveforms/$e                             # files of the catch-up: both folders together, envelopes made again
  if ls $X/PKP/waveforms/$e/*.mseed > /dev/null 2>&1; then mkdir -p $w; find $C/PKP/waveforms/$e $X/PKP/waveforms/$e -name '*.mseed' -exec ln -sf -t $w {} +
  else ln -sfn $C/PKP/waveforms/$e $w; [ -f $C/PKP/envelopes/$e.h5 ] && ln -sf $C/PKP/envelopes/$e.h5 $I/raw/PKP/envelopes/; fi; ls $w/ | cut -d. -f1,2; done | sort -u > $I/raw/sta.txt
while read x; do for d in $X $C; do [ -f $d/stations/$x.xml ] && ln -sf $d/stations/$x.xml $I/raw/stations/; done; done < $I/raw/sta.txt; echo "stations $(wc -l < $I/raw/sta.txt), responses $(ls $I/raw/stations | wc -l)"
v=$($q $L -J inv_env -c 2 --mem=12G -t 4:00:00 --wrap "set -e; $V; [ \$(ls $I/raw/PKP/envelopes/*.h5 | wc -l) -ge $(($(wc -l < $I/moment_tensors.csv) - 1)) ] || (cd $W; python make_envelopes.py --family PKP --outdir $I/raw); python $P/prepareData.py $I/raw/PKP/envelopes $I/moment_tensors.csv $I/data")
r=""; for c in 0 1; do r=$r:$($q $L -d afterok:$v -J inv_ref -c 16 --mem=10G -t 3:00:00 $s ref chunk=$c nchunk=2 out=$I); done
t=$($q $L -d afterok:$v -J inv_tab -c 32 --mem=80G -t 2:00:00 $s tables out=$I); f=$($q $L -d afterok:$v -J inv_fine -c 32 --mem=80G -t 2:00:00 $s tables set=fine out=$I)
k=""; for c in 0 1 2 3; do k=$k:$($q $L -d afterok:$t$r -J inv_ker -c 32 --mem=20G -t 4:00:00 $s kernels chunk=$c nchunk=4 out=$I); done
w=$($q $L -d afterok$k -J inv_wei -c 4 --mem=14G -t 0:15:00 --wrap "$V; python $P/checkWeights.py $I ${NODEREF:-/gpfs/scratch/nobuaki/cmb_inv/node_reference.csv}")
g=""; for y in $I $*; do D=""; [ $y = $I ] && D="-d afterok:$f:$w$r"; for x in "g_ell noise=0" "n_ell noise=16.5"; do a=${x% *}; [ $y != $I ] && [ "$(ls $y/$a/h_*.bin 2>/dev/null | wc -l)" -ge "$(ls $y/g_w7/h_*.bin 2>/dev/null | wc -l)" ] && [ -e $y/$a/fine.bin ] && continue
  for n in 0 1 2 3 4 5 6 7; do g=$g:$($q $D -o $y/logs/%x_%j.log -J inv_el -c 32 --mem=24G -t 3:00:00 --wrap "$J/gradient.jl out=$y nodes=$y/node_boxes.csv node=0 gr=$a ${x#* } ell=1 chunk=$n nchunk=8"); done; done; done
m=$($q -d afterany$g -o $A/logs/%x_%j.log -J inv_mapA -c 2 --mem=30G -t 12:00:00 --wrap "bash $P/mapAll.sh $A $I $*")
echo "env $v ref $r tables $t fine $f kernels $k weights $w gradients $g maps $m"
