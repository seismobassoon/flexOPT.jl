#!/bin/bash
# Maps and measures of all earthquakes together (Claude, 1 Jan 2027).   bash dev/cmbSGT/inv/mapAll.sh OUT_all DIR1 [DIR2 ...]   in a job, from the repository root on stella
# Adds the gradients g_ell, n_ell already computed in the DIRs (links; nothing is computed again; incomplete files are left out; an earthquake in two DIRs: the first one counts). Then the same in OUT_quiet_all without the earthquakes whose
# noise window alone has more than MAXNOISE % of points above 3 (rule on the noise only). One dated line per call in UPDATES.txt next to OUT_all, figures 8 and 11 kept in history/.
A=$1; shift; Q=${A%_all}_quiet_all; B=$(dirname $A); P=dev/cmbSGT/inv; source ~/venvs/cmb/bin/activate; D=$(date +%Y%m%d_%H%M); mkdir -p $B/history
for x in g_ell n_ell; do mkdir -p $A/$x $Q/$x; find $A/$x $Q/$x -type l -delete; for y in $*; do [ -e $y/$x/fine.bin ] && ln -sf $y/$x/fine.bin $y/$x/coarse.csv $A/$x/; done; done
S=$(stat -L -c %s $A/g_ell/fine.bin); H=$(($(wc -l < $A/g_ell/coarse.csv) * 16)); bad=""
for y in $*; do for f in $y/g_ell/g_*.bin; do [ -e $f ] || continue; e=$(basename $f .bin); e=${e#g_}; [ -e $A/g_ell/g_$e.bin ] && continue; ok=1     # g: n x 4 x 2 numbers, fine.bin: n x 2; h: cells x 4
  for x in g_ell n_ell; do [ "$(stat -c %s $y/$x/g_$e.bin 2>/dev/null)" = $((S * 4)) ] && [ "$(stat -c %s $y/$x/h_$e.bin 2>/dev/null)" = $H ] || ok=0; done
  [ $ok = 1 ] && for x in g_ell n_ell; do ln -sf $y/$x/[gh]_$e.bin $A/$x/; done || bad="$bad $e"; done; done
maps(){ python $P/plotGradient.py $1 map g_ell; python $P/plotControl.py $1 g_ell n_ell; python $P/plotSphere.py $1 map g_ell; for z in between:betweenEvents energy:energyFoci; do python $P/${z#*:}.py $1 g_ell n_ell > $1/SUMMARY_${z%:*}.txt; done; python $P/testPoint.py $1 g_ell > $1/SUMMARY_testPoint.txt; }
maps $A; cut=$(grep '^[12][0-9]*T.*control:' $A/SUMMARY_control.txt | awk -v m=${MAXNOISE:-1} '$(NF-1) > m {print $1}'); cp -P $A/g_ell/* $Q/g_ell/; cp -P $A/n_ell/* $Q/n_ell/; for e in $cut; do rm -f $Q/[gn]_ell/[gh]_$e.bin; done; maps $Q
n(){ ls $1/g_ell/h_*.bin | wc -l; }; sh(){ grep -m1 "^$2" $1/SUMMARY_control.txt | sed 's/.*share above 3 //; s/ %,.*//'; }
echo "$(date '+%Y-%m-%d %H:%M') | ${LABEL:-update} | $(n $A) earthquakes, $(n $Q) kept | points above 3: $(sh $Q precursor) %, noise $(sh $Q noise) % (all: $(sh $A precursor), $(sh $A noise)) | $(grep 'cells of 1 deg above' $Q/SUMMARY_control.txt) | between foci: $(grep '^cells above' $Q/SUMMARY_between.txt) | $(grep '^12 foci' $Q/SUMMARY_energy.txt) | 26S 83W: $(grep -m1 'NEW foci' $Q/SUMMARY_testPoint.txt | cut -c1-110) | left out for noise: $(echo $cut) | incomplete:${bad:- none}" >> $B/UPDATES.txt
for f in 8_gradient_and_control 11_globes; do cp $Q/figures_waveform_g_ell/$f.png $B/history/${D}_$f.png; done; tail -1 $B/UPDATES.txt
