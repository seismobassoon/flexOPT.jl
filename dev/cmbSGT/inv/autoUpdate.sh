#!/bin/bash
# The PKP map follows the downloads by itself (Claude, 1 Jan 2027).   sbatch -d afterany:ARRAY_T ... --wrap "bash dev/cmbSGT/inv/autoUpdate.sh ARRAY T"   from the repository root on stella
# ARRAY: job of newest_first.sbatch for PKP, T: its task (half-year 2025 - T/2). When the task ends: (1) the same job is queued for task T + 1, (2) the new earthquakes of the half-year (40 km and deeper,
# M < 6.95, not computed yet; with the files of the catch-up of the failed centres, catchNext.sh) get their tensors, kernels and gradients (chainAll.sh), (3) the maps of all earthquakes are made again (mapAll.sh). Follow: auto/UPDATES.txt, auto/auto.log
# CATCHUP=1: ask the failed centres again before (off by default). LAST=T stops after that task; IDS="id ..." takes these earthquakes only (test); AUTO=other folder.
source ~/venvs/cmb/bin/activate; R=$1; T=$2; C=/gpfs/scratch/nobuaki/cmb_inv; O=${AUTO:-$C/auto}; P=dev/cmbSGT/inv; K=/gpfs/scratch/nobuaki/cmb_precursors_all/PKP/PKP; mkdir -p $O/logs; for v in $(env | grep -o '^SLURM_[A-Z_0-9]*'); do unset $v; done
log(){ echo "$(date '+%Y-%m-%d %H:%M') task $T: $*" | tee -a $O/auto.log; }; N=$((T + 1))
[ $T -lt ${LAST:-49} ] && log "next: job $(sbatch --parsable -p ncpu,ncpum -d afterany:${R}_$N -J inv_auto -c 1 --mem=4G -t $([ "${CATCHUP:-0}" = 1 ] && echo 30 || echo 1):00:00 -o $O/logs/auto_$N.log --wrap "bash $P/autoUpdate.sh $R $N") waits for ${R}_$N"
Y=$((2025 - T / 2)); if [ $((T % 2)) = 0 ]; then a=$Y-07-01; z=$((Y + 1))-01-01; h=H2; else a=$Y-01-01; z=$Y-07-01; h=H1; fi
[ "${CATCHUP:-0}" = 1 ] && [ -z "$IDS" ] && { X=/gpfs/scratch/nobuaki/cmb_precursors_catchup; mkdir -p $X/logs; log "catch-up of the failed centres"; bash $P/catchNext.sh PKP $R $T > $X/logs/PKP_$T.log 2>&1; log "$(grep "events answered" $X/logs/PKP_$T.log | tr "\n" ";")"; }
log "$Y$h, download $(sacct -n -X -j ${R}_$T -o State | head -1 | xargs)"; I=$O/$Y$h; [ -e $I ] && I=${I}_$(date +%m%d%H%M); mkdir -p $I/raw/PKP
base=""; for y in $C/2000pkp $C/2010pkp $C/2025pkp $C/mid40 $C/2025more $O/[12]*; do [ -e $y/g_ell/fine.bin ] && ls $y/g_ell/h_*.bin > /dev/null 2>&1 && base="$base $y"; done
python3 - $K $I "$a" "$z" "$IDS" $base <<'P'
import sys, csv, os, glob
K, I, a, z, ids = sys.argv[1:6]; done = {os.path.basename(f)[2:-4] for y in sys.argv[6:] for f in glob.glob(f"{y}/g_ell/h_*.bin")}; R = list(csv.DictReader(open(f"{K}/events.csv"))); ids = ids.split()
S = [r for r in R if (r["id"] in ids if ids else a <= r["time"][:10] < z and float(r["depth_km"]) >= 40 and float(r["mag"]) < 6.95 and r["id"] not in done) and glob.glob(f"{K}/waveforms/{r['id']}/*.mseed")]
open(f"{I}/ids.txt", "w").write("".join(r["id"] + "\n" for r in S)); w = csv.DictWriter(open(f"{I}/raw/PKP/events.csv", "w", newline=""), R[0].keys()); w.writeheader(); w.writerows(S)
P
[ -s $I/ids.txt ] || { log "no new earthquake"; exit 0; }
python3 $P/momentTensors.py $a $z $I/ids.txt $I/moment_tensors.csv 40 > $I/tensors.log 2>&1; n=$(($(wc -l < $I/moment_tensors.csv) - 1)); log "$(wc -l < $I/ids.txt) new earthquakes, $n with a tensor"; [ $n -gt 0 ] || { log "STOPPED: no tensor, see $I/tensors.log"; exit 1; }
export LABEL="$Y$h, $n new"; log "$(bash $P/chainAll.sh $I current $base | tail -1)"
