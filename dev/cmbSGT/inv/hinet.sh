#!/bin/bash
# Hi-net (or F-net: CODE=0103) for the events of one family already downloaded (Claude, 1 Jan 2027).   bash dev/cmbSGT/inv/hinet.sh FAMILY   on stella, from the repository root
# The NIED account is read from HINET_USER and HINET_PASS only, typed in the same terminal; never written in a file, never printed:
#   read -p "NIED user: " HINET_USER; read -s -p "NIED password: " HINET_PASS; export HINET_USER HINET_PASS
# The job receives them from Slurm (its spool, readable by the administrators). HinetPy is in ~/venvs/hinet (Python 3.12). The win32 tools (catwin32, win2sac_32) are built here, once, from ~/win32tools.tar.gz, which the owner of the account takes from NIED:
# https://hinetwww11.bosai.go.jp/auth/manual/dlDialogue.php?r=win32tools SAC files and responses only: not yet in the envelopes.
F=$1; S=/gpfs/scratch/nobuaki; W=/gpfs/users/nobuaki/github/flexOPT.jl/dev/seismology/global/cmbPrecursors/scripts; source ~/venvs/hinet/bin/activate; export PATH=$HOME/.local/bin:$PATH; ok=1
[ -d "$S/cmb_precursors_all/$F/$F" ] || { echo "family: PKP PKKP PcP ScP ScS SKS SKKS"; exit 1; }
[ -n "$HINET_USER" ] && [ -n "$HINET_PASS" ] && export HINET_USER HINET_PASS || { echo "missing: HINET_USER and HINET_PASS in this terminal"; ok=0; }
python -c "import HinetPy" 2> /dev/null || { echo "missing: HinetPy"; ok=0; }
if ! command -v win2sac_32 > /dev/null && [ -f ~/win32tools.tar.gz ]; then
  B=$(mktemp -d); tar -xzf ~/win32tools.tar.gz -C $B && make -C $B/win32tools > $B/make.log 2>&1; mkdir -p ~/.local/bin; cp $B/win32tools/catwin32.src/catwin32 $B/win32tools/win2sac.src/win2sac_32 ~/.local/bin/ && echo "win32 tools built in ~/.local/bin" || echo "win32 tools not built: see $B/make.log"
fi
for x in catwin32 win2sac_32; do command -v $x > /dev/null || { echo "missing: $x (win32 tools of NIED: put win32tools.tar.gz in the home folder of stella)"; ok=0; }; done
[ $ok = 1 ] || exit 1
O=$S/cmb_hinet/$F; mkdir -p $O/$F; cp $S/cmb_precursors_all/$F/$F/events.csv $O/$F/events.csv
sbatch -p ncpu,ncpum -J cmb_hinet -c 1 --mem=4G -t 48:00:00 -o $O/hinet_%j.log --export=ALL --wrap "cd $W && python download_hinet.py --family $F --outdir $O --code ${CODE:-0101}"
