# dev/VsQsCMBglobal — global 1-D/3-D Vs & Qs above the CMB from S, ScS, SHdiff, Pdiff

Data (Taiwan colleagues, on stella): `DISK_juillet_2025/`
* `cmbdff.cp1/evdpXXX/YYYYMMDD_HHMM` QC-selected Pdiff/SHdiff, 92–145°, CC ≥ 0.8, SNR ≥ 7 at 30 s
* `axisem.cp0.cp/` matching AxiSEM PREM synthetics
* `lm22.cp0/` raw 30–92° data (S, ScS) and `asem_lm22.cp0/` synthetics
* `scardec/sac22/` SCARDEC STFs (SAC, "avg" files)

Nothing here writes into the dataset. Outputs go where you point `--out`.

| step | script | what |
|---|---|---|
| `inspect` | `inspect_event.sh ROOT BIN EVENT` | read-only: listing + `saclst` of one event in every folder, its STF, julia/flexOPT status |
| `cc` | `julia cc_event.jl DATA_DIR SYNTH_DIR [--comp T\|Z\|R] [--fmin --fmax --tref --pre --post --maxlag --stf --out]` | data vs synthetic cross-correlation per station: cc0, ccmax, lag (+ = data late), amplitude ratio, SNR proxy. Stdlib only |
| `section` | `julia --project=. dev/VsQsCMBglobal/section_event.jl DATA_DIR SYNTH_DIR [--comp T --p 8.3 --twin -60,120 --norm synth\|each --stf --out]` | record section of one event, data (black) vs synthetics (red), reduced time t - O - p·Δ; PNG in `outputs/section/` |
| `v1` kernels | `julia --project=. dev/VsQsCMBglobal/run.jl v1` | anelastic PREM SGT disks (dev/spherical1DelasticKernel/lib) for one source-receiver pair; cross-correlation traveltime and amplitude kernels for δln Vs (fixed κ, ρ) and δq = δ(1/Qμ), Q partials of Fuji et al. (2010) (`lib/vsqsKernels1D.jl`, forms `:dsm` = consistent with the forward, `:fuji` = eq. 2); brute-force check by Qμ(D'') ± 5 %; figures: disk (great-circle plane) and map at CMB + 5 km. Placeholder geometry: 400 km, SHdiff at 110° |

On stella, run everything on compute nodes, not on the login nodes: `sbatch dev/VsQsCMBglobal/slurm_julia.sh [script args...]` (default `run.jl v1`, partition ncpushort, 32 cores, 2 h; log in `dev/VsQsCMBglobal/tmp_log/vsqs-<jobid>.out`, gitignored, delete freely but keep the folder).

Assumptions of `cc_event.jl` (A1–A5) are listed at the top of the script. Untested on real files yet.

Example (SHdiff, 30–100 s):
```sh
D=/path/DISK_juillet_2025
bash dev/VsQsCMBglobal/inspect_event.sh $D evdp400b 20160527_0408 > inspect_out.txt 2>&1
julia dev/VsQsCMBglobal/cc_event.jl $D/cmbdff.cp1/evdp400b/20160527_0408 \
      $D/axisem.cp0.cp/evdp400b/20160527_0408 --comp T --out ~/cc_20160527_0408_T.csv
```
