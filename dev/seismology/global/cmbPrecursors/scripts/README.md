# CMB precursor envelopes: data scripts

Four Python files (ObsPy, h5py, HinetPy), kept outside flexOPT `src/`.

- `phases.py`: phase families (reference phase, distance range, window, band, channels). Edit here to tune.
- `download_precursors.py`: FDSN mass download, one family and one time span per run. Event-relative window covers the reference arrival over the whole distance range in PREM and ak135, plus 120 s padding. `--dry-run` lists events and windows only.
- `make_envelopes.py`: response removal, band-pass, 10 Hz resampling, cut around the reference arrival in each model; one HDF5 per event with the band-passed waveform (`wav_prem`, `wav_ak135`, for correlation with Fréchet derivatives) and its envelope (`env_*`, backup misfit), plus distance, azimuths, t_ref, SNR. Not normalised. Quality check: main-phase peak / pre-window noise RMS below `--min-snr` (default 3) → trace dropped.
- `download_hinet.py`: Hi-net (or F-net) data for the same events and windows, with Nobu's NIED account read from `HINET_USER` / `HINET_PASS` environment variables on Stella (never written in a file here). Writes SAC + SAC_PZ per event; feeding these into `make_envelopes.py` is still to do.

Tested 20 Dec 2026 in a scratch env (ObsPy 1.5.2, Python 3.13): TauP windows for all families in both models, and the envelope script end to end on a synthetic GR.FUR trace at 130° with a fake precursor 12 s before PKIKP (recovered at −11.6 s in PREM, amplitude ratio 0.159 for 0.16 injected), and the SNR cut (kept at SNR 1187, dropped with `--min-snr 2000`). `download_hinet.py` only checked to start and stop cleanly without credentials. No real download was run.

## On Stella

```bash
python -m venv ~/venvs/cmb && source ~/venvs/cmb/bin/activate
pip install obspy h5py
```

Example Slurm job (one year of PKP), raw data on scratch:

```bash
#!/bin/bash
#SBATCH -J pkp2010
#SBATCH -t 24:00:00
#SBATCH -c 4
#SBATCH --mem=8G
source ~/venvs/cmb/bin/activate
cd /gpfs/users/$USER/github/cmb_envelope/scripts
python download_precursors.py --family PKP --start 2010-01-01 --end 2011-01-01 \
    --outdir /gpfs/scratch/$USER/cmb_precursors
python make_envelopes.py --family PKP --outdir /gpfs/scratch/$USER/cmb_precursors
```

Notes
- Compute nodes need outbound HTTPS to the FDSN data centres; if they don't have it, run the download on a transfer/front node allowed for data transfer (check the Stella rules) and only `make_envelopes.py` under Slurm.
- PKKP uses PKKPdf (TauP `PKIKKIKP`) as reference, since PKKPbc/ab only exist beyond ~84° in PREM.
- Data volume: start with one year and deep events (`--mindepth 100`) to size the full run before downloading 1990–2025; tens of TB on scratch would upset the engineer.
