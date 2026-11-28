"""The dataset card (README.md of the dataset folder), with the YAML header for the Hugging Face viewer."""
import os

CODE_URL = "https://github.com/james-alvey-42/lvk-catalogue"

SOURCES = """\
| source | what | DOI / URL |
|---|---|---|
| GWOSC | event list and per-event records; strain (16 kHz and 4 kHz, 4096 s HDF5) | https://gwosc.org, [LIGO/Virgo/KAGRA open data, ApJS 267 29 (2023)](https://doi.org/10.3847/1538-4365/acdc9f) |
| GWTC-2.1 PE release v2 (O1, O2, O3a) | posterior samples, PSDs, calibration envelopes, configs | [10.5281/zenodo.6513631](https://doi.org/10.5281/zenodo.6513631) |
| GWTC-3 PE release v2 (O3b) | as above | [10.5281/zenodo.8177023](https://doi.org/10.5281/zenodo.8177023) |
| GWTC-4.1 PE release (O4a) | as above | [10.5281/zenodo.20275769](https://doi.org/10.5281/zenodo.20275769) |
| GWTC-5.0 PE release v9 (O4b), parts 1 and 2 | as above | [10.5281/zenodo.20348005](https://doi.org/10.5281/zenodo.20348005), [10.5281/zenodo.20348006](https://doi.org/10.5281/zenodo.20348006) |
| GWTC-2.1 glitch-subtracted frames (O3a) | BayesWave glitch-subtracted strain | [10.5281/zenodo.6477075](https://doi.org/10.5281/zenodo.6477075) |
| GWTC-3 glitch-subtracted frames (O3b) | as above | [10.5281/zenodo.5546679](https://doi.org/10.5281/zenodo.5546679) |
| GWTC-4.0 glitch-subtracted frames (O4a) | as above | [10.5281/zenodo.16857059](https://doi.org/10.5281/zenodo.16857059) |
| GWTC-1 GW170817: LIGO-P1800370 (samples), P1900011 (PSDs), P1900040 (calibration), T1700406 v3 (L1 glitch-subtracted frame) | GW170817 | https://dcc.ligo.org/LIGO-P1800370/public |
| GWTC-1 PSDs, LIGO-P1900011 | also the V1 PSD of GW170729 and GW170809 (absent from GWTC-2.1) | https://dcc.ligo.org/LIGO-P1900011/public |
| GW190425 discovery release, LIGO-P2000026 | its PhenomDNRT-LS analysis | https://dcc.ligo.org/LIGO-P2000026/public |
| GW200105 / GW200115 discovery release, LIGO-P2100143 | GW200105's NSBH analysis and PSDs | https://dcc.ligo.org/LIGO-P2100143/public |
| GW230529 discovery release | its IMRPhenomNSBH analysis and PSD | [10.5281/zenodo.10845779](https://doi.org/10.5281/zenodo.10845779) |
"""


def card(df, code, have_plots, version, repo_id=None):
    commit, dirty, tag = code
    repo_id = repo_id or os.environ.get("LVK_CATALOGUE_REPO_ID") or "<namespace>/<name>"
    counts = df.groupby(["class", "release", "run"]).size()
    table = "\n".join(f"| {c} | {r} | {u} | {n} |" for (c, r, u), n in counts.items())
    ncls = df["class"].value_counts()
    kinds = df[[c for c in df.columns if c.startswith("strain_")]].stack().value_counts()
    yaml = ["---", "license: cc-by-4.0", "pretty_name: LVK catalogue, analysis inputs",
            "tags:", "- gravitational-waves", "- ligo", "- virgo", "- kagra", "- gwosc", "- astrophysics",
            "size_categories:", "- n<1K", "configs:"]
    if have_plots:
        yaml += ["- config_name: gallery", "  default: true", "  data_files:", "  - split: train", "    path:",
                 "    - metadata.jsonl", "    - events/*/plots/*.png"]
    yaml += ["- config_name: events", "  data_files:", "  - split: train", "    path: events.parquet"]
    if not have_plots:
        yaml.insert(-3, "  default: true")
    yaml += ["---", ""]
    built = (f"code commit [`{commit[:12]}`]({CODE_URL}/commit/{commit})" + (f" (tag `{tag}`)" if tag else "")
             + (" **with uncommitted changes**" if dirty else "")) if commit else "an unversioned copy of the code"
    body = f"""# LVK catalogue: analysis inputs

Everything needed to analyse each of the **{len(df)} events of the LVK catalogue with published parameter
estimation** ({", ".join(f"{n} {c}" for c, n in ncls.items())}; GWTC-1, GWTC-2.1, GWTC-3, GWTC-4.1, GWTC-5.0), and to
compare with the LVK's own results: strain around the event, the PSDs and calibration envelopes the LVK used, the LVK
posterior samples and metadata, and an analysis configuration taken from the LVK analysis the event is compared with
(IMRPhenomXPHM for the BBHs; for the neutron-star events the nearest tidal analysis, or XPHM where the LVK ran only BBH
models: `lvk.analysis` in each config). Plain formats only (`.npz`, `.txt`, `.json`, `.parquet`, `.png`).
`events.parquet` has `class` (BBH / NSBH / BNS, from GWOSC's median source masses with a 3 Msun threshold) and
`selection` (confident / marginal; GW200105_162426 is GWTC-3's marginal NSBH candidate).

Built by [lvk-catalogue]({CODE_URL}) {version}, {built}, with `uv run lvk-catalogue all`. Every file is
regenerated bit for bit from GWOSC and Zenodo by checking out that commit and running the same command (see the code
repository's README). `SHA256SUMS` lists every file.

| class | release | run | events |
|---|---|---|---|
{table}

Strain kinds (event-detectors): {", ".join(f"{k} {v}" for k, v in kinds.items())}.

## Layout

```
README.md            this card
SHA256SUMS           sha256 of every file
events.parquet       one row per event (also events.csv): release, run, detectors, trigger time, segment, band,
                     strain kind per detector, LVK analysis, network SNR, flags, plot paths
metadata.jsonl       the viewer's gallery (one row per event with its four plots)
events/<event>/
  config.json        the analysis settings (paths relative to this folder): detectors, trigger time, duration,
                     post-trigger duration, Tukey roll-off, band per detector, f_ref, PSD and calibration prior per
                     detector, prior bounds, strain files, flags and notes
  strain/<IFO>.npz   strain (float64), gps_start (int, GPS s), sample_rate (Hz), and source information: detector,
                     channel, kind, source_url, source_file, source_sha256, source_bytes, source_gps_start, release
  psd/<IFO>.txt      PSD of the LVK analysis: frequency [Hz], PSD [1/Hz]
  calibration/<IFO>.txt                     LVK calibration uncertainty envelope (PESummary priors/calibration):
                                            f, median amp, median phase, lower amp, lower phase, upper amp, upper phase
  calibration/<IFO>_raw.txt                 the raw envelope file, where the release has one (priors/calibration_raw)
  calibration/<IFO>_pesummary_envelope.txt  PESummary's calibration_envelope group (in band), where present
  lvk_posterior.parquet  all LVK samples, float64: the 15 sampled parameters (incl. phase and geocent_time, absolute
                     GPS), detector- and source-frame masses, redshift, chi_eff, chi_p, final mass and spin,
                     per-detector and network SNRs, log_likelihood, log_prior
  lvk_metadata.json  the LVK analysis: release, file, DOI, sha256, label, approximant, waveform arguments, sampler and
                     its settings, full config, priors (as text), ln Z, ln BF and errors, software versions
  plots/posterior.png, asd.png, qtransform.png, calibration.png
```

### Strain

One file per detector of the LVK analysis (minus detectors dropped for a data gap; see `flags`):

- `lvk_glitch_subtracted`: the collaboration's glitch-subtracted strain, where it was released for that detector
  (the subtracted channel of the published frame, unchanged);
- `gwosc_16k`: otherwise GWOSC's 16 kHz strain;
- `gwosc_4k`: GWOSC's 4 kHz strain where GWOSC has no 16 kHz file for the detector.

Each file is cut to the analysis segment plus 8 s on each side (whole GPS seconds) and keeps exactly the samples
of the source file (no resampling). The analysis segment is
`[t_start, t_start + duration)` with `t_start` the sample of the 4096 Hz grid at or before
`trigger_time + post_trigger_duration - duration`:

```python
import json, numpy as np
cfg = json.load(open("events/GW150914_095045/config.json"))
z = np.load("events/GW150914_095045/strain/H1.npz")
x, t0, fs = z["strain"], int(z["gps_start"]), float(z["sample_rate"])
start = cfg["trigger_time"] + cfg["post_trigger_duration"] - cfg["duration"]
t_start = t0 + np.floor((start - t0) * 4096 + 1e-9) / 4096
i0 = int(round((t_start - t0) * fs)); segment = x[i0:i0 + int(round(cfg["duration"] * fs))]
```

## How to load

```python
from huggingface_hub import snapshot_download
import pandas as pd
root = snapshot_download("{repo_id}", repo_type="dataset")       # or a local copy built with lvk-catalogue
events = pd.read_parquet(f"{{root}}/events.parquet")
post = pd.read_parquet(f"{{root}}/events/GW150914_095045/lvk_posterior.parquet")
```

## Sources

{SOURCES}
## Licence and attribution

The data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), as are the upstream data.
They are derived from data and products of the LIGO Scientific Collaboration, the Virgo Collaboration and the KAGRA
Collaboration, obtained from the Gravitational Wave Open Science Center (https://gwosc.org) and the collaborations'
Zenodo releases listed above. If you use them, please acknowledge GWOSC and the LVK as GWOSC asks
(https://gwosc.org/acknowledgement/), and cite the catalogue papers (GWTC-2.1, GWTC-3, GWTC-4.0/4.1, GWTC-5.0) and
the data releases above. This dataset is not an LVK product: errors in it are ours.

## Known limitations (see `flags` in each config and the code repository's README)

- Not included: the 109 O4 candidates without published LVK PE (no LVK PSD, calibration or posterior exists for them).
- GWTC-1 GW170817's samples have no phase, polarisation or coalescence time (the LVK fixed the sky): its posterior
  plot has no waveform band. Its posterior columns are renamed to the names used elsewhere (`lvk_metadata.json`
  lists the release's names).
- The BNS analyses followed use NRTidal v1 (flag `lvk_nrtidal_v1`).

- O4b: for 23 events the LVK analysed BayesWave glitch-subtracted data that is not public; this dataset holds the
  GWOSC strain (flag `o4b_glitch_subtraction_not_public`).
- GW190720_000836: the GWOSC V1 strain is NaN over part of the analysis segment; V1 is dropped (flag
  `v1_dropped_gwosc_gap`).
- GW170729_185629, GW170809_082821: no V1 PSD in GWTC-2.1; V1's PSD is the GWTC-1 one (flag `psd_from_gwtc1`).
- The LVK's O4 XPHM analyses use SpinTaylor precession (flag `lvk_precession_spintaylor`).
"""
    return "\n".join(yaml) + body
