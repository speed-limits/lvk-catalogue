"""The dataset card (README.md of the dataset folder), with the YAML header for the Hugging Face viewer."""
import os

CODE_URL = "https://github.com/speed-limits/lvk-catalogue"

SOURCES = """\
| source | what | DOI / URL |
|---|---|---|
| GWOSC | event list and per-event records; strain (16 kHz and 4 kHz, 4096 s HDF5) | https://gwosc.org, [LIGO/Virgo/KAGRA open data, ApJS 267 29 (2023)](https://doi.org/10.3847/1538-4365/acdc9f) |
| GWTC-2.1 PE release v2 (O1, O2, O3a) | posterior samples, PSDs, calibration envelopes, configs | [10.5281/zenodo.6513631](https://doi.org/10.5281/zenodo.6513631) |
| GWTC-3 PE release v2 (O3b) | as above | [10.5281/zenodo.8177023](https://doi.org/10.5281/zenodo.8177023) |
| GWTC-4.1 PE release (O4a) | as above | [10.5281/zenodo.20275769](https://doi.org/10.5281/zenodo.20275769) |
| GWTC-5.0 PE release v9 (O4b), parts 1 and 2 | as above | [10.5281/zenodo.20348005](https://doi.org/10.5281/zenodo.20348005), [10.5281/zenodo.20348006](https://doi.org/10.5281/zenodo.20348006) |
| GWTC-6.0 PE release (O4c) | as above | [10.5281/zenodo.24406113](https://doi.org/10.5281/zenodo.24406113) |
| GWTC-2.1 glitch-subtracted frames (O3a) | BayesWave glitch-subtracted strain | [10.5281/zenodo.6477075](https://doi.org/10.5281/zenodo.6477075) |
| GWTC-3 glitch-subtracted frames (O3b) | as above | [10.5281/zenodo.5546679](https://doi.org/10.5281/zenodo.5546679) |
| GWTC-4.0 glitch-subtracted frames (O4a) | as above | [10.5281/zenodo.16857059](https://doi.org/10.5281/zenodo.16857059) |
| GWTC-6.0 glitch-subtracted frames (O4c) | as above | [10.5281/zenodo.25204047](https://doi.org/10.5281/zenodo.25204047) |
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
    yaml = ["---", "license: cc-by-4.0", "pretty_name: LVK catalogue, data and LVK results",
            "tags:", "- gravitational-waves", "- ligo", "- virgo", "- kagra", "- gwosc", "- astrophysics",
            "size_categories:", "- n<1K", "configs:"]
    # one viewer config: the Hub infers one builder per repository, so an image-folder config (the plots) and a
    # parquet config (events.parquet) cannot coexist; metadata.jsonl carries every events.parquet column instead
    if have_plots:
        yaml += ["- config_name: default", "  data_files:", "  - split: train", "    path:",
                 "    - metadata.jsonl", "    - events/*/plots/*.png"]
    else:
        yaml += ["- config_name: default", "  data_files:", "  - split: train", "    path: events.parquet"]
    yaml += ["---", ""]
    built = (f"code commit [`{commit[:12]}`]({CODE_URL}/commit/{commit})" + (f" (tag `{tag}`)" if tag else "")
             + (" **with uncommitted changes**" if dirty else "")) if commit else "an unversioned copy of the code"
    overview = ("\n## Overview (LVK posteriors as released)\n\n![source-frame masses](summary/mass_plane.png)\n"
                "![reach by observing run](summary/reach.png)\n\n![events per run](summary/counts.png)\n") if have_plots else ""
    body = f"""# LVK catalogue: data and LVK results

For each of the **{len(df)} events of the LVK catalogue with published parameter estimation**
({", ".join(f"{n} {c}" for c, n in ncls.items())}; GWTC-1, GWTC-2.1, GWTC-3, GWTC-4.1, GWTC-5.0, GWTC-6.0): the strain
around the event, and what the LVK did: one of its published analyses (its PSDs, calibration envelopes, posterior samples,
settings, priors and evidences, as released). Only data and LVK facts: no analysis choices of ours (see "What this
dataset does not contain"). Plain formats only (`.npz`, `.txt`, `.json`, `.parquet`, `.png`).
`events.parquet` has `class` (BBH / NSBH / BNS, from GWOSC's median source masses with a 3 Msun threshold) and
`selection` (confident / marginal; GW200105_162426 is GWTC-3's marginal NSBH candidate).

Built by [lvk-catalogue]({CODE_URL}) {version}, {built}, with `uv run lvk-catalogue all`. Every data file is
regenerated bit for bit from GWOSC, Zenodo and the LIGO DCC by checking out that commit and running the same command
(see the code repository's README). `SHA256SUMS` lists every file.

| class | release | run | events |
|---|---|---|---|
{table}

Strain kinds (event-detectors): {", ".join(f"{k} {v}" for k, v in kinds.items())}.
{overview}
## Layout

```
README.md            this card
SHA256SUMS           sha256 of every file
events.parquet       one row per event (also events.csv): class, selection, release, run, GPS time, LVK segment,
                     detectors (LVK's, with strain), strain kind per detector, the LVK analysis and its band, f_ref,
                     sampling rate, approximant, ln BF, network SNR, the other LVK analyses held, note codes,
                     plot paths
metadata.jsonl       the viewer's table: the events.parquet columns and each event's four plots
summary/             catalogue-level plots: mass_plane.png (source-frame m1-m2, each event's 90% region),
                     reach.png (source-frame total mass against redshift, by observing run), counts.png (events per
                     run, by class and by detector network)
events/<event>/
  event.json         facts about the data and the file index: identity, the LVK analysis held, the LVK analysis segment
                     (trigger time, post-trigger duration, duration, start), the detectors the LVK used and those with
                     strain here, per detector the strain file's kind, rate, span, source (url, file, sha256),
                     channel vs the LVK's channels, NaN samples; PSD and calibration files and their sources; notes
  strain/<IFO>.npz   strain (float64), gps_start (int, GPS s), sample_rate (Hz), and source information: detector,
                     channel, kind, source_url, source_file, source_sha256, source_bytes, source_gps_start, release
  psd/<IFO>.txt      PSD of the LVK analysis: frequency [Hz], PSD [1/Hz]
  calibration/<IFO>.txt                     LVK calibration uncertainty envelope (PESummary priors/calibration):
                                            f, median amp, median phase, lower amp, lower phase, upper amp, upper phase
  calibration/<IFO>_raw.txt                 the raw envelope file, where the release has one (priors/calibration_raw)
  calibration/<IFO>_pesummary_envelope.txt  PESummary's calibration_envelope group (in band), where present
  lvk_posterior.parquet  all LVK samples, float64: the sampled parameters (incl. phase and geocent_time, absolute GPS),
                     detector- and source-frame masses, redshift, chi_eff, chi_p, final mass and spin, tidal parameters
                     (NS analyses), per-detector and network SNRs, log_likelihood, log_prior
  lvk_metadata.json  the LVK analysis as released: file, DOI, sha256, label, why this analysis is the one held,
                     `settings` (detectors, segment, band per detector, f_ref, roll-off, sampling rate, approximant,
                     waveform arguments, calibration model, marginalisations, sampler and its settings; with their
                     source in the release and anything assumed where the release lacks it), discrepancies between the
                     release's config copies, priors (as text), ln Z, ln BF and errors, software versions, the full
                     config, the other analyses in the release file
  lvk_posteriors/    the other LVK analyses held (below), where the release file has any:
    index.json                 their labels, folders, samplers, samples, ln BF, detectors, segment and band
    <analysis>/posterior.parquet   the posterior, with the columns of lvk_posterior.parquet
    <analysis>/metadata.json   as lvk_metadata.json, with the analysis' own `settings` and `files`: the PSD and
                               calibration files it used (the event's own where identical, `same_as_held`)
    <analysis>/psd/, calibration/  its PSD and calibration files, only where they differ from the event's own
  plots/posterior.png, asd.png, qtransform.png, calibration.png
```

`notes` in event.json (codes in events.parquet): `glitch_subtracted_strain`, `lvk_glitch_subtraction_not_public`
(the LVK analysed glitch-subtracted data that is not public; the file is GWOSC's), `channel_mismatch`, `gwosc_4k_only`,
`psd_from_gwtc1`, `nan_in_segment`, `lvk_settings_not_in_release`, `lvk_config_discrepancy`, `lvk_sky_fixed`,
`psd_inf_outside_band` (the LVK PSD is inf outside the analysis band, as released), `loud_transient_outside_segment`
(a loud glitch in the padding of the cut, outside the LVK analysis segment), `lvk_below_pe_threshold` (the LVK
analysed the candidate although its FAR misses the threshold for parameter estimation).

### Which LVK analysis is held

One per event: GWOSC's preferred analysis if it carries PSDs, else the IMRPhenomXPHM analysis (every BBH: XPHM; also
GW190814, GW190917, GW200210, for which the LVK released only BBH-model analyses); for the NS events with a tidal LVK
analysis, its low-spin tidal analysis (NRTidal for GW170817 and GW190425, IMRPhenomNSBH for the NSBHs), from the
release that has it with its PSDs. `lvk_metadata.json` `why_this_analysis` says which rule applied;
`analyses_in_release` lists the others in the same release file.

Besides it, every SEOBNRv5PHM analysis in the same release file is held in `lvk_posteriors/` (GWTC-4.1 onwards; the
earlier releases have SEOBNRv4PHM): C00:SEOBNRv5PHM for GWTC-4.1 and GWTC-5.0, and C00:SEOBNRv5PHM:Bilby, :RIFT and
:DINGO for GWTC-6.0. Their settings can differ from those of the analysis held (some ran at 4096 Hz to 1792 Hz where
the IMRPhenomXPHM analysis ran at 2048 Hz to 896 Hz), and are read from each analysis' config as for the analysis
held; `assumed` says where the config lacks one (DINGO's duration, from delta_f; the band of DINGO's importance
sampling). The strain cut of every detector contains the segment of each of them. `events.parquet`
`lvk_other_analyses` lists them per event.

### Strain

One file per detector the LVK analysis used:

- `lvk_glitch_subtracted`: the collaboration's glitch-subtracted strain, where it was released for that detector and
  the LVK analysed it (the subtracted channel of the published frame, unchanged);
- `gwosc_16k`: otherwise GWOSC's 16 kHz strain;
- `gwosc_4k`: GWOSC's 4 kHz strain where GWOSC has no 16 kHz file for the detector.

Each file is the LVK analysis segment plus 8 s on each side (whole GPS seconds) and keeps exactly the samples of the
source file (no resampling). The LVK segment is `[start, start + duration)`, start = trigger_time +
post_trigger_duration - duration (event.json `analysis_segment`):

```python
import json, numpy as np
ev = json.load(open("events/GW150914_095045/event.json"))
seg = ev["analysis_segment"]
z = np.load("events/GW150914_095045/strain/H1.npz")
x, t0, fs = z["strain"], int(z["gps_start"]), float(z["sample_rate"])
i0 = int(np.floor((seg["start"] - t0) * fs))              # the sample at or before the segment start
segment = x[i0:i0 + int(round(seg["duration"] * fs))]
```

## What this dataset deliberately does not contain

Choices that belong to an analysis, not to the data: a waveform model of ours, priors beyond the LVK's (bounds,
spin or tidal ranges), chirp-mass or search ranges, a calibration prior derived from the envelopes, detector selection
(a detector with a data gap is kept, with its NaN samples recorded), compile groups, "runnable" flags or any pipeline
flags. Each analysis derives these from the data and the LVK settings by its own rules.

## How to load

```python
import io, json, numpy as np, pandas as pd
from huggingface_hub import hf_hub_download, snapshot_download, HfFileSystem
R = "{repo_id}"                                          # or work on a local copy built with lvk-catalogue

events = pd.read_parquet(f"hf://datasets/{{R}}/events.parquet")                       # the index, no download
root = snapshot_download(R, repo_type="dataset", allow_patterns=["events/GW150914_095045/*", "events/GW150914_095045/**"])
ev = json.load(open(f"{{root}}/events/GW150914_095045/event.json"))                    # one event folder (~2 s)
z = np.load(hf_hub_download(R, "events/GW150914_095045/strain/H1.npz", repo_type="dataset"))   # a single file
with HfFileSystem().open(f"datasets/{{R}}/events/GW150914_095045/lvk_posterior.parquet", "rb") as f:
    post = pd.read_parquet(f, columns=["chirp_mass", "mass_ratio"])                    # in memory, chosen columns
root = snapshot_download(R, repo_type="dataset")                                      # everything
```

The Hub's viewer table (`metadata.jsonl`) has every `events.parquet` column and each event's four plots; with the
`datasets` library: `datasets.load_dataset(R, split="train")`.

## Sources

{SOURCES}
## Licence and attribution

The data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), as are the upstream data.
They are derived from data and products of the LIGO Scientific Collaboration, the Virgo Collaboration and the KAGRA
Collaboration, obtained from the Gravitational Wave Open Science Center (https://gwosc.org) and the collaborations'
Zenodo releases listed above. If you use them, please acknowledge GWOSC and the LVK as GWOSC asks
(https://gwosc.org/acknowledgement/), and cite the catalogue papers (GWTC-2.1, GWTC-3, GWTC-4.0/4.1, GWTC-5.0,
GWTC-6.0) and the data releases above. This dataset is not an LVK product: errors in it are ours.

## Known limitations (see `notes` in each event.json and the code repository's README)

- Not included: the 142 O4 candidates without published LVK PE (no LVK PSD, calibration or posterior exists for them).
- GWTC-1 GW170817: the samples have no phase, polarisation or coalescence time (the LVK fixed the sky), and the release
  has no config (its settings are the GWTC-1 paper's: note `lvk_settings_not_in_release`); its posterior plot has no
  waveform band. Its posterior columns are renamed to the names used elsewhere (`lvk_metadata.json` lists the
  release's names).
- O4b: for 23 events the LVK analysed BayesWave glitch-subtracted data that is not public; the strain here is GWOSC's
  (note `lvk_glitch_subtraction_not_public`).
- GW190720_000836: the GWOSC V1 strain is NaN over the first 2.3 s of the LVK segment (note `nan_in_segment`); the
  LVK analysed V1 from its own frames.
- GW250206_212530: an NSBH candidate with a FAR of 2.7 per year, which the LVK analysed but left out of the GWTC-6.0
  paper's figures (note `lvk_below_pe_threshold`).
- GW250207_115645: GWOSC released 9 s of H1, which contain the LVK segment; the padding of the cut is NaN.
- GW170729_185629, GW170809_082821: no V1 PSD in GWTC-2.1; V1's PSD is the GWTC-1 one (note `psd_from_gwtc1`).
"""
    return "\n".join(yaml) + body
