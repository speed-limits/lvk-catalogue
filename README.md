# lvk-catalogue

Builds, from scratch and reproducibly, a dataset for **every event of the LVK catalogue with published parameter
estimation: 351 events** (GWTC-1, GWTC-2.1, GWTC-3, GWTC-4.1, GWTC-5.0, GWTC-6.0): the strain around each event and what the
LVK did (one of its published analyses: PSDs, calibration envelopes, posterior samples, settings, priors and
evidences, as released). Data and LVK facts only: no analysis choices of ours. Everything is downloaded from GWOSC,
Zenodo and the LIGO DCC; nothing else is needed.

| class | events | |
|---|---|---|
| BBH | 340 | GWTC-2.1 O1 / O2 / O3a 3 / 7 / 41, GWTC-3 O3b 32, GWTC-4.1 O4a 86, GWTC-5.0 O4b 104, GWTC-6.0 O4c 67 |
| BNS | 2 | GW170817 (GWTC-1), GW190425 |
| NSBH | 9 | GW190814, GW190917_114630, GW191219_163120, GW200115_042309, GW200210_092254, GW230518_125908, GW230529_181500, GW250206_212530, and the GWTC-3 marginal candidate GW200105_162426 |

Class (`class` in events.parquet) and confident / marginal (`selection`) are columns, and filters
(`--class BBH NSBH BNS`, `--selection confident marginal`), not the scope.

**Known exclusion: the 142 O4 candidates without published PE** (52 O4a, 57 O4b, 33 O4c; p_astro >= 0.5 but FAR > 1/yr,
for which the LVK released no PE, plus GW240406_062847 and GW230630_070659, which have none in any release, and
GW250210_123213, which the LVK vetoed). They have
no LVK PSD, calibration or posterior, so the event-folder format (whose PSD and config come from the LVK analysis)
does not fit them. They are left out on purpose, not by oversight; adding them would need our own PSD estimates.

## Rebuild

```bash
git clone https://github.com/speed-limits/lvk-catalogue && cd lvk-catalogue
git checkout v1.1                          # the tag a published copy names in its card
uv sync                                    # Python 3.12, pinned by uv.lock
uv run lvk-catalogue all --out dataset     # fetch, build, plots, validate
```

`dataset/` is the product: use it locally as it is. Publishing it is optional:

```bash
uv run lvk-catalogue publish --repo-id <namespace>/<name> --tag v1.1    # any Hugging Face namespace; private by default
uv run lvk-catalogue download --repo-id <namespace>/<name> --out copy  # get a published copy back
uv run lvk-catalogue validate --out copy                              # and check it
```

One published copy is [`speed-limits/lvk-catalogue`](https://huggingface.co/datasets/speed-limits/lvk-catalogue) on Hugging Face (private for now).

What `all` costs: about 0.55 TB of downloads (the 16 kHz GWOSC files are 4096 s long, ~0.5 GB per detector and
event; the PE files ~150 GB), streamed: each file is downloaded, verified, cut or extracted, and deleted, so the
disk holds only a few files at a time plus the result (a few GB). Time is set by the download rate (GWOSC).

### Stages and options

```
uv run lvk-catalogue fetch      download + verify + extract/cut into the work folder  (resumable)
uv run lvk-catalogue build      write the dataset folder from the work folder           (no network)
uv run lvk-catalogue plots      draw the plots, rewrite the index files
uv run lvk-catalogue validate   check the dataset folder
uv run lvk-catalogue all        the four in order
uv run lvk-catalogue fetch-extra  download the PE files again and extract the other LVK analyses (SEOBNRv5PHM)
uv run lvk-catalogue build-extra  write them into the event folders (lvk_posteriors/), rewrite the index files
```

Every stage is idempotent and resumable: finished events are skipped, partial downloads continue. Options (also as
environment variables):

| option | env | default | |
|---|---|---|---|
| `--out` | `LVK_CATALOGUE_OUT` | `./dataset` | the dataset folder |
| `--work` | `LVK_CATALOGUE_WORK` | `./work` | downloads in progress, extracted inputs, logs (`work/logs/`) |
| `--events E ...` | | all 351 | a subset (names as `GW150914_095045`) |
| `--class` | | all | `BBH`, `NSBH`, `BNS` |
| `--selection` | | both | `confident`, `marginal` |
| `--release` | | all | the events of these catalogues, e.g. `GWTC-6.0` |
| `--max-downloads` | `LVK_CATALOGUE_MAX_DOWNLOADS` | 3 | concurrent downloads (please keep it small) |
| `--min-free-gb` | `LVK_CATALOGUE_MIN_FREE_GB` | 20 | no download starts that would leave less free disk |
| `--threads` | `LVK_CATALOGUE_THREADS` | 4 | processes for plots, BLAS threads |
| `--nice` | `LVK_CATALOGUE_NICE` | 10 | niceness increment |
| `--keep-raw` | | off | keep the downloaded source files |
| `--keep-pe` | | off | keep the PE release files only (~150 GB) |
| `--repo-id` | `LVK_CATALOGUE_REPO_ID` | none | Hugging Face repo for publish / download (and the card's loading example) |

Keep caches off a small home directory if needed: `UV_CACHE_DIR`, `HF_HOME`, `MPLCONFIGDIR`, `XDG_CACHE_HOME`.

### Reproducibility

- **Inputs are pinned.** `src/lvk_catalogue/data/snapshot/` is a committed snapshot of the upstream metadata (GWOSC
  event list and per-event records, Zenodo file lists with md5s). The selection and every URL come from it, not
  from the live portals. `src/lvk_catalogue/data/manifest.json` lists every upstream file the dataset is built
  from with its size, md5 (Zenodo's) and sha256 (recorded at download; GWOSC and the DCC publish none). `fetch`
  verifies every download against both: an upstream change stops that file instead of silently changing the data.
- **Outputs are deterministic.** The npz files are written with a fixed zip timestamp; text and JSON are formatted
  deterministically; parquet is written by the pinned pyarrow. Rebuilding from the same commit gives the same
  `SHA256SUMS` for the data files. The plots are reproducible on the same platform (the waveform draws are seeded),
  but PNG bytes may differ across machines (fonts, LaTeX availability: set `LVK_CATALOGUE_USETEX=0/1`).
- **The card records the build.** The dataset's README.md names the code commit (and tag) and the command.

## The dataset

```
README.md            dataset card (contents, sources and DOIs, CC BY 4.0 attribution, how to load, code commit)
SHA256SUMS           every file
events.parquet       one row per event (also events.csv)
metadata.jsonl       Hugging Face viewer gallery (one row per event with its four plots)
events/<event>/
  event.json         data facts and file index: the LVK segment, detectors (the LVK's, with strain), per-detector
                     strain kind / rate / span / source / channel / NaN samples, PSD and calibration sources, notes
  strain/<IFO>.npz   strain (float64), gps_start, sample_rate, detector, channel, kind, source_url, source_file,
                     source_sha256, source_bytes, source_gps_start, release
  psd/<IFO>.txt      PSD (f, S) of the LVK analysis
  calibration/<IFO>.txt, <IFO>_raw.txt, <IFO>_pesummary_envelope.txt
  lvk_posterior.parquet  the LVK posterior samples
  lvk_metadata.json  the LVK analysis as released, with its `settings` (segment, band, f_ref, roll-off, sampling rate,
                     approximant, waveform arguments, calibration model, sampler) and where each came from
  plots/posterior.png, asd.png, qtransform.png, calibration.png
```

Details are in the dataset card (written by `src/lvk_catalogue/card.py`).

### What this dataset deliberately does not contain

Only data and what the LVK did. It holds no choices of any analysis of ours: no waveform model, no priors beyond the
LVK's own (as the release writes them), no chirp-mass or search ranges, no calibration prior derived from the
envelopes, no detector selection (a detector whose strain has a gap is kept, its NaN samples recorded), no compile
groups, "runnable" flags or pipeline flags. Each analysis derives those from the data and the LVK settings by its
own rules (for speed-limit, an adapter that builds its configs from this dataset).

## Design decisions

The selection, the LVK analysis held per event, the strain sources and the segment are those of the speed-limit
project's catalogue (its `data/catalogue/README.md`, `results/catalogue/make_configs.py` and
`results/catalogue_ns/`), ported here; `lvk-catalogue compare` checks that the data and the LVK facts reproduce
speed-limit's files bit for bit (strain, PSDs, calibration, PE files) and its configs' LVK fields (segment, band,
f_ref, roll-off, analysis, nsamples, ln BF, channels). In short:

1. **Selection** (`select.py`): every event of GWOSC's cumulative `GWTC` list (`selection = confident`; each
   catalogue's own confidence definition) and of the GWTC-1/2.1/3 marginal lists (`marginal`; only GW200105_162426
   has PE), with a file in the latest PE release of its catalogue (GW170817: GWTC-1, LIGO-P1800370). Class from
   GWOSC's median source masses with a 3 Msun threshold: BNS m1 < 3, NSBH m2 < 3 <= m1, BBH otherwise. Superseded
   releases are skipped on purpose: GWTC-4.0 PE (GWTC-4.1 re-analysed O4a), GWTC-3 v1, GWTC-2.1 v1, GWTC-5.0 v6
   (`sources.py`). Discovery-paper releases are used only where an NS event's held analysis lives there.
2. **Which LVK analysis is held** (a curation rule; one analysis per event; `sources.py`). Default
   (`pe.default_analysis`): GWOSC's preferred analysis if it carries PSDs; for the GWTC-2.1/3 "Mixed" samples (no PSDs
   of their own) the IMRPhenomXPHM analysis, read from the nocosmo file. This gives `C01:IMRPhenomXPHM` (GWTC-2.1/3)
   and `C00:IMRPhenomXPHM-SpinTaylor` (GWTC-4.1/5.0/6.0; one `C01:`) for every BBH. NS events with a tidal LVK analysis
   hold its low-spin tidal analysis, from the release that has it with its PSDs (`sources.NS_ANALYSIS`):

   | event | analysis | release |
   |---|---|---|
   | GW170817 | IMRPhenomPv2NRT_lowSpin | GWTC-1 (P1800370; PSDs P1900011, calibration P1900040) |
   | GW190425_081805 | PhenomDNRT-LS | discovery (LIGO-P2000026; the GWTC-2.1 file has no PSDs, config or priors) |
   | GW190814_211039, GW190917_114630, GW200210_092254 | C01:IMRPhenomXPHM (default rule: the LVK released only BBH-model analyses) | GWTC-2.1 / GWTC-3 |
   | GW191219_163120, GW200115_042309 | C01:IMRPhenomNSBH:LowSpin | GWTC-3 |
   | GW200105_162426 | C01:PhenomNSBH_low_spin | discovery (LIGO-P2100143; with its PSDs) |
   | GW230518_125908 | C00:IMRPhenomNSBH:LowSpin | GWTC-4.1 |
   | GW230529_181500 | IMRPhenomNSBH | discovery (zenodo 10845779; with its PSD) |
   | GW250206_212530 | C00:IMRPhenomNSBH:Bilby:multiband | GWTC-6.0 |

   `lvk_metadata.json` records the rule that applied (`why_this_analysis`) and lists the release file's other
   analyses (`analyses_in_release`). **One analysis per event, not several:** each further analysis would add its own
   posterior (tens of MB for the BBHs), PSDs and calibration (they differ between analyses of the same event), roughly
   tripling the dataset; the release files stay one URL away (`lvk_metadata.json` `url`), and the code could add a
   `lvk/<analysis>/` layout later without changing the strain.
3. **The LVK's settings** (`lvk.py`), read from the release: the config (`config_file/config`) for the default
   rule; for the NS analyses of `NS_ANALYSIS` the run's own config copy (`meta_data/other/config_file`) and
   `meta_data`. LALInference configs have no trigger time: GWOSC's GPS time, with LALInference's default post-trigger
   duration (2 s) and roll-off (0.4 s). Where the release lacks a setting, `settings.assumed` and an
   `lvk_settings_not_in_release` note say what is assumed (GW170817, GW190425, GW231123). Where the release's config
   copies disagree (GW200115_042309: 128 s / 4096 Hz in `config_file`, 64 s / 8192 Hz in the run's copy and
   `meta_data`), `config_discrepancies` and an `lvk_config_discrepancy` note record both and which the segment follows.
4. **Strain** (`strain.py`), per detector the LVK analysis used:
   - the collaboration's **glitch-subtracted** frame where one was released for the detector and the LVK's configs read
     a glitch-subtracted channel (a frame can also span a neighbouring event: GW250725_040944 is in the L1 frame of
     GW250725_042050) (GWTC-2.1 zenodo
     6477075, GWTC-3 5546679, and the GWTC-4.0 frames 16857059, which are still the only O4a ones; GWTC-4.1
     re-analysed the same events with the same channels; GWTC-6.0 25204047; GW170817 L1: the GWTC-1 C02 frame,
     LIGO-T1700406 v3): the subtracted channel, unchanged;
   - otherwise **GWOSC 16 kHz**: GWOSC's 4 kHz files are decimated with a filter that is about 1% low in band, and
     the LVK analysed the 16 kHz data; so every NS event, and every BBH, has 16 kHz strain where GWOSC has it;
   - **GWOSC 4 kHz** only where GWOSC has no 16 kHz file for the detector (6 detectors: GW170608 H1 and GW170729 V1
     from the GWTC-1 event release, four O3a Virgo detectors from the bulk archive; note `gwosc_4k_only`).
   GEO (G1, GW170817) is not included: no LVK analysis used it.

   Every kind is cut to the LVK analysis segment plus 8 s each side (whole GPS seconds), keeping the source samples
   exactly. `data/reference_segments.json` holds the sha256 of every segment up to GWTC-5.0 as speed-limit's
   `speedlimit.catalogue.segment` cut it from its own files; `validate` checks those npz files against it.
5. **PSDs and calibration**: the ones stored in the PE release file for that analysis (PESummary `psds/<IFO>`,
   `priors/calibration/<IFO>`, `priors/calibration_raw/<IFO>`, `calibration_envelope/<IFO>`), as text.
   GW170729_185629 and GW170809_082821 have no V1 PSD in GWTC-2.1: `psd/V1.txt` is the GWTC-1 PSD release's
   (LIGO-P1900011; note `psd_from_gwtc1`).
6. **Facts recorded as notes** (event.json): the 23 O4b events whose LVK analysis used BayesWave glitch-subtracted
   data that is not public (`lvk_glitch_subtraction_not_public`; the strain is GWOSC's); calibration-version
   channel differences (`channel_mismatch`); GW190720_000836, whose GWOSC V1 strain is NaN over the first 2.3 s of the
   LVK segment (`nan_in_segment`; the file is kept as GWOSC published it); GW250206_212530, which the LVK analysed
   although its FAR (2.7 per year) misses the GWTC-6.0 threshold for PE (`lvk_below_pe_threshold`). GW250207_115645: H1
   was not yet in observing mode, and GWOSC released 9 s of it, which contain the LVK segment (8 s) but not the padding
   (`nan_runs` of its strain entry).
7. **Posterior columns** (`pe.posterior_columns`): the 15 sampled parameters (chirp_mass, mass_ratio, a_1, a_2,
   tilt_1, tilt_2, phi_12, phi_jl, theta_jn, luminosity_distance, ra, dec, psi, phase, geocent_time), detector-
   and source-frame masses, redshift, chi_eff, chi_p, final mass and spin, the tidal parameters of NS analyses,
   per-detector matched-filter and optimal SNRs, network SNRs, log_likelihood, log_prior; float64, all samples. The
   recalibration columns and the many re-parametrisations are left out (they are in the release file).

## Code layout

```
src/lvk_catalogue/
  cli.py         the command line
  sources.py     releases, URLs, fixed per-event decisions
  snapshot.py    upstream metadata -> data/snapshot/ (committed)
  select.py      the 351 events, their class, selection and PE files
  net.py         resumable, verified, polite downloads
  pe.py          PE file: inspect analyses, choose one, extract PSD / calibration / posterior / metadata
  strain.py      strain source per detector, fetch + cut
  lvk.py         the LVK analysis' settings as the release states them (segment, band, model, sampler), discrepancies
  event.py       event.json: data facts, notes
  fetch.py       the fetch stage (and fetch-extra); `manifest` writes data/manifest.json
  extras.py      the other LVK analyses of an event (lvk_posteriors/): their posteriors, settings and files
  build.py       the dataset folder, index files               card.py   the dataset card
  plots.py       the plots (+ plotting.py, style/)            validate.py, compare.py, publish.py
  data/          snapshot/, manifest.json, reference_segments.json
tests/           unit tests; test_end_to_end.py (GW150914, network: `uv run pytest -m network`)
```

### Maintainer commands

```
uv run lvk-catalogue snapshot --refresh       re-snapshot the upstream metadata (then review the diff)
uv run lvk-catalogue manifest                 write data/manifest.json and data/expected_SHA256SUMS from a complete dataset
uv run lvk-catalogue compare --reference <speed-limit checkout> [--write-reference]
                                              data and LVK facts vs speed-limit; writes data/reference_segments.json
```

### Adding a release

Add its Zenodo records, run and counts to `sources.py`, take the snapshot, and add its events to a published copy of the
previous version; the events that are not in the work folder keep their manifest entries:

```
uv run lvk-catalogue snapshot --refresh
uv run lvk-catalogue download --repo-id <namespace>/<name> --revision v1.0 --out dataset
uv run lvk-catalogue fetch --release GWTC-6.0      then build and plots, with the same option
uv run lvk-catalogue manifest                      then validate --require-plots, on the whole dataset
```

### Adding the other LVK analyses

`fetch-extra` downloads the PE file of each event again (verified against the manifest), keeps every SEOBNRv5PHM
analysis besides the one the folder holds, and deletes the file; `build-extra` writes them into the event folders of
a dataset, leaving every other file as it is:

```
uv run lvk-catalogue download --repo-id <namespace>/<name> --revision v1.1 --out dataset
uv run lvk-catalogue fetch-extra --release GWTC-4.1 GWTC-5.0 GWTC-6.0
uv run lvk-catalogue build-extra                   then manifest and validate --require-plots
```

## Licence

Code: MIT. The dataset is CC BY 4.0 and derives from LIGO/Virgo/KAGRA data from GWOSC and the LVK's Zenodo
releases; see the dataset card for the attribution.
