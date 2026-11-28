# lvk-catalogue

Builds, from scratch and reproducibly, a dataset of analysis inputs for **every event of the LVK catalogue with
published parameter estimation: 283 events** (GWTC-1, GWTC-2.1, GWTC-3, GWTC-4.1, GWTC-5.0): strain around each
event, the PSDs and calibration envelopes the LVK used, the LVK posterior samples and metadata, and an analysis
configuration taken from the LVK's own analysis of the event. Everything is downloaded from GWOSC, Zenodo and the
LIGO DCC; nothing else is needed.

| class | events | |
|---|---|---|
| BBH | 273 | GWTC-2.1 O1 / O2 / O3a 3 / 7 / 41, GWTC-3 O3b 32, GWTC-4.1 O4a 86, GWTC-5.0 O4b 104 |
| BNS | 2 | GW170817 (GWTC-1), GW190425 |
| NSBH | 8 | GW190814, GW190917_114630, GW191219_163120, GW200115_042309, GW200210_092254, GW230518_125908, GW230529_181500, and the GWTC-3 marginal candidate GW200105_162426 |

Class (`class` in events.parquet) and confident / marginal (`selection`) are columns, and filters
(`--class BBH NSBH BNS`, `--selection confident marginal`), not the scope.

**Known exclusion: the 109 O4 candidates without published PE** (52 O4a, 57 O4b; p_astro >= 0.5 but FAR > 1/yr, for
which the LVK released no PE, plus GW240406_062847 and GW230630_070659, which have none in any release). They have
no LVK PSD, calibration or posterior, so the event-folder format (whose PSD and config come from the LVK analysis)
does not fit them. They are left out on purpose, not by oversight; adding them would need our own PSD estimates.

## Rebuild

```bash
git clone https://github.com/james-alvey-42/lvk-catalogue && cd lvk-catalogue
git checkout v1.0                          # the tag a published copy names in its card
uv sync                                    # Python 3.12, pinned by uv.lock
uv run lvk-catalogue all --out dataset     # fetch, build, plots, validate
```

`dataset/` is the product: use it locally as it is. Publishing it is optional:

```bash
uv run lvk-catalogue publish --repo-id <namespace>/<name> --tag v1.0    # any Hugging Face namespace; private by default
uv run lvk-catalogue download --repo-id <namespace>/<name> --out copy  # get a published copy back
uv run lvk-catalogue validate --out copy                              # and check it
```

One published copy is `alveyjbg/lvk-catalogue` on Hugging Face (private).

What `all` costs: about 0.4 TB of downloads (the 16 kHz GWOSC files are 4096 s long, ~0.5 GB per detector and
event; the PE files ~100 GB), streamed: each file is downloaded, verified, cut or extracted, and deleted, so the
disk holds only a few files at a time plus the result (a few GB). Time is set by the download rate (GWOSC).

### Stages and options

```
uv run lvk-catalogue fetch      download + verify + extract/cut into the work folder  (resumable)
uv run lvk-catalogue build      write the dataset folder from the work folder           (no network)
uv run lvk-catalogue plots      draw the plots, rewrite the index files
uv run lvk-catalogue validate   check the dataset folder
uv run lvk-catalogue all        the four in order
```

Every stage is idempotent and resumable: finished events are skipped, partial downloads continue. Options (also as
environment variables):

| option | env | default | |
|---|---|---|---|
| `--out` | `LVK_CATALOGUE_OUT` | `./dataset` | the dataset folder |
| `--work` | `LVK_CATALOGUE_WORK` | `./work` | downloads in progress, extracted inputs, logs (`work/logs/`) |
| `--events E ...` | | all 283 | a subset (names as `GW150914_095045`) |
| `--class` | | all | `BBH`, `NSBH`, `BNS` |
| `--selection` | | both | `confident`, `marginal` |
| `--max-downloads` | `LVK_CATALOGUE_MAX_DOWNLOADS` | 3 | concurrent downloads (please keep it small) |
| `--min-free-gb` | `LVK_CATALOGUE_MIN_FREE_GB` | 20 | no download starts that would leave less free disk |
| `--threads` | `LVK_CATALOGUE_THREADS` | 4 | processes for plots, BLAS threads |
| `--nice` | `LVK_CATALOGUE_NICE` | 10 | niceness increment |
| `--keep-raw` | | off | keep the downloaded source files |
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
  config.json        analysis settings, paths relative to this folder
  strain/<IFO>.npz   strain (float64), gps_start, sample_rate, detector, channel, kind, source_url, source_file,
                     source_sha256, source_bytes, source_gps_start, release
  psd/<IFO>.txt      PSD (f, S) of the LVK analysis
  calibration/<IFO>.txt, <IFO>_raw.txt, <IFO>_pesummary_envelope.txt
  lvk_posterior.parquet, lvk_metadata.json
  plots/posterior.png, asd.png, qtransform.png, calibration.png
```

Details are in the dataset card (written by `src/lvk_catalogue/card.py`).

## Design decisions

The selection and the per-event choices are those of the speed-limit project's catalogue
(`data/catalogue/README.md` and `results/catalogue/make_configs.py` in the speed-limit repository, assembled
2026-11-08 to 11-11), ported here and checked to reproduce its 273 BBH and 10 NS configurations (`lvk-catalogue compare`). In short:

1. **Selection** (`select.py`): every event of GWOSC's cumulative `GWTC` list (`selection = confident`; each
   catalogue's own confidence definition) and of the GWTC-1/2.1/3 marginal lists (`marginal`; only GW200105_162426
   has PE), with a file in the latest PE release of its catalogue (GW170817: GWTC-1, LIGO-P1800370). Class from
   GWOSC's median source masses with a 3 Msun threshold: BNS m1 < 3, NSBH m2 < 3 <= m1, BBH otherwise. Superseded
   releases are skipped on purpose: GWTC-4.0 PE (GWTC-4.1 re-analysed O4a), GWTC-3 v1, GWTC-2.1 v1, GWTC-5.0 v6
   (`sources.py`). Discovery-paper releases are used only where an NS event's followed analysis lives there.
2. **The LVK analysis followed.** BBH (`pe.default_analysis`): GWOSC's preferred analysis if it carries PSDs; for
   the GWTC-2.1/3 "Mixed" samples (no PSDs of their own) the IMRPhenomXPHM analysis, read from the nocosmo file. In
   practice: `C01:IMRPhenomXPHM` (GWTC-2.1/3) and `C00:IMRPhenomXPHM-SpinTaylor` (GWTC-4.1/5.0; one `C01:`).
   Its config, PSDs, calibration and priors define `config.json` (`config.py`, a port of make_configs.py).
   NS events (`sources.NS_ANALYSIS`): the analysis speed-limit's NS catalogue pass compares with
   (results/catalogue_ns/README.md, PI decisions D1, D5, D7):

   | event | analysis | release | route |
   |---|---|---|---|
   | GW170817 | IMRPhenomPv2NRT_lowSpin | GWTC-1 (P1800370; PSDs P1900011, calibration P1900040) | tidal (`lvk_nrtidal_v1`, `lvk_sky_fixed`) |
   | GW190425_081805 | PhenomDNRT-LS | discovery (LIGO-P2000026) | tidal (`lvk_nrtidal_v1`) |
   | GW190814_211039, GW190917_114630, GW200210_092254 | C01:IMRPhenomXPHM | GWTC-2.1 / GWTC-3 | xphm (LVK ran BBH models only; `ns_pass_xphm`) |
   | GW191219_163120, GW200115_042309 | C01:IMRPhenomNSBH:LowSpin | GWTC-3 | tidal (GW200115: `config_mismatch`, the run's own config copy) |
   | GW200105_162426 | C01:PhenomNSBH_low_spin | discovery (LIGO-P2100143; its PSDs) | tidal (`marginal`) |
   | GW230518_125908 | C00:IMRPhenomNSBH:LowSpin | GWTC-4.1 | tidal |
   | GW230529_181500 | IMRPhenomNSBH | discovery (zenodo 10845779; its PSDs) | tidal (single detector, L1) |

   The xphm route builds the config exactly as for a BBH; the tidal route ports make_configs_tidal.py
   (`config_tidal.py`: NS prior with spin and tidal bounds, waveform, search M_c range). A future event without a
   precedent would follow GWOSC's preferred analysis (the BBH rule). The chosen analysis is in `config.json`
   (`lvk.analysis`, `lvk.file`) and `lvk_metadata.json`.
3. **Strain** (`strain.py`), per detector of that analysis:
   - the collaboration's **glitch-subtracted** frame where one was released for the detector (GWTC-2.1 zenodo
     6477075, GWTC-3 5546679, and the GWTC-4.0 frames 16857059, which are still the only O4a ones; GWTC-4.1
     re-analysed the same events with the same channels): the subtracted channel, unchanged;
   - otherwise **GWOSC 16 kHz**: GWOSC's 4 kHz files are decimated with a filter that is about 1% low in band, and
     the LVK analysed the 16 kHz data;
   - for GW170817 L1, the GWTC-1 analysis' C02 glitch-subtracted frame (LIGO-T1700406 v3); GEO (G1) is skipped;
   - **GWOSC 4 kHz** only where GWOSC has no 16 kHz file for the detector (6 detectors: GW170608 H1 and GW170729 V1
     from the GWTC-1 event release, four O3a Virgo detectors from the bulk archive; flags `4k_fallback`,
     `v1_4k_fallback`).

   Every NS event thus has 16 kHz strain (the BNS pipeline integrates to 2048 Hz, the 4 kHz files' Nyquist frequency).
   Segments are the LVK analysis' own (128 s for the BNSs, GW230518 and GW230529).
   Every kind is cut to the analysis segment plus 8 s each side, in whole GPS seconds, keeping the source samples
   exactly. The analysis segment is cut as speed-limit's `speedlimit.catalogue.segment` cuts it (start on the
   4096 Hz grid); `data/reference_segments.json` holds the sha256 of every segment as speed-limit cut it, and
   `validate` checks every npz against it.
4. **PSDs and calibration**: the ones stored in the PE release file for that analysis (PESummary `psds/<IFO>`,
   `priors/calibration/<IFO>`, `priors/calibration_raw/<IFO>`, `calibration_envelope/<IFO>`), as text.
   The calibration prior in `config.json` is the analysis' analytic `recalib_*` prior where the file has one,
   else the envelope read as bilby reads it (`calib.py`).
5. **Data-gap rules** (speed-limit PI decisions, flagged in the config):
   - GW170729_185629 and GW170809_082821 have no V1 PSD in GWTC-2.1: V1's PSD is the GWTC-1 one (LIGO-P1900011),
     flag `psd_from_gwtc1`;
   - GW190720_000836: GWOSC's V1 strain is NaN over the first 2.3 s of the analysis segment: V1 is dropped, flag
     `v1_dropped_gwosc_gap`.
6. **Known gaps upstream** (flags): for 23 O4b events the LVK analysed BayesWave glitch-subtracted data that is not
   public (`o4b_glitch_subtraction_not_public`; the GWOSC strain is used); a calibration-version difference
   (`channel_mismatch`); the LVK's O4 XPHM uses SpinTaylor precession (`lvk_precession_spintaylor`).
7. **Posterior columns** (`pe.posterior_columns`): the 15 sampled parameters (chirp_mass, mass_ratio, a_1, a_2,
   tilt_1, tilt_2, phi_12, phi_jl, theta_jn, luminosity_distance, ra, dec, psi, phase, geocent_time), detector-
   and source-frame masses, redshift, chi_eff, chi_p, final mass and spin, per-detector matched-filter and optimal
   SNRs, network SNRs, log_likelihood, log_prior; float64, all samples. The recalibration columns and the many
   re-parametrisations are left out (they are in the release file that `lvk_metadata.json` names).

## Code layout

```
src/lvk_catalogue/
  cli.py         the command line
  sources.py     releases, URLs, fixed per-event decisions
  snapshot.py    upstream metadata -> data/snapshot/ (committed)
  select.py      the 283 events, their class, selection and PE files
  net.py         resumable, verified, polite downloads
  pe.py          PE file: inspect analyses, choose one, extract PSD / calibration / posterior / metadata
  strain.py      strain source per detector, fetch + cut, the analysis-segment rule
  config.py      config.json (port of make_configs.py)        calib.py  envelope -> calibration prior
  config_tidal.py  config.json of the NS events on the tidal route (port of make_configs_tidal.py)
  fetch.py       the fetch stage; `manifest` writes data/manifest.json
  build.py       the dataset folder, index files               card.py   the dataset card
  plots.py       the plots (+ plotting.py, style/)            validate.py, compare.py, publish.py
  data/          snapshot/, manifest.json, reference_segments.json
tests/           unit tests; test_end_to_end.py (GW150914, network: `uv run pytest -m network`)
```

### Maintainer commands

```
uv run lvk-catalogue snapshot --refresh       re-snapshot the upstream metadata (then review the diff)
uv run lvk-catalogue manifest                 write data/manifest.json from a complete fetch
uv run lvk-catalogue compare --reference <speed-limit checkout> [--write-reference]
                                              fresh-vs-speed-limit comparison; writes data/reference_segments.json
```

## Licence

Code: MIT. The dataset is CC BY 4.0 and derives from LIGO/Virgo/KAGRA data from GWOSC and the LVK's Zenodo
releases; see the dataset card for the attribution.
