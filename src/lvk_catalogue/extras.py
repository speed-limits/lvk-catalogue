"""The other LVK analyses of an event: every SEOBNRv5PHM analysis in its PE release file besides the one the folder
holds (fetch.is_extra), each with its posterior, its metadata and its own settings.

    lvk-catalogue fetch-extra [--events E ...]     download the PE files again and extract them (fetch.extra_event)
    lvk-catalogue build-extra [--events E ...]     write them into the event folders of a dataset, then the index files

Per event, into events/<event>/lvk_posteriors/:
    index.json                       the analyses held here: label, folder, sampler, samples, ln BF and band
    <folder>/posterior.parquet       the posterior, with the columns of lvk_posterior.parquet (pe.posterior_columns)
    <folder>/metadata.json           the release's metadata of the analysis (as lvk_metadata.json), its settings
                                     (detectors, segment, band, sampling frequency, f_ref: lvk.analysis_settings) and
                                     model settings, and the PSD and calibration files it used
    <folder>/psd/<IFO>.txt           its PSD, only where it differs from the folder's psd/<IFO>.txt (or there is none)
    <folder>/calibration/<IFO>*.txt  likewise for its calibration files
The strain is the event's own: its cuts contain the segment of every analysis held here (checked by validate).
"""
import copy as _copy
import json
import re
from pathlib import Path

import numpy as np

from .fetch import label_folder  # noqa: F401  (the folder of an analysis label)
from .lvk import analysis_settings, model_settings, parse_dict
from .util import dump, load

FOLDER = "lvk_posteriors"
# the work files of pe.extract -> the path of the same kind of file in an event folder
KINDS = {"psd": "psd/{d}.txt", "calibration": "calibration/{d}.txt", "calibration_raw": "calibration/{d}_raw.txt",
         "calibration_envelope": "calibration/{d}_pesummary_envelope.txt"}


def settings(sel, rec):
    """lvk.analysis_settings of an extra analysis (an inspect record), for configs the default rule does not read: a
    band given as one number (GW230529_181500's single-detector runs) and DINGO's (no duration: 1 / meta_data delta_f;
    the band of its importance sampling, which sets its posterior, where the config updates it)"""
    r = _copy.deepcopy(rec)
    c = dict(r.get("config") or {})
    assumed = []
    dets = re.findall(r"[HLVKG]1", str(c.get("detectors") or r.get("md_IFOs") or ""))
    for key in ("minimum-frequency", "maximum-frequency"):
        v = c.get(key)
        if v not in (None, "None") and ":" not in str(v):
            c[key] = "{" + ", ".join(f"{d}:{float(v):g}" for d in dets) + "}"
    if "duration" not in c and "seglen" not in c and r.get("md_delta_f"):
        c["duration"] = str(1.0 / float(r["md_delta_f"]))
        assumed.append(f"no duration in the config: 1 / meta_data delta_f = {c['duration']} s")
    r["config"] = c
    S = analysis_settings(sel, r)
    m = re.search(r"maximum_frequency\s*:\s*(\{[^}]*\})", str(c.get("importance-sampling-updates") or ""))
    if m:
        fmax = {k: float(v) for k, v in parse_dict(m.group(1)).items() if k in S["detectors"]}
        if fmax:
            assumed.append(f"the band of the importance sampling (importance-sampling-updates): f_max {fmax}, "
                           f"where the config's maximum-frequency is {S['f_max']}")
            S["f_max"] = fmax
    S["assumed"] = S["assumed"] + assumed
    return S


def _same(a, b):
    try:
        x, y = np.loadtxt(a), np.loadtxt(b)
    except Exception:  # noqa: BLE001
        return False
    return x.shape == y.shape and bool(np.array_equal(x, y, equal_nan=True))


def write_event(sel, work_dir, E):
    """the extra analyses of an event (work_dir: <work>/pe/<event>/lvk_posteriors, from fetch.extra_event) into its
    folder E. Returns the index (a list, empty where the release file has none)."""
    from .build import copy
    done = load(Path(work_dir) / "done.json")
    recs = {r["analysis"]: r for r in load(Path(work_dir) / "analyses.json")}
    out = Path(E) / FOLDER
    index, keep = [], set()
    for a in done["analyses"]:
        W = Path(work_dir) / a["folder"]
        meta = load(W / "metadata.json")
        rec = recs[a["analysis"]]
        files, empty = {}, []
        for p in sorted((W / "files").glob("*.txt")):
            stem, d = p.stem.rsplit("_", 1)
            if not re.fullmatch(r"[HLVKG]1", d) and np.loadtxt(p, ndmin=2).size == 0:
                empty.append(f"{stem}/{d}")   # DINGO's priors/calibration_raw/sample: a header without data
                continue
            held = KINDS[stem].format(d=d)
            if (Path(E) / held).exists() and _same(p, Path(E) / held):
                files[held] = dict(path=held, same_as_held=True)
            else:
                rel = f"{FOLDER}/{a['folder']}/{held}"
                copy(p, Path(E) / rel)
                keep.add(rel)
                files[held] = dict(path=rel, same_as_held=False)
        S = settings(sel, rec)
        copy(W / "posterior.parquet", out / a["folder"] / "posterior.parquet")
        dump(dict(meta, settings=dict(S, **model_settings(rec, meta)), files=files,
                  **({"empty_in_release": empty} if empty else {})), out / a["folder"] / "metadata.json")
        keep |= {f"{FOLDER}/{a['folder']}/posterior.parquet", f"{FOLDER}/{a['folder']}/metadata.json"}
        index.append(dict(analysis=a["analysis"], folder=f"{FOLDER}/{a['folder']}", approximant=meta.get("approximant"),
                          sampler=(meta.get("sampler") or {}).get("name"), nsamples=meta["nsamples"],
                          ln_bayes_factor=meta.get("ln_bayes_factor"), detectors=S["detectors"],
                          duration=S["duration"], sampling_frequency=S["sampling_frequency"], f_min=S["f_min"],
                          f_max=S["f_max"], f_ref=S["f_ref"]))
    if index:
        dump(dict(description="the other LVK analyses of this event held here (lvk_catalogue.extras): every SEOBNRv5PHM "
                              "analysis in its PE release file besides the one in lvk_posterior.parquet",
                  file=done["key"], file_sha256=done["sha256"], analyses=index), out / "index.json")
        keep.add(f"{FOLDER}/index.json")
    if out.exists():                     # files no longer produced: removed
        for p in sorted(out.rglob("*"), reverse=True):
            rel = p.relative_to(E).as_posix()
            if p.is_file() and rel not in keep:
                p.unlink()
            elif p.is_dir() and not any(p.iterdir()):
                p.rmdir()
    return index


def run(S, log=None):
    """write the extra analyses fetched into S.work into the event folders of the dataset S.out, then its index files"""
    from .build import finalize
    from .select import select
    from .util import Log
    log = log or Log(S.work / "logs" / "build-extra.log")
    sel = select(events=S.events, classes=S.classes, selections=S.selections, releases=S.releases)
    n = nf = 0
    for e in sel:
        W = Path(S.work) / "pe" / e["event"] / FOLDER
        E = Path(S.out) / "events" / e["event"]
        if not (W / "done.json").exists() or not E.exists():
            continue
        try:
            index = write_event(e, W, E)
            n += 1
            log(f"build-extra {e['event']}: {', '.join(a['analysis'] for a in index) or 'none'}")
        except Exception as x:  # noqa: BLE001
            nf += 1
            log(f"build-extra FAIL {e['event']}: {type(x).__name__}: {x}")
    finalize(S, log)
    log(f"build-extra: {n} events written, {nf} failed")
    return nf


def summary(E):
    """the labels of the extra analyses in an event folder (events.csv lvk_other_analyses)"""
    p = Path(E) / FOLDER / "index.json"
    return ";".join(a["analysis"] for a in json.loads(p.read_text())["analyses"]) if p.exists() else ""
