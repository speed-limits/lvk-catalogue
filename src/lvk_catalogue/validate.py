"""Validate a dataset folder (a fresh build or a downloaded copy). No network.

    lvk-catalogue validate [--out DIR] [--require-plots]

Checks, each reported per event and summarised:
  checksums     every file in SHA256SUMS exists with that sha256, and every file is listed
  counts        BBH events per (release, run) equal sources.EXPECTED_COUNTS and events per class sources.EXPECTED_CLASSES
                (BBH 340, BNS 2, NSBH 9; only for a full build, not with --events / --class / --release)
  loads         every event.json / lvk_metadata.json parses, every npz loads without pickle, every parquet reads,
                every PSD file parses as a 2-column table, finite and positive in the analysis band (the LVK releases
                mask frequencies outside it with inf), every calibration file as a finite table, every PNG decodes
  event         every path in event.json exists; the npz sha256, rate and start equal event.json's; every cut contains
                the LVK analysis segment; NaN samples in the segment only where event.json records them
  segments      the analysis segment cut from each npz (strain.segment) has its sha256 equal to the one in
                data/reference_segments.json (the segment speed-limit's catalogue.segment cut from its own files;
                written by `lvk-catalogue compare`) where that file lists it
  psd           per detector, the median ratio of the Welch ASD of the analysis segment to the LVK ASD over the
                analysis band is within a factor 2 (the PSD belongs to this stretch of data); the same ratio over the
                whole cut is recorded (asd_ratio_cut), and is large where the padding holds a loud transient (note
                loud_transient_outside_segment)
  posterior     the 15 sampled parameters (those the release has) are present, finite, float64
  extras        each other LVK analysis (lvk_posteriors/, extras): its posterior as above, its PSD and calibration files
                parse, and the event's strain cuts contain its segment at its sampling frequency or above
  expected      for a full build, every data file's sha256 equals data/expected_SHA256SUMS (the published build's;
                README.md, metadata.jsonl and the PNGs excluded): the bit-for-bit rebuild check
Writes <work>/validate.json and returns the number of failures.
"""
import json
from collections import Counter
from pathlib import Path

import numpy as np

from .event import ASD_FACTOR
from .pe import SAMPLED
from .sources import EXPECTED_CLASSES, EXPECTED_COUNTS
from .strain import asd_ratio, finite_stretch, load_cut, segment
from .util import DATA, Log, dump, read_npz, sha256, sha256_bytes

REFERENCE_SEGMENTS = DATA / "reference_segments.json"
EXPECTED_SUMS = DATA / "expected_SHA256SUMS"     # the data files of the published build (README.md, plots excluded)


def unstable(name):
    """files whose bytes may differ between machines or commits: the card (names the commit) and the PNGs (fonts)"""
    return name in ("README.md", "metadata.jsonl") or name.endswith(".png")


def check_expected(out, events):
    """the dataset's data files against the committed expected_SHA256SUMS: a rebuild from the tagged commit must give
    the same bytes (only events present in the folder are checked)"""
    if not EXPECTED_SUMS.exists():
        return None
    want = dict(reversed(l.split("  ", 1)) for l in EXPECTED_SUMS.read_text().splitlines())
    have = dict(reversed(l.split("  ", 1)) for l in (out / "SHA256SUMS").read_text().splitlines())
    sub = lambda n: not n.startswith("events/") or n.split("/")[1] in events  # noqa: E731
    keys = {n for n in want if not unstable(n) and sub(n)} | {n for n in have if not unstable(n) and sub(n)}
    return sorted(n for n in keys if want.get(n) != have.get(n))


def check_sums(out):
    bad = []
    p = out / "SHA256SUMS"
    if not p.exists():
        return ["SHA256SUMS missing"], 0
    listed = {}
    for line in p.read_text().splitlines():
        h, name = line.split("  ", 1)
        listed[name] = h
    for name, h in listed.items():
        f = out / name
        if not f.exists():
            bad.append(f"missing: {name}")
        elif sha256(f) != h:
            bad.append(f"sha256 mismatch: {name}")
    for f in out.rglob("*"):
        rel = f.relative_to(out).as_posix()
        if f.is_file() and rel != "SHA256SUMS" and not any(x.startswith(".") for x in f.relative_to(out).parts) and rel not in listed:
            bad.append(f"not in SHA256SUMS: {rel}")
    return bad, len(listed)


def check_event(E, require_plots, ref):
    from PIL import Image
    import pyarrow.parquet as pq
    errs, info = [], {}
    rec = json.loads((E / "event.json").read_text())
    md = json.loads((E / "lvk_metadata.json").read_text())
    st = md["settings"]
    seg_ = rec["analysis_segment"]
    if md["analysis"] != rec["lvk"]["analysis"] or md["sha256"] != rec["lvk"]["file_sha256"]:
        errs.append("lvk_metadata.json does not match event.json lvk")
    t = pq.read_table(E / "lvk_posterior.parquet")
    for k in [k for k in SAMPLED if k not in md.get("posterior_columns_not_in_release", [])]:
        if k not in t.column_names:
            errs.append(f"posterior: no {k}")
        else:
            col = t[k].to_numpy()
            if col.dtype != np.float64 or not np.all(np.isfinite(col)):   # (every sampled parameter the release has)
                errs.append(f"posterior: {k} not finite float64")
    if t.num_rows != md["nsamples"]:
        errs.append(f"posterior rows {t.num_rows} != nsamples {md['nsamples']}")
    for d in rec["detectors_with_strain"]:
        s = rec["strain"][d]
        p = E / s["path"]
        if not p.exists():
            errs.append(f"{d}: {s['path']} missing")
            continue
        if sha256(p) != s["sha256"]:
            errs.append(f"{d}: npz sha256 != event.json")
        z = read_npz(p)
        x, t0, dt, _ = load_cut(p)
        if x.dtype != np.float64 or float(z["sample_rate"]) != s["sample_rate"] or int(z["gps_start"]) != s["gps_start"]:
            errs.append(f"{d}: npz contents disagree with event.json")
        if not (t0 <= seg_["start"] and seg_["start"] + seg_["duration"] <= t0 + len(x) * dt):
            errs.append(f"{d}: the cut does not contain the analysis segment")
        seg, t_start = segment(x, t0, dt, seg_["trigger_time"], seg_["post_trigger_duration"], seg_["duration"])
        n_nan = int(np.sum(~np.isfinite(seg)))
        if n_nan and not s["nan_samples_in_segment"]:
            errs.append(f"{d}: unrecorded non-finite strain in the analysis segment")
        h = sha256_bytes(np.ascontiguousarray(seg).tobytes())
        key = f"{rec['event']}/{d}"
        if key in ref:
            if ref[key]["sha256"] != h or abs(ref[key]["t_start"] - t_start) > 1e-9:
                errs.append(f"{d}: analysis segment differs from the reference (speed-limit catalogue.segment)")
            info.setdefault("segment_reference", []).append(d)
        if d not in rec["psd"]:
            errs.append(f"{d}: no PSD")
            continue
        psd = np.loadtxt(E / rec["psd"][d]["path"])
        fmin, fmax = st["f_min"][d], st["f_max"][d]
        if psd.ndim != 2 or psd.shape[1] != 2 or not np.all(np.isfinite(psd[:, 0])):
            errs.append(f"{d}: PSD file not a 2-column table of finite frequencies")
            continue
        band = (psd[:, 0] >= fmin) & (psd[:, 0] <= fmax)       # the LVK releases mask frequencies outside it with inf
        if not np.all(np.isfinite(psd[band, 1]) & (psd[band, 1] > 0)):
            errs.append(f"{d}: PSD not finite and positive in the analysis band {fmin:g}-{fmax:g} Hz")
            continue
        r = asd_ratio(finite_stretch(seg), dt, psd[:, 0], psd[:, 1], fmin, fmax)
        info.setdefault("asd_ratio", {})[d] = round(r, 3)
        info.setdefault("asd_ratio_cut", {})[d] = round(asd_ratio(finite_stretch(x), dt, psd[:, 0], psd[:, 1], fmin, fmax), 3)
        if not (1 / ASD_FACTOR <= r <= ASD_FACTOR):
            errs.append(f"{d}: median ASD(data) / ASD(LVK PSD) in band over the analysis segment = {r:.2f}, outside a factor {ASD_FACTOR:g}")
        info.setdefault("kind", {})[d] = str(z["kind"])
    for p in (E / "calibration").glob("*.txt"):
        a = np.loadtxt(p)
        if a.ndim != 2 or a.shape[1] != 7 or not np.all(np.isfinite(a)):
            errs.append(f"{p.name}: calibration file not a finite 7-column table")
    errs += check_extras(E, rec)
    plots = sorted((E / "plots").glob("*.png")) if (E / "plots").exists() else []
    if require_plots and len(plots) != 4:
        errs.append(f"{len(plots)} plots (expected 4)")
    for p in plots:
        try:
            with Image.open(p) as im:
                im.verify()
        except Exception as x:  # noqa: BLE001
            errs.append(f"{p.name}: {x}")
    return errs, info


def check_extras(E, rec):
    """the other LVK analyses (extras): each posterior as lvk_posterior.parquet, its files, and the event's strain cuts
    containing its segment"""
    import pyarrow.parquet as pq
    p = E / "lvk_posteriors" / "index.json"
    if not p.exists():
        return [] if not (E / "lvk_posteriors").exists() else ["lvk_posteriors/ without index.json"]
    errs = []
    for a in json.loads(p.read_text())["analyses"]:
        md = json.loads((E / a["folder"] / "metadata.json").read_text())
        tag = a["analysis"]
        if md["analysis"] != tag:
            errs.append(f"{tag}: metadata.json is that of {md['analysis']}")
        t = pq.read_table(E / a["folder"] / "posterior.parquet")
        for k in [k for k in SAMPLED if k not in md.get("posterior_columns_not_in_release", [])]:
            if k not in t.column_names or t[k].to_numpy().dtype != np.float64 or not np.all(np.isfinite(t[k].to_numpy())):
                errs.append(f"{tag}: posterior {k} missing or not finite float64")
        if t.num_rows != md["nsamples"]:
            errs.append(f"{tag}: posterior rows {t.num_rows} != nsamples {md['nsamples']}")
        for f in md["files"].values():
            x = np.loadtxt(E / f["path"])
            cols = 2 if f["path"].split("/")[-2] == "psd" else 7
            if x.ndim != 2 or x.shape[1] != cols or not np.all(np.isfinite(x[:, 0] if cols == 2 else x)):
                errs.append(f"{tag}: {f['path']} not a finite {cols}-column table")
        st = md["settings"]
        for d in st["detectors"]:
            s = rec["strain"].get(d)
            if s is None:
                errs.append(f"{tag}: no strain of {d}")
            elif not (s["gps_start"] <= st["start"] and st["start"] + st["duration"] <= s["gps_start"] + s["seconds"]):
                errs.append(f"{tag}: the {d} cut does not contain its segment")
            elif s["sample_rate"] < st["sampling_frequency"]:
                errs.append(f"{tag}: the {d} strain is sampled below its sampling frequency")
    return errs


def run(S, log=None, require_plots=False, full=None):
    out = Path(S.out)
    log = log or Log(S.work / "logs" / "validate.log")
    full = (not S.events and not S.classes and not S.selections and not S.releases) if full is None else full
    ref = json.loads(REFERENCE_SEGMENTS.read_text())["segments"] if REFERENCE_SEGMENTS.exists() else {}
    report = dict(dataset=str(out), checks={}, events={})
    bad, n = check_sums(out)
    report["checks"]["checksums"] = dict(files=n, errors=bad)
    log(f"checksums: {n} files listed, {len(bad)} problems" + (f": {bad[:5]}" if bad else ""))
    import pandas as pd
    ev = pd.read_parquet(out / "events.parquet")
    folders = sorted(p.name for p in (out / "events").iterdir() if p.is_dir())
    if sorted(ev["event"]) != folders:
        bad.append("events.parquet rows != event folders")
    bbh = ev[ev["class"] == "BBH"]
    cnt = Counter(zip(bbh["release"], bbh["run"]))
    cnt.update(Counter(ev["class"]))
    cnt_ok = dict(cnt) == {**EXPECTED_COUNTS, **EXPECTED_CLASSES}
    report["checks"]["counts"] = dict(found={" ".join(k) if isinstance(k, tuple) else k: n for k, n in sorted(cnt.items(), key=str)}, ok=cnt_ok, checked=full)
    log(f"counts: {dict(sorted(cnt.items(), key=str))} -> {'OK' if cnt_ok else 'MISMATCH'}{'' if full else ' (not checked: partial build)'}")
    nfail = len(bad) + (0 if (cnt_ok or not full) else 1)
    diffs = check_expected(out, set(folders) if not S.events else set(S.events))
    if diffs is not None:
        report["checks"]["expected_sha256sums"] = dict(differing=diffs)
        log(f"expected_SHA256SUMS: {len(diffs)} data files differ from the committed build" + (f": {diffs[:5]}" if diffs else " (bit-identical)"))
        nfail += len(diffs) if full else 0
    names = [e for e in folders if not S.events or e in S.events]
    nref = 0
    for e in names:
        try:
            errs, info = check_event(out / "events" / e, require_plots, ref)
        except Exception as x:  # noqa: BLE001
            errs, info = [f"{type(x).__name__}: {x}"], {}
        nref += len(info.get("segment_reference", []))
        report["events"][e] = dict(errors=errs, **info)
        if errs:
            nfail += 1
            log(f"FAIL {e}: {errs}")
    ratios = [r for v in report["events"].values() for r in v.get("asd_ratio", {}).values()]
    log(f"events: {len(names)} checked, {sum(1 for v in report['events'].values() if v['errors'])} with problems; "
        f"{nref} analysis segments matched the speed-limit reference ({len(ref)} listed); "
        f"ASD ratio median {np.median(ratios) if ratios else float('nan'):.3f}, range {min(ratios, default=float('nan')):.3f}-{max(ratios, default=float('nan')):.3f}")
    report["failures"] = nfail
    dump(report, S.work / "validate.json")
    log(f"validate: {'PASS' if nfail == 0 else f'FAIL ({nfail})'}")
    return nfail
