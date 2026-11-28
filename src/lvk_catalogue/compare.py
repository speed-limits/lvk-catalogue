"""Compare a fresh build with a speed-limit checkout (the code this package was ported from). Maintainers only.

    lvk-catalogue compare --reference <speed-limit checkout> [--reference-python <its python>] [--write-reference]

For every event and detector of the build:
  strain       the npz samples equal the reference file's samples over the same GPS span, bit for bit (seg16k
               files: the whole file; glitch-subtracted and 4 kHz files: the same slice), and the analysis segment
               equals the one speed-limit's own speedlimit.catalogue.segment cuts (run in the reference's Python);
               the raw source file sha256 equals the one speed-limit recorded at download
  psd / cal    the PSD and calibration text files equal the reference's extracted files (data rows; the header line
               names the source differently)
  PE file      the sha256 of the LVK release file equals pe_files.csv
  LVK facts    the data and LVK-settings fields of speed-limit's config (results/catalogue/config, catalogue_ns/*/config)
               equal event.json / lvk_metadata.json: GWOSC identity, segment, band, f_ref, roll-off, LVK analysis, file,
               nsamples, ln BF / ln Z, sampling rate, waveform arguments, channels (lvk_fields). The config's analysis
               choices (DERIVED_BY_ANALYSIS) are not in the dataset and are not compared
--write-reference also writes data/reference_segments.json (event/IFO -> segment sha256 and start), which
`validate` then checks anywhere, without the reference checkout.
"""
import csv
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

from .strain import load_cut
from .util import DATA, Log, dump, load, sha256_bytes, text_rows

# speed-limit config fields that are its analysis' choices, derived from the data and the LVK's settings by its own rules:
# not stored in the dataset, so not compared (a speed-limit adapter derives them from the dataset)
DERIVED_BY_ANALYSIS = ["calibration (spline-node priors)", "prior (bounds)", "flags", "notes", "runnable", "reasons", "group",
                       "strain_rate", "waveform", "search_mc", "root", "generator", "psd / strain paths",
                       "detectors (speed-limit drops a detector with a data gap)"]


def lvk_fields(rec, md):
    """the dataset's values of the speed-limit config fields that are data or LVK facts"""
    st, seg = md["settings"], rec["analysis_segment"]
    return dict(catalog=rec["catalog"], run=rec["run"], gps_gwosc=rec["gps_gwosc"], network_snr_gwosc=rec["network_snr_gwosc"],
                trigger_time=seg["trigger_time"], duration=seg["duration"], post_trigger_duration=seg["post_trigger_duration"],
                tukey_roll_off=st["tukey_roll_off"], f_min=st["f_min"], f_max=st["f_max"], f_ref=st["f_ref"],
                lvk=dict(file=rec["lvk"]["file"], analysis=rec["lvk"]["analysis"], nsamples=md["nsamples"],
                         ln_bayes_factor=md.get("ln_bayes_factor"), ln_evidence=md.get("ln_evidence"),
                         ln_evidence_error=md.get("ln_evidence_error"), sampling_frequency=st["sampling_frequency"],
                         precession_version=st.get("precession_version"), time_reference=st.get("time_reference"),
                         phase_marginalization=st.get("phase_marginalization"), distance_marginalization=st.get("distance_marginalization"),
                         waveform_arguments=st.get("waveform_arguments")),
                strain={d: dict(channel=v["channel"], channel_matches_pe=v["channel_matches_lvk"],
                                version="cleaned" if v["kind"] == "lvk_glitch_subtracted" else "gwosc") for d, v in rec["strain"].items()},
                ns_class=rec["class"])


def lvk_diffs(rec, md, theirs):
    """differences in the fields both hold (a field speed-limit lacks, or restricts to its detectors, is not a difference)"""
    mine = lvk_fields(rec, md)
    dets = theirs["detectors"]
    out = []
    for path, a, b in diff(mine, theirs):
        if a == "<absent>" or b == "<absent>" or path[0] in ("strain", "f_min", "f_max") and path[1] not in dets:
            continue
        if path[0] == "lvk" and path[1] == "file_sha256":
            continue
        if path[0] == "lvk" and path[1] == "waveform_arguments" and str(a) == str(b):
            continue
        if path == ("ns_class",) and b == "<absent>":
            continue
        if path[0] == "strain" and path[-1] == "channel_matches_pe" and b is None:
            continue
        out.append((path, a, b))
    return out


def reference_config(ref, ev):
    """speed-limit's configuration of an event: the BBH pass', else the NS pass' (tidal or XPHM route)"""
    for sub in ("catalogue/config", "catalogue_ns/tidal/config", "catalogue_ns/xphm/config"):
        p = ref / "results" / sub / f"{ev}.json"
        if p.exists():
            return p
    return None

SEGMENT_SCRIPT = r"""
import hashlib, json, sys
sys.path.insert(0, sys.argv[1] + "/src")
from speedlimit import catalogue
out = {}
for ev, path in json.loads(sys.argv[2]).items():
    cfg = json.load(open(path))
    for d in cfg["detectors"]:
        x, dt, t_start = catalogue.segment(cfg, d)
        out[f"{ev}/{d}"] = dict(sha256=hashlib.sha256(x.tobytes()).hexdigest(), t_start=t_start, dt=dt, n=len(x))
print(json.dumps(out))
"""


def match(path, fields):
    for f in fields:
        if len(f) == len(path) and all(a == "*" or a == b for a, b in zip(f, path)):
            return True
    return False


def diff(a, b, path=()):
    """[(path, ours, reference)] of differing leaves"""
    if isinstance(a, dict) and isinstance(b, dict):
        out = []
        for k in sorted(set(a) | set(b), key=str):
            out += diff(a.get(k, "<absent>"), b.get(k, "<absent>"), path + (k,))
        return out
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)) and len(a) == len(b):
        out = []
        for i, (x, y) in enumerate(zip(a, b)):
            out += diff(x, y, path + (i,))
        return out
    if isinstance(a, float) and isinstance(b, float) and np.isnan(a) and np.isnan(b):
        return []
    return [] if a == b else [(path, a, b)]


def h5_strain(path):
    import h5py
    with h5py.File(path, "r") as f:
        return np.asarray(f["strain/Strain"][()]), float(f["meta/GPSstart"][()]), float(f["strain/Strain"].attrs["Xspacing"])


def reference_segments(ref, py, events):
    paths = {ev: str(p) for ev in events if (p := reference_config(ref, ev))}
    r = subprocess.run([str(py), "-c", SEGMENT_SCRIPT, str(ref), json.dumps(paths)], capture_output=True, text=True,
                       cwd=str(ref))
    if r.returncode:
        raise RuntimeError(r.stderr[-2000:])
    return json.loads(r.stdout)


def run(S, ref, py=None, write_reference=False, log=None):
    log = log or Log(S.work / "logs" / "compare.log")
    ref = Path(ref)
    CAT = ref / "data" / "catalogue"
    py = Path(py) if py else ref / ".venv" / "bin" / "python"
    out = Path(S.out)
    events = sorted(p.name for p in (out / "events").iterdir() if (p / "event.json").exists())
    if S.events:
        events = [e for e in events if e in S.events]
    pe_sha = {r["path"]: r["sha256"] for r in csv.DictReader(open(CAT / "pe_files.csv"))}
    sf_sha = {r["url"]: r["sha256"] for r in csv.DictReader(open(CAT / "strain_files.csv"))}
    seg16 = load(CAT / "manifests" / "strain16k_seg.json")
    cleaned = {}
    for line in (CAT / "manifests" / "cleaned.status.jsonl").read_text().splitlines():
        r = json.loads(line)
        if r.get("ok"):
            cleaned[r["url"]] = r["source"]["sha256"]
    log(f"compare: {len(events)} events against {ref}; speed-limit segments via {py}")
    segs = reference_segments(ref, py, events)
    rep = dict(reference=str(ref), events={}, summary={})
    tally = dict(strain_identical=0, strain_differ=0, segment_identical=0, segment_differ=0, source_sha_equal=0,
                 source_sha_differ=0, source_sha_unknown=0, psd_identical=0, psd_differ=0, cal_identical=0, cal_differ=0,
                 cal_missing_in_reference=0, pe_sha_equal=0, pe_sha_differ=0, lvk_fields_identical=0, lvk_fields_differ=0)
    for ev in events:
        E = out / "events" / ev
        mine = json.loads((E / "event.json").read_text())
        md = json.loads((E / "lvk_metadata.json").read_text())
        rp_ = reference_config(ref, ev)
        if rp_ is None:
            rep["events"][ev] = dict(note="no speed-limit configuration for this event")
            tally["no_reference_config"] = tally.get("no_reference_config", 0) + 1
            continue
        theirs = json.loads(rp_.read_text())
        R = dict(reference_config=str(rp_.relative_to(ref)), strain={}, psd={}, calibration={}, lvk_field_diffs=[])
        for d in mine["detectors_with_strain"]:
            x, t0, dt, z = load_cut(E / mine["strain"][d]["path"])
            if d not in theirs["strain"]:
                R["strain"][d] = "not in speed-limit's config (dropped there by its data-gap rule): nothing to compare"
                tally["strain_not_in_reference"] = tally.get("strain_not_in_reference", 0) + 1
                continue
            rx, rt0, rdt = h5_strain(ref / theirs["strain"][d]["path"])
            i0 = int(round((t0 - rt0) / rdt))
            same = rdt == dt and 0 <= i0 and i0 + len(x) <= len(rx) and np.array_equal(rx[i0:i0 + len(x)].view(np.uint64), x.view(np.uint64))
            whole = same and i0 == 0 and len(x) == len(rx)
            tally["strain_identical" if same else "strain_differ"] += 1
            # the analysis segment (ours as validate cuts it, theirs from speed-limit's own function)
            from .strain import segment
            sg = mine["analysis_segment"]
            seg, t_start = segment(x, t0, dt, sg["trigger_time"], sg["post_trigger_duration"], sg["duration"])
            s = segs.get(f"{ev}/{d}")
            seg_ok = s is not None and s["sha256"] == sha256_bytes(np.ascontiguousarray(seg).tobytes()) and abs(s["t_start"] - t_start) < 1e-9
            tally["segment_identical" if seg_ok else "segment_differ"] += 1
            url = str(z["source_url"])
            # (strain_files.csv records the extracted HDF5's sha256 for a glitch-subtracted frame: the frame's own is in
            # cleaned.status.jsonl)
            rsha = cleaned.get(url) or sf_sha.get(url) or (seg16.get(f"{ev}/{d}") or {}).get("source_sha256")
            if rsha is None and (seg16.get(f"{ev}/{d}") or {}).get("source", "").startswith("held"):
                rsha = sf_sha.get(url)
            src = str(z["source_sha256"])
            tally["source_sha_unknown" if rsha is None else "source_sha_equal" if rsha == src else "source_sha_differ"] += 1
            R["strain"][d] = dict(kind=str(z["kind"]), identical=bool(same), whole_reference_file=bool(whole),
                                  reference=theirs["strain"][d]["path"], segment_identical=bool(seg_ok),
                                  source_sha256_equal=None if rsha is None else rsha == src)
            # PSD and calibration
            rp = ref / theirs["psd"][d]
            ok = text_rows(E / mine["psd"][d]["path"]) == text_rows(rp)
            tally["psd_identical" if ok else "psd_differ"] += 1
            R["psd"][d] = ok
            rdir = next((ref / p_ for p_ in theirs["psd"].values() if "/GWTC-1/GWTC1_P1900011/" not in p_), rp).parent   # the analysis' folder
            for ours, theirs_name in ((f"{d}.txt", f"calibration_{d}.txt"), (f"{d}_pesummary_envelope.txt", f"calibration_envelope_{d}.txt")):
                p = E / "calibration" / ours
                if not p.exists():
                    continue
                q = rdir / theirs_name
                if not q.exists():
                    tally["cal_missing_in_reference"] += 1
                    R["calibration"][ours] = "not in the reference psd folder"
                    continue
                ok = text_rows(p) == text_rows(q)
                tally["cal_identical" if ok else "cal_differ"] += 1
                R["calibration"][ours] = ok
        ok = pe_sha.get(theirs["lvk"]["file"]) == mine["lvk"]["file_sha256"]
        if not ok and theirs["lvk"]["file"] not in pe_sha:
            R["pe_sha256_note"] = f"{theirs['lvk']['file']} not in pe_files.csv"
        tally["pe_sha_equal" if ok else "pe_sha_differ"] += 1
        R["pe_sha256_equal"] = ok
        dd = lvk_diffs(mine, md, theirs)
        R["detectors"] = dict(lvk=mine["detectors_lvk"], with_strain=mine["detectors_with_strain"], speed_limit=theirs["detectors"])
        R["lvk_field_diffs"] = [dict(field=".".join(map(str, p)), ours=a, reference=b) for p, a, b in dd]
        tally["lvk_fields_identical" if not dd else "lvk_fields_differ"] += 1
        rep["events"][ev] = R
        if dd or not all(v["identical"] and v["segment_identical"] for v in R["strain"].values() if isinstance(v, dict)):
            log(f"{ev}: LVK-field diffs {R['lvk_field_diffs'][:4]}; strain {R['strain']}")
    rep["summary"] = tally
    rep["derived_by_the_analysis_not_stored"] = DERIVED_BY_ANALYSIS
    rep["reference_segments"] = segs
    dump(rep, S.work / "compare.json")
    log("compare summary: " + json.dumps(tally))
    if write_reference:
        old = load(DATA / "reference_segments.json")["segments"] if (DATA / "reference_segments.json").exists() else {}
        old.update({k: dict(sha256=v["sha256"], t_start=v["t_start"]) for k, v in segs.items()})
        dump(dict(description="event/IFO -> sha256 and start time of the analysis segment as speed-limit's "
                              "speedlimit.catalogue.segment cut it from speed-limit's own strain files (written by "
                              "`lvk-catalogue compare --write-reference`); `validate` checks every npz against it",
                  segments=dict(sorted(old.items()))), DATA / "reference_segments.json")
    return tally


if __name__ == "__main__":
    sys.exit(0)
