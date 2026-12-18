"""The fetch stage: download every input, verify it, extract or cut what the dataset needs, delete the raw file.

    lvk-catalogue fetch [--events E ...] [--max-downloads 3] [--min-free-gb 20] [--keep-raw]

1. PE: per event, the PE release file (Zenodo, md5-verified) -> pe.inspect / pe.extract -> <work>/pe/<event>/
   (+ the GWTC-1 PSD file of the two events with the PSD-source fallback).
2. strain: per event and detector of the LVK analysis, the source file (strain.plan_detector) -> strain.fetch_cut ->
   <work>/strain/<event>/<IFO>.npz.
Every file is checked against the committed manifest (data/manifest.json: url, bytes, md5, sha256) when the manifest
lists it; a mismatch stops that file (an upstream change), reported in the log. Resumable: finished events and
detectors are skipped, partial downloads continue. At most --max-downloads downloads run at once.
3. fetch-extra (run_extra): the PE release file again, for the other LVK analyses (is_extra; see extras) ->
   <work>/pe/<event>/lvk_posteriors/.
"""
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from .net import fetch
from .pe import NS_EXTRA, default_analysis, extract, extract_gw170817, gwtc1_psds, inspect, preferred_label, tidal_inputs
from .select import select
from .sources import GWTC1_CAL_GW170817, GWTC1_PSD_FALLBACK, GWTC1_PSD_GW170817, NS_ANALYSIS
from .strain import fetch_cut, plan_detector
from .util import MANIFEST, SNAPSHOT, Log, dump, load


def manifest_index():
    if not MANIFEST.exists():
        return {}
    return {f["url"]: f for f in load(MANIFEST)["files"]}


def _get(url, dest, expected, min_free_gb, md5=None, size=None):
    return fetch(url, dest, size=size, md5=md5, sha256=expected.get(url, {}).get("sha256"), min_free_gb=min_free_gb)


def pe_event(e, work, min_free_gb, keep_raw, expected):
    ev, f = e["event"], e["pe"]
    spec = NS_ANALYSIS.get(ev, {})
    d = Path(work) / "pe" / ev
    if (d / "done.json").exists():
        return load(d / "done.json")
    sub = f["key"] if f["release"] != "discovery" else f"{ev}/{f['key']}"
    raw = Path(work) / "raw" / "pe" / f["release"] / sub
    got = _get(f["url"], raw, expected, min_free_gb, md5=f["md5"], size=f["size"])
    info = dict(f, sha256=got["sha256"], bytes=got["bytes"])
    extra, tmp = [], []
    if ev == "GW170817":                                    # GWTC-1: samples, PSD and calibration in three DCC files
        side = {}
        for url, kind in ((GWTC1_PSD_GW170817, "gwtc1_psd"), (GWTC1_CAL_GW170817, "gwtc1_calibration")):
            p = Path(work) / "raw" / "gwtc1" / url.rsplit("/", 1)[1]
            g = _get(url, p, expected, min_free_gb)
            side[kind] = p
            tmp.append(p)
            extra.append(dict(kind=kind, event=ev, url=url, bytes=g["bytes"], sha256=g["sha256"], md5=g["md5"], md5_published=False))
        a = extract_gw170817(raw, side["gwtc1_psd"], side["gwtc1_calibration"], d, info, spec["analysis"])
        recs, pri, pref = [a], {}, None
    else:
        label = None
        if f["release"] == "discovery":                     # speed-limit's name of the file: pe/discovery/<event>/<source>_posterior_samples.h5
            label = f"pe/discovery/{ev}/{f['source'].split(' (')[0].replace(' ', '_')}_posterior_samples.h5"
        recs = inspect(raw, ev, f["release"], f["key"], got["sha256"], label)
        pref = preferred_label(load(SNAPSHOT / "gwosc_events" / f"{ev}.json"))
        if "analysis" in spec:                              # named in sources.NS_ANALYSIS
            a = next((r for r in recs if r["analysis"] == spec["analysis"]), None)
        else:
            a = default_analysis(recs, pref)
        if a is None:
            raise RuntimeError(f"{ev}: no analysis to follow in {f['key']}")
        pri = extract(raw, ev, f["release"], info, a["analysis"], d, extra=NS_EXTRA if "analysis" in spec else ())
        if "analysis" in spec:                              # the run's own config copy, meta_data and prior ranges (lvk.analysis_settings)
            a = dict(a, tidal_inputs=tidal_inputs(raw, a["analysis"]))
    if ev in GWTC1_PSD_FALLBACK:
        url = GWTC1_PSD_FALLBACK[ev]
        dat = Path(work) / "raw" / "gwtc1" / url.rsplit("/", 1)[1]
        g1 = _get(url, dat, expected, min_free_gb)
        gwtc1_psds(dat, ev, d)
        extra.append(dict(kind="gwtc1_psd", event=ev, url=url, bytes=g1["bytes"], sha256=g1["sha256"], md5=g1["md5"], md5_published=False))
        tmp.append(dat)
    dump(recs, d / "analyses.json")
    dump(dict(a, priors_analytic=pri, preferred_label=pref), d / "analysis.json")
    done = dict(kind="pe", event=ev, url=f["url"], key=f["key"], release=f["release"], source=f.get("source"),
                zenodo_record=f.get("zenodo_record"), doi=f.get("doi"), bytes=got["bytes"], sha256=got["sha256"], md5=got["md5"],
                md5_published=bool(f.get("md5")), analysis=a["analysis"], download_seconds=got["seconds"], retries=got["retries"],
                extra=extra)
    dump(done, d / "done.json")
    if not keep_raw:
        raw.unlink()
        for p in tmp:
            p.unlink(missing_ok=True)
    return done


def is_extra(rec):
    """an analysis held besides the event's own: every SEOBNRv5PHM analysis in the release file"""
    return "SEOBNRv5PHM" in f"{rec.get('approximant') or ''} {rec['analysis']}"


def label_folder(analysis):
    """the folder name of an analysis label (C00:SEOBNRv5PHM:RIFT -> C00_SEOBNRv5PHM_RIFT)"""
    return analysis.replace(":", "_").replace("/", "_")


def extra_event(e, work, min_free_gb, keep_raw, expected):
    """the extra LVK analyses of an event (is_extra), from its PE release file: each into
    <work>/pe/<event>/lvk_posteriors/<label_folder>/ (pe.extract), with a list in lvk_posteriors/done.json"""
    ev, f = e["event"], e["pe"]
    d = Path(work) / "pe" / ev / "lvk_posteriors"
    if (d / "done.json").exists():
        return load(d / "done.json")
    held = load(Path(work) / "pe" / ev / "analysis.json")["analysis"] if (Path(work) / "pe" / ev / "analysis.json").exists() else None
    sub = f["key"] if f["release"] != "discovery" else f"{ev}/{f['key']}"
    raw = Path(work) / "raw" / "pe" / f["release"] / sub
    got = _get(f["url"], raw, expected, min_free_gb, md5=f["md5"], size=f["size"])
    info = dict(f, sha256=got["sha256"], bytes=got["bytes"])
    recs = inspect(raw, ev, f["release"], f["key"], got["sha256"])
    held = held or default_analysis(recs, preferred_label(load(SNAPSHOT / "gwosc_events" / f"{ev}.json")))["analysis"]
    analyses = []
    for r in recs:
        if is_extra(r) and r["analysis"] != held and r.get("nsamples"):
            extract(raw, ev, f["release"], info, r["analysis"], d / label_folder(r["analysis"]))
            analyses.append(dict(analysis=r["analysis"], folder=label_folder(r["analysis"]), nsamples=r["nsamples"]))
    done = dict(kind="pe_extra", event=ev, url=f["url"], key=f["key"], sha256=got["sha256"], bytes=got["bytes"],
                held=held, analyses=analyses, download_seconds=got["seconds"])
    dump(recs, d / "analyses.json")
    dump(done, d / "done.json")
    if not keep_raw:
        raw.unlink()
    return done


def run_extra(S, log=None):
    """the fetch of the extra LVK analyses (extra_event) of the selected events"""
    log = log or Log(S.work / "logs" / "fetch-extra.log")
    sel = select(events=S.events, classes=S.classes, selections=S.selections, releases=S.releases)
    expected = manifest_index()
    log(f"fetch-extra: {len(sel)} events, work {S.work}, {S.max_downloads} downloads at a time, floor {S.min_free_gb:g} GB")
    nfail = 0
    with ProcessPoolExecutor(S.max_downloads) as ex:
        futs = {ex.submit(extra_event, e, S.work, S.min_free_gb, S.keep_raw or S.keep_pe, expected): e for e in sel}
        for i, fu in enumerate(as_completed(futs)):
            e = futs[fu]
            try:
                r = fu.result()
                log(f"extra ok [{i + 1}/{len(sel)}] {e['event']} {', '.join(a['analysis'] for a in r['analyses']) or 'none'} "
                    f"{r['bytes'] / 1e6:.0f} MB")
            except Exception as x:  # noqa: BLE001
                nfail += 1
                log(f"extra FAIL [{i + 1}/{len(sel)}] {e['event']}: {type(x).__name__}: {x}")
                traceback.print_exc()
    log(f"fetch-extra: done, {nfail} failures")
    return nfail


def plan_event(e, work):
    """the strain sources of an event: one per detector of its LVK analysis"""
    from .lvk import analysis_settings, pe_channels
    d_pe = Path(work) / "pe" / e["event"]
    S = analysis_settings(e, load(d_pe / "analysis.json"))
    ch = pe_channels(load(d_pe / "analyses.json"))
    return {d: plan_detector(e["event"], e["gps"], d, S["start"], S["duration"], lvk_channels=ch.get(d, ())) for d in S["detectors"]}


def strain_job(e, det, src, work, min_free_gb, keep_raw, expected):
    return fetch_cut(e["event"], det, e["run"], src, work, expected.get(src["url"], {}).get("sha256"), min_free_gb, keep_raw)


def run(S, log=None):
    log = log or Log(S.work / "logs" / "fetch.log")
    sel = select(events=S.events, classes=S.classes, selections=S.selections, releases=S.releases)
    expected = manifest_index()
    log(f"fetch: {len(sel)} events, work {S.work}, {S.max_downloads} downloads at a time, floor {S.min_free_gb:g} GB, "
        f"manifest lists {len(expected)} files")
    nfail = 0
    with ProcessPoolExecutor(S.max_downloads) as ex:
        futs = {ex.submit(pe_event, e, S.work, S.min_free_gb, S.keep_raw or S.keep_pe, expected): e for e in sel}
        for i, fu in enumerate(as_completed(futs)):
            e = futs[fu]
            try:
                r = fu.result()
                log(f"pe ok [{i + 1}/{len(sel)}] {e['event']} {r['analysis']} {r['bytes'] / 1e6:.0f} MB")
            except Exception as x:  # noqa: BLE001
                nfail += 1
                log(f"pe FAIL [{i + 1}/{len(sel)}] {e['event']}: {type(x).__name__}: {x}")
                traceback.print_exc()
    jobs, plan = [], {}
    for e in sel:
        if not (S.work / "pe" / e["event"] / "done.json").exists():
            continue
        p = plan_event(e, S.work)
        plan[e["event"]] = p
        for d, src in p.items():
            if src.get("kind") is None:
                log(f"strain PLAN FAIL {e['event']} {d}: {src.get('error')}")
                nfail += 1
                continue
            jobs.append((e, d, src))
    dump(plan, S.work / "strain_plan.json")
    log(f"strain: {len(jobs)} event-detectors")
    with ProcessPoolExecutor(S.max_downloads) as ex:
        futs = {ex.submit(strain_job, e, d, src, S.work, S.min_free_gb, S.keep_raw, expected): (e, d, src) for e, d, src in jobs}
        for i, fu in enumerate(as_completed(futs)):
            e, d, src = futs[fu]
            try:
                r = fu.result()
                log(f"strain ok [{i + 1}/{len(jobs)}] {e['event']} {d} {r['kind']} {r['seconds']} s kept of {r['bytes'] / 1e6:.0f} MB"
                    + (f", {r['nan_samples']} NaN" if r["nan_samples"] else ""))
            except Exception as x:  # noqa: BLE001
                nfail += 1
                log(f"strain FAIL [{i + 1}/{len(jobs)}] {e['event']} {d}: {type(x).__name__}: {x}")
                traceback.print_exc()
    log(f"fetch finished: {nfail} failures")
    return nfail


def write_manifest(S):
    """data/manifest.json from the work folder's download records: every URL with its size and checksums, and
    data/expected_SHA256SUMS from the dataset folder (maintainers: run after a complete, validated build and commit
    both). An event that is not in the work folder keeps its entries of the committed manifest, so a release can be
    added to a published copy without fetching the rest again"""
    files, old = [], {}
    for f in load(MANIFEST)["files"] if MANIFEST.exists() else []:
        old.setdefault(f["event"], []).append(f)
    for e in select():
        d = S.work / "pe" / e["event"]
        if not (d / "done.json").exists():
            if e["event"] in old:
                files += old[e["event"]]
                continue
            raise SystemExit(f"{e['event']}: PE not fetched")
        r = load(d / "done.json")
        files.append({k: r.get(k) for k in ("kind", "event", "url", "release", "source", "zenodo_record", "doi", "bytes", "md5", "md5_published", "sha256")})
        for x in r["extra"]:
            files.append(dict(x, detector=None))
        for p in sorted((S.work / "strain" / e["event"]).glob("*.json")):
            s = load(p)
            files.append(dict(kind=s["kind"], event=s["event"], detector=s["detector"], url=s["url"], release=s["release"],
                              zenodo_record=s["zenodo_record"], doi=s["doi"], bytes=s["bytes"], md5=s["md5"],
                              md5_published=s["md5_published"], sha256=s["sha256"], cut_gps=[s["gps_start"], s["gps_start"] + s["seconds"]],
                              cut_sha256=s["npz_sha256"]))
    sums = Path(S.out) / "SHA256SUMS"
    if sums.exists():                      # the bit-for-bit reference for rebuilds (validate.check_expected)
        from .validate import EXPECTED_SUMS, unstable
        EXPECTED_SUMS.write_text("".join(l + "\n" for l in sums.read_text().splitlines() if not unstable(l.split("  ", 1)[1])))
    dump(dict(description="every upstream file the dataset is built from: url, bytes, md5 (published by Zenodo where "
                          "md5_published), sha256 (recorded at download; GWOSC and the DCC publish no checksums). "
                          "Written by `lvk-catalogue manifest`; fetch verifies every download against it.",
              n_files=len(files), total_bytes=sum(f["bytes"] for f in files), files=files), MANIFEST)
    return files
