"""The fetch stage: download every input, verify it, extract or cut what the dataset needs, delete the raw file.

    lvk-catalogue fetch [--events E ...] [--max-downloads 3] [--min-free-gb 20] [--keep-raw]

1. PE: per event, the PE release file (Zenodo, md5-verified) -> pe.inspect / pe.extract -> <work>/pe/<event>/
   (+ the GWTC-1 PSD file of the two events with the PSD-source fallback).
2. strain: per event and detector of the LVK analysis, the source file (strain.plan_detector) -> strain.fetch_cut ->
   <work>/strain/<event>/<IFO>.npz.
Every file is checked against the committed manifest (data/manifest.json: url, bytes, md5, sha256) when the manifest
lists it; a mismatch stops that file (an upstream change), reported in the log. Resumable: finished events and
detectors are skipped, partial downloads continue. At most --max-downloads downloads run at once.
"""
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from .net import fetch
from .pe import default_analysis, extract, gwtc1_psds, inspect, preferred_label
from .select import select
from .sources import GWTC1_PSD_FALLBACK
from .strain import fetch_cut, plan_detector
from .util import MANIFEST, SNAPSHOT, Log, dump, load


def manifest_index():
    if not MANIFEST.exists():
        return {}
    return {f["url"]: f for f in load(MANIFEST)["files"]}


def pe_event(e, work, min_free_gb, keep_raw, expected):
    ev, f = e["event"], e["pe"]
    d = Path(work) / "pe" / ev
    if (d / "done.json").exists():
        return load(d / "done.json")
    raw = Path(work) / "raw" / "pe" / f["release"] / f["key"]
    exp = expected.get(f["url"], {})
    got = fetch(f["url"], raw, size=f["size"], md5=f["md5"], sha256=exp.get("sha256"), min_free_gb=min_free_gb)
    recs = inspect(raw, ev, f["release"], f["key"], got["sha256"])
    pref = preferred_label(load(SNAPSHOT / "gwosc_events" / f"{ev}.json"))
    a = default_analysis(recs, pref)
    if a is None:
        raise RuntimeError(f"{ev}: no analysis with PSDs in {f['key']}")
    info = dict(f, sha256=got["sha256"], bytes=got["bytes"])
    pri = extract(raw, ev, f["release"], info, a["analysis"], d)
    extra = []
    if ev in GWTC1_PSD_FALLBACK:
        url = GWTC1_PSD_FALLBACK[ev]
        dat = Path(work) / "raw" / "gwtc1" / url.rsplit("/", 1)[1]
        g1 = fetch(url, dat, sha256=expected.get(url, {}).get("sha256"), min_free_gb=min_free_gb)
        gwtc1_psds(dat, ev, d)
        extra.append(dict(kind="gwtc1_psd", event=ev, url=url, bytes=g1["bytes"], sha256=g1["sha256"], md5=g1["md5"], md5_published=False))
        if not keep_raw:
            dat.unlink()
    dump(recs, d / "analyses.json")
    dump(dict(a, priors_analytic=pri, preferred_label=pref), d / "analysis.json")
    done = dict(kind="pe", event=ev, url=f["url"], key=f["key"], release=f["release"], zenodo_record=f["zenodo_record"],
                doi=f["doi"], bytes=got["bytes"], sha256=got["sha256"], md5=got["md5"], md5_published=True,
                analysis=a["analysis"], download_seconds=got["seconds"], retries=got["retries"], extra=extra)
    dump(done, d / "done.json")
    if not keep_raw:
        raw.unlink()
    return done


def plan_event(e, work):
    """the strain sources of an event: one per detector of its LVK analysis"""
    from .config import settings
    a = load(Path(work) / "pe" / e["event"] / "analysis.json")
    S = settings(a, e["gps"])
    return {d: plan_detector(e["event"], e["gps"], d, S["seg_start"], S["duration"]) for d in S["dets"]}


def strain_job(e, det, src, work, min_free_gb, keep_raw, expected):
    return fetch_cut(e["event"], det, e["run"], src, work, expected.get(src["url"], {}).get("sha256"), min_free_gb, keep_raw)


def run(S, log=None):
    log = log or Log(S.work / "logs" / "fetch.log")
    sel = select(events=S.events)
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
    """data/manifest.json from the work folder's download records: every URL with its size and checksums
    (maintainers: run after a complete fetch and commit the result)"""
    files = []
    for e in select():
        d = S.work / "pe" / e["event"]
        if not (d / "done.json").exists():
            raise SystemExit(f"{e['event']}: PE not fetched")
        r = load(d / "done.json")
        files.append({k: r[k] for k in ("kind", "event", "url", "release", "zenodo_record", "doi", "bytes", "md5", "md5_published", "sha256")})
        for x in r["extra"]:
            files.append(dict(x, detector=None))
        for p in sorted((S.work / "strain" / e["event"]).glob("*.json")):
            s = load(p)
            files.append(dict(kind=s["kind"], event=s["event"], detector=s["detector"], url=s["url"], release=s["release"],
                              zenodo_record=s["zenodo_record"], doi=s["doi"], bytes=s["bytes"], md5=s["md5"],
                              md5_published=s["md5_published"], sha256=s["sha256"], cut_gps=[s["gps_start"], s["gps_start"] + s["seconds"]],
                              cut_sha256=s["npz_sha256"]))
    dump(dict(description="every upstream file the dataset is built from: url, bytes, md5 (published by Zenodo where "
                          "md5_published), sha256 (recorded at download; GWOSC and the DCC publish no checksums). "
                          "Written by `lvk-catalogue manifest`; fetch verifies every download against it.",
              n_files=len(files), total_bytes=sum(f["bytes"] for f in files), files=files), MANIFEST)
    return files
