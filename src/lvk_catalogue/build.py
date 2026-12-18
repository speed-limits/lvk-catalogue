"""The build stage: assemble the dataset folder from the work folder (no network).

    lvk-catalogue build [--events ...] [--out DIR]

Per event (events/<event>/): event.json, strain/<IFO>.npz, psd/<IFO>.txt, calibration/<IFO>*.txt,
lvk_posterior.parquet, lvk_metadata.json. Then the index files (finalize): events.parquet / events.csv,
metadata.jsonl (the viewer gallery, once plots exist), README.md (the dataset card) and SHA256SUMS.
"""
import json
import shutil
import subprocess
from pathlib import Path

from . import __version__
from .event import event_record
from .lvk import analysis_settings, config_discrepancies, model_settings
from .sources import analysis_rule
from .select import select
from .util import Log, dump, load, sha256

PLOTS = ("posterior", "asd", "qtransform", "calibration")


def strain_records(work, ev):
    """det -> strain record (strain.fetch_cut) with its npz path"""
    out = {}
    for p in sorted((Path(work) / "strain" / ev).glob("*.json")):
        r = load(p)
        r["npz"] = p.with_suffix(".npz")
        out[r["detector"]] = r
    return out


def copy(src, dst):
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() and dst.stat().st_size == Path(src).stat().st_size and sha256(dst) == sha256(src):
        return
    tmp = dst.with_name(dst.name + ".tmp")
    shutil.copyfile(src, tmp)
    tmp.replace(dst)


def lvk_metadata(sel, a, analyses, S, meta, disc):
    """lvk_metadata.json: the release's metadata of the analysis (pe.extract) + its settings as the release states them"""
    T = a.get("tidal_inputs") or {}
    return dict(meta, why_this_analysis=analysis_rule(sel["event"], sel["cls"]),
                settings=dict({k: v for k, v in S.items() if k not in ("assumed",)}, assumed=S["assumed"], **model_settings(a, meta)),
                config_discrepancies=disc,
                **({"prior_samples_range": T["prior_sample_bounds"]} if T.get("prior_sample_bounds") else {}),
                analyses_in_release=[{k: r.get(k) for k in ("analysis", "approximant", "nsamples", "sampler_ln_bayes_factor", "psd_ifos")}
                                     for r in analyses])


def build_event(e, work, out):
    ev = e["event"]
    W = Path(work) / "pe" / ev
    a = load(W / "analysis.json")
    analyses = load(W / "analyses.json")
    meta = load(W / "metadata.json")
    S = analysis_settings(e, a)
    disc = config_discrepancies(meta)
    rec, files = event_record(e, a, S, strain_records(work, ev), analyses, W / "files",
                              (W / "gwtc1") if (W / "gwtc1").exists() else None, disc)
    E = Path(out) / "events" / ev
    if E.exists():                       # files no longer produced (a changed build): removed
        keep = set(files) | {"event.json", "lvk_metadata.json", "lvk_posterior.parquet"}
        for p in E.rglob("*"):
            rel = p.relative_to(E).as_posix()
            if p.is_file() and p.parent.name != "plots" and not rel.startswith("lvk_posteriors/") and rel not in keep:
                p.unlink()
    for rel, src in files.items():
        copy(src, E / rel)
    copy(W / "posterior.parquet", E / "lvk_posterior.parquet")
    dump(lvk_metadata(e, a, analyses, S, meta, disc), E / "lvk_metadata.json")
    dump(rec, E / "event.json")
    if (W / "lvk_posteriors" / "done.json").exists():     # the other LVK analyses (fetch-extra)
        from .extras import write_event
        write_event(e, W / "lvk_posteriors", E)
    return rec


def run(S, log=None):
    log = log or Log(S.work / "logs" / "build.log")
    sel = select(events=S.events, classes=S.classes, selections=S.selections, releases=S.releases)
    nf = nskip = 0
    for e in sel:
        W = Path(S.work) / "pe" / e["event"]
        if not (W / "done.json").exists() or any(not (Path(S.work) / "strain" / e["event"] / f"{d}.npz").exists()
                                                  for d in analysis_settings(e, load(W / "analysis.json"))["detectors"]):
            nskip += 1                   # not (completely) fetched yet
            continue
        try:
            rec = build_event(e, S.work, S.out)
            if rec["notes"]:
                log(f"build {e['event']}: notes " + ", ".join(n["code"] for n in rec["notes"]))
        except Exception as x:  # noqa: BLE001
            nf += 1
            log(f"build FAIL {e['event']}: {type(x).__name__}: {x}")
    finalize(S, log)
    log(f"build: {len(sel) - nf - nskip} events written to {S.out}, {nf} failed, {nskip} not fetched yet")
    nf += nskip
    return nf


# ------------------------------------------------------------------------------------------------------------ index files
def code_version():
    """(commit, dirty) of the git checkout this package runs from, if it is one"""
    root = Path(__file__).resolve().parents[2]
    try:
        c = subprocess.run(["git", "-C", str(root), "rev-parse", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()
        dirty = bool(subprocess.run(["git", "-C", str(root), "status", "--porcelain", "--untracked-files=no"],
                                    capture_output=True, text=True).stdout.strip())
        tag = subprocess.run(["git", "-C", str(root), "describe", "--tags", "--exact-match"], capture_output=True, text=True).stdout.strip()
        return c, dirty, tag or None
    except Exception:  # noqa: BLE001
        return None, None, None


def event_rows(out):
    from .extras import summary
    rows = []
    for p in sorted((Path(out) / "events").glob("*/event.json")):
        r = json.loads(p.read_text())
        md = json.loads((p.parent / "lvk_metadata.json").read_text())
        st = md["settings"]
        ev = r["event"]
        rows.append(dict(event=ev, gwosc_name=r["gwosc_name"], **{"class": r["class"]}, selection=r["selection"], release=r["release"],
                         catalog=r["catalog"], run=r["run"], gps=r["gps_gwosc"], network_snr_gwosc=r["network_snr_gwosc"],
                         p_astro=r["p_astro"], trigger_time=r["analysis_segment"]["trigger_time"],
                         segment_start=r["analysis_segment"]["start"], duration=r["analysis_segment"]["duration"],
                         detectors_lvk=",".join(r["detectors_lvk"]), detectors_with_strain=",".join(r["detectors_with_strain"]),
                         **{f"strain_{d}": r["strain"][d]["kind"] if d in r["strain"] else None for d in ("H1", "L1", "V1")},
                         lvk_f_min=min(st["f_min"].values()), lvk_f_max=max(st["f_max"].values()), lvk_f_ref=st["f_ref"],
                         lvk_sampling_frequency=st["sampling_frequency"], lvk_approximant=st.get("approximant"),
                         lvk_release=r["lvk"]["release"], lvk_analysis=r["lvk"]["analysis"], lvk_file=md["file"], lvk_doi=md.get("doi"),
                         lvk_nsamples=md["nsamples"], lvk_ln_bayes_factor=md.get("ln_bayes_factor"),
                         lvk_other_analyses=summary(p.parent),
                         notes=";".join(sorted({n["code"] for n in r["notes"]})), folder=f"events/{ev}",
                         **{f"{k}_plot": f"events/{ev}/plots/{k}.png" for k in PLOTS}))
    return rows


def finalize(S, log=print):
    import pandas as pd
    import pyarrow as pa
    import pyarrow.parquet as pq
    out = Path(S.out)
    rows = event_rows(out)
    if not rows:
        return
    df = pd.DataFrame(rows)
    pq.write_table(pa.Table.from_pandas(df, preserve_index=False).replace_schema_metadata(None), out / "events.parquet",
                   compression="zstd")
    df.to_csv(out / "events.csv", index=False)
    have_plots = all((out / r[f"{k}_plot"]).exists() for r in rows for k in PLOTS)
    if have_plots:
        with open(out / "metadata.jsonl", "w") as f:
            for r in rows:
                f.write(json.dumps({**{k: v for k, v in r.items() if not k.endswith("_plot")},
                                    **{f"{k}_file_name": r[f"{k}_plot"] for k in PLOTS}}) + "\n")
    elif (out / "metadata.jsonl").exists():
        (out / "metadata.jsonl").unlink()
    if have_plots:                                   # catalogue-level plots (summary/), with the per-event ones
        from .summary import run as summary
        summary(out, rows, log)
    from .card import card
    (out / "README.md").write_text(card(df, code_version(), have_plots, __version__, getattr(S, "repo_id", None)))
    write_sums(out)
    log(f"finalize: {len(rows)} events; plots {'complete' if have_plots else 'incomplete'}; SHA256SUMS written")


def write_sums(out):
    lines = []
    for p in sorted(Path(out).rglob("*")):
        if p.is_file() and p.name != "SHA256SUMS" and not any(x.startswith(".") for x in p.relative_to(out).parts):
            lines.append(f"{sha256(p)}  {p.relative_to(out).as_posix()}")
    (Path(out) / "SHA256SUMS").write_text("\n".join(lines) + "\n")
