"""The build stage: assemble the dataset folder from the work folder (no network).

    lvk-catalogue build [--events ...] [--out DIR]

Per event (events/<event>/): config.json, strain/<IFO>.npz, psd/<IFO>.txt, calibration/<IFO>*.txt,
lvk_posterior.parquet, lvk_metadata.json. Then the index files (finalize): events.parquet / events.csv,
metadata.jsonl (the viewer gallery, once plots exist), README.md (the dataset card) and SHA256SUMS.
"""
import json
import shutil
import subprocess
from pathlib import Path

from . import __version__
from .config import chnorm, make_config, pe_channels
from .config_tidal import make_config_tidal
from .select import select
from .util import Log, dump, load, sha256

PLOTS = ("posterior", "asd", "qtransform", "calibration")


def strain_records(work, ev, analyses):
    """det -> strain record (strain.fetch_cut) with npz path, version and channel check"""
    pch = pe_channels(analyses)
    out = {}
    for p in sorted((Path(work) / "strain" / ev).glob("*.json")):
        r = load(p)
        d = r["detector"]
        pe_ch = {chnorm(c) for c in pch.get(d, [])}
        r["npz"] = p.with_suffix(".npz")
        r["version"] = "cleaned" if r["kind"] == "lvk_glitch_subtracted" else "gwosc"
        r["channel_matches_pe"] = (chnorm(r["channel"]) in pe_ch) if (r.get("channel") and pe_ch) else None
        out[d] = r
    return out


def copy(src, dst):
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() and dst.stat().st_size == Path(src).stat().st_size and sha256(dst) == sha256(src):
        return
    tmp = dst.with_name(dst.name + ".tmp")
    shutil.copyfile(src, tmp)
    tmp.replace(dst)


def build_event(e, work, out):
    ev = e["event"]
    W = Path(work) / "pe" / ev
    a = load(W / "analysis.json")
    analyses = load(W / "analyses.json")
    st = strain_records(work, ev, analyses)
    mism = ";".join(f"{d}:{chnorm(r['channel'])}" for d, r in sorted(st.items()) if r["channel_matches_pe"] is False)
    if a.get("route") == "tidal":                     # NS events followed through a tidal analysis (config_tidal.py)
        cfg, psd_files = make_config_tidal(e, a, W / "files", st)
    else:
        cfg, psd_files = make_config(ev, e, a, a["priors_analytic"], W / "files", st, mism,
                                     gwtc1_dir=(W / "gwtc1") if (W / "gwtc1").exists() else None)
        if e["cls"] != "BBH":                         # an NS event the LVK analysed only with BBH models (route "xphm")
            cfg["ns_class"] = e["cls"]
            cfg["flags"].append(f"ns_pass_xphm: GWOSC class {e['cls']} (m2_source < 3 Msun); the LVK analysed it with the BBH model "
                                "followed here (no tides), as the BBH pass")
    cfg["selection"] = e["selection"]
    E = Path(out) / "events" / ev
    if E.exists():                       # stale files of a detector no longer in the config
        for p in list(E.glob("strain/*.npz")) + list(E.glob("psd/*.txt")) + list(E.glob("calibration/*.txt")):
            if p.name.split(".")[0].split("_")[0] not in cfg["detectors"]:
                p.unlink()
    for d in cfg["detectors"]:
        copy(st[d]["npz"], E / "strain" / f"{d}.npz")
        for stem, name in (("calibration", f"{d}.txt"), ("calibration_raw", f"{d}_raw.txt"),
                           ("calibration_envelope", f"{d}_pesummary_envelope.txt")):
            if (W / "files" / f"{stem}_{d}.txt").exists():
                copy(W / "files" / f"{stem}_{d}.txt", E / "calibration" / name)
    for rel, src in psd_files.items():
        copy(src, E / rel)
    copy(W / "posterior.parquet", E / "lvk_posterior.parquet")
    copy(W / "metadata.json", E / "lvk_metadata.json")
    dump(cfg, E / "config.json")
    return cfg


def run(S, log=None):
    log = log or Log(S.work / "logs" / "build.log")
    sel = select(events=S.events, classes=S.classes, selections=S.selections)
    nf = nskip = 0
    for e in sel:
        if not (Path(S.work) / "pe" / e["event"] / "done.json").exists():
            nskip += 1
            continue
        try:
            cfg = build_event(e, S.work, S.out)
            if not cfg["runnable"]:
                log(f"build {e['event']}: not runnable as is: {cfg['reasons']}")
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
    rows = []
    for p in sorted((Path(out) / "events").glob("*/config.json")):
        c = json.loads(p.read_text())
        md = json.loads((p.parent / "lvk_metadata.json").read_text())
        ev = c["event"]
        row = dict(event=ev, release=c["catalog"].replace("-confident", "").replace("-marginal", ""), catalog=c["catalog"],
                   **{"class": c.get("ns_class", "BBH")}, selection=c.get("selection"), run=c["run"], gps=c["gps_gwosc"],
                   trigger_time=c["trigger_time"], detectors=",".join(c["detectors"]), n_detectors=len(c["detectors"]),
                   duration=c["duration"], post_trigger_duration=c["post_trigger_duration"],
                   f_min=min(c["f_min"].values()), f_max=max(c["f_max"].values()), f_ref=c["f_ref"],
                   **{f"strain_{d}": c["strain"][d]["kind"] if d in c["strain"] else None for d in ("H1", "L1", "V1")},
                   lvk_release=c["lvk"]["release"], lvk_analysis=c["lvk"]["analysis"], lvk_file=md["file"],
                   waveform=c.get("waveform"), lvk_doi=md.get("doi"), lvk_nsamples=c["lvk"]["nsamples"],
                   lvk_sampling_frequency=c["lvk"]["sampling_frequency"], lvk_ln_bayes_factor=c["lvk"]["ln_bayes_factor"],
                   network_snr_gwosc=c["network_snr_gwosc"],
                   flags=";".join(f.split(":")[0] for f in c["flags"]), runnable=c["runnable"], folder=f"events/{ev}",
                   **{f"{k}_plot": f"events/{ev}/plots/{k}.png" for k in PLOTS})
        rows.append(row)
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
                f.write(json.dumps(dict(event=r["event"], release=r["release"], run=r["run"], detectors=r["detectors"],
                                        network_snr=r["network_snr_gwosc"],
                                        **{f"{k}_file_name": r[f"{k}_plot"] for k in PLOTS})) + "\n")
    elif (out / "metadata.jsonl").exists():
        (out / "metadata.jsonl").unlink()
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
