"""Strain: which file per detector, and the cut that is kept.

Which file (speed-limit tools/catalogue/plan_strain.py, build_index.py, results/catalogue/make_configs.py
--strain-rate 16k; the decisions of speed-limit data/catalogue/README.md):
  lvk_glitch_subtracted  the collaboration's glitch-subtracted frame (Zenodo 6477075 / 5546679 / 16857059 / 25204047),
                         where one was released for this detector, its span contains the event's GPS time and the LVK
                         read a glitch-subtracted channel (else the frame is another event's: GW250725_040944 is in the
                         L1 frame of GW250725_042050). The subtracted channel is taken unchanged (the frame also holds
                         the unsubtracted strain and the glitch model).
  gwosc_16k              otherwise GWOSC's 4096 s, 16 kHz HDF5 file of the event (GWOSC's 4 kHz files are decimated
                         with a filter that is ~1% low in band; the LVK analysed the 16 kHz data)
  gwosc_4k               where GWOSC has no 16 kHz file for the detector: its 4 kHz file (the event's, the GWTC-1
                         event release's, or the O3a bulk archive's; sources.SPECIAL_4K, sources.BULK)
The cut (speed-limit tools/catalogue/fetch_16k_segments.py), for every kind: whole GPS seconds
[floor(start) - PAD, ceil(start + duration) + PAD] within the file, start = trigger + post - duration of the LVK
analysis. The samples are the source file's, unchanged (no resampling, float64).

Each cut is written to <work>/strain/<event>/<IFO>.npz with a record <IFO>.json (source url, bytes, sha256,
channel, the NaN runs touching the cut). The raw file is deleted right after the cut (streaming: the full 16 kHz
fetch would not fit on most disks).
"""
import math
import re
from pathlib import Path

import numpy as np

from .lvk import CLEAN_CHAN
from .net import fetch, head_size
from .sources import BULK, CLEANED_RELEASES, SPECIAL_4K, T1700406_GW170817, bulk_urls, doc_channel  # noqa: F401
from .util import SNAPSHOT, dump, load, read_npz, sha256, write_npz

PAD = 8                      # seconds kept on each side of the analysis segment
GRID_RATE = 4096.0           # segment start times are samples of the 4096 Hz grid (speedlimit.catalogue.GRID_RATE)
TAGS = ("T1700406_v4", "T1700406_v3", "P1800169_v4", "BAYESWAVE_S00")
FRAME_RE = re.compile(r"([HLV])-(\w+?)-(\d+)-(\d+)\.gwf$")


# ----------------------------------------------------------------------------------------------------- the analysis segment
def segment(x, t0, dt, trigger_time, post, duration):
    """(segment, t_start): the analysis segment cut from a strain array starting at integer GPS second t0, exactly as
    speed-limit's speedlimit.catalogue.segment: t_start is the sample of the 4096 Hz grid at or before
    trigger + post - duration; the segment has duration / dt samples"""
    start = trigger_time + post - duration
    assert abs(t0 - round(t0)) < 1e-9, t0
    t_start = t0 + np.floor((start - t0) * GRID_RATE + 1e-9) / GRID_RATE
    i0 = int(round((t_start - t0) / dt))
    n = int(round(duration / dt))
    assert abs(t0 + i0 * dt - t_start) < 1e-9 and 0 <= i0 and i0 + n <= len(x), (i0, n, len(x))
    return np.asarray(x[i0:i0 + n], np.float64), t_start


def asd_ratio(x, dt, f_psd, s_psd, fmin, fmax):
    """the median over [fmin, fmax] of the Welch ASD of x divided by the ASD of a PSD (f_psd, s_psd)"""
    from scipy.signal import welch
    nper = int(min(4.0, len(x) * dt / 4) / dt)
    f, p = welch(x, fs=1 / dt, nperseg=nper)
    m = (f >= fmin) & (f <= fmax)
    return float(np.median(np.sqrt(p[m] / np.interp(f[m], f_psd, s_psd))))


def finite_stretch(x):
    """the longest run of finite samples of x"""
    ok = np.isfinite(x)
    if ok.all():
        return x
    edges = np.flatnonzero(np.diff(np.concatenate([[0], ok.astype(np.int8), [0]])))
    a, b = max(zip(edges[::2], edges[1::2]), key=lambda r: r[1] - r[0])
    return x[a:b]


def loudest_second(x, t0, dt, f_psd, s_psd, fmin, fmax):
    """(GPS start, ASD ratio) of the whole second of x with the largest asd_ratio: where a loud transient is"""
    n = int(round(1 / dt))
    best = (None, -1.0)
    for i in range(0, len(x) - n + 1, n):
        c = x[i:i + n]
        if np.all(np.isfinite(c)):
            r = asd_ratio(c, dt, f_psd, s_psd, fmin, fmax)
            if r > best[1]:
                best = (t0 + i * dt, r)
    return best


def cut_range(t0, t_end, start, duration, pad=PAD):
    """[a, b) in whole GPS seconds: the analysis segment plus pad, within the file"""
    return max(int(t0), int(math.floor(start)) - pad), min(int(t_end), int(math.ceil(start + duration)) + pad)


def load_cut(path):
    z = read_npz(path)
    return z["strain"], float(z["gps_start"]), 1.0 / float(z["sample_rate"]), z


# ---------------------------------------------------------------------------------------------------------------- planning
def frames(snap=SNAPSHOT):
    out = []
    for rid, cat in CLEANED_RELEASES.items():
        rec = load(snap / "zenodo" / f"record_{rid}.json")
        for f in rec["files"]:
            m = FRAME_RE.match(f["key"])
            if m:
                out.append(dict(det=m.group(1) + "1", start=int(m.group(3)), dur=int(m.group(4)), key=f["key"], url=f["url"],
                                size=f["size"], md5=f["checksum"].split(":")[1], release=cat, zenodo_record=rid, doi=rec.get("doi")))
    m = FRAME_RE.search(T1700406_GW170817)                 # GW170817 L1: the GWTC-1 analysis' C02 glitch-subtracted frame
    out.append(dict(det=m.group(1) + "1", start=int(m.group(3)), dur=int(m.group(4)), key=T1700406_GW170817.rsplit("/", 1)[1],
                    url=T1700406_GW170817, size=None, md5=None, release="GWTC-1 (LIGO-T1700406 v3)", zenodo_record=None, doi=None))
    return out


def plan_detector(event, gps, det, seg_start, duration, snap=SNAPSHOT, lvk_channels=()):
    """the source of one detector's strain: dict(kind, url, key, size, md5, t0, t_end, cut=[a, b], release, ...).
    lvk_channels: the channels the LVK's configs read, where the release states them"""
    cf = [f for f in frames(snap) if f["det"] == det and f["start"] <= gps <= f["start"] + f["dur"]]
    if lvk_channels and not any(CLEAN_CHAN.search(c) for c in lvk_channels):      # the frame is another event's
        cf = []
    if cf:
        f = cf[0]
        src = dict(kind="lvk_glitch_subtracted", url=f["url"], key=f["key"], size=f["size"], md5=f["md5"], t0=f["start"],
                   t_end=f["start"] + f["dur"], release=f["release"], zenodo_record=f["zenodo_record"], doi=f["doi"])
    else:
        rec = load(snap / "gwosc_events" / f"{event}.json")
        st = [s for s in next(iter(rec["events"].values())).get("strain", [])
              if s["format"] == "hdf5" and s["duration"] == 4096 and s["detector"] == det]
        s16 = [s for s in st if s["sampling_rate"] == 16384]
        s4 = [s for s in st if s["sampling_rate"] == 4096]
        if s16:
            src = dict(kind="gwosc_16k", url=s16[0]["url"], t0=int(s16[0]["GPSstart"]))
        elif s4:
            src = dict(kind="gwosc_4k", url=s4[0]["url"], t0=int(s4[0]["GPSstart"]))
        elif (event, det) in SPECIAL_4K:
            u = SPECIAL_4K[(event, det)]
            src = dict(kind="gwosc_4k", url=u, t0=int(re.search(r"-(\d+)-4096\.hdf5$", u).group(1)),
                       note="GWTC-1 event release (not in GWOSC's listing for the cumulative GWTC)")
        else:
            urls = bulk_urls(det, seg_start - PAD, seg_start + duration + PAD)
            if len(urls) != 1:
                return dict(kind=None, error=f"no strain file for {det} ({len(urls)} bulk files)")
            src = dict(kind="gwosc_4k", url=urls[0][1], t0=urls[0][0], note="O3a bulk archive (not in GWOSC's event listing)")
        src.update(key=src["url"].rsplit("/", 1)[1], size=None, md5=None, t_end=src["t0"] + 4096, release="GWOSC")
    src["cut"] = list(cut_range(src["t0"], src["t_end"], seg_start, duration))
    return src


# ------------------------------------------------------------------------------------------------------- fetching and cutting
def pick_channel(names, frame):
    """the glitch-subtracted channel of a frame (speed-limit fetch_cleaned.pick_channel)"""
    tag = next((t for t in TAGS if t in frame), None)
    cands = [n for n in names if not n.endswith("_glitch") and (tag is None or n.endswith(tag) or tag in n)]
    if len(names) == 1:
        return names[0]
    if len(cands) != 1:
        raise RuntimeError(f"cannot pick the subtracted channel of {frame}: {names}")
    return cands[0]


def nan_runs(x, t0, dt, a_idx, b_idx):
    """[(gps start, gps end)] of the NaN runs of the whole file x that touch samples [a_idx, b_idx)"""
    bad = ~np.isfinite(x[a_idx:b_idx])
    if not bad.any():
        return []
    full = ~np.isfinite(x)
    edges = np.flatnonzero(np.diff(np.concatenate([[0], full.astype(np.int8), [0]])))
    runs = list(zip(edges[::2], edges[1::2]))
    return [(t0 + s * dt, t0 + e * dt) for s, e in runs if s < b_idx and e > a_idx]


def read_source(path, kind, event, det, run):
    """(array, t0, dt, channel, channels in source) of a downloaded file"""
    if kind == "lvk_glitch_subtracted":
        from gwpy.io.gwf import iter_channel_names
        from gwpy.timeseries import TimeSeries
        names = list(iter_channel_names(str(path)))
        ch = pick_channel(names, path.name)
        ts = TimeSeries.read(str(path), ch)
        return np.asarray(ts.value), float(ts.t0.value), float(ts.dt.value), ch, names
    import h5py
    with h5py.File(path, "r") as f:
        ds = f["strain/Strain"]
        x = np.asarray(ds[()])
        t0 = float(f["meta/GPSstart"][()])
        dt = float(ds.attrs["Xspacing"])
        ch = None
        if "meta/StrainChannel" in f:
            v = f["meta/StrainChannel"][()]
            ch = v.decode() if isinstance(v, bytes) else str(v)
        src = "file" if ch else None
        if not ch:
            ch = doc_channel(event, det, run)
            src = "GWOSC catalogue page" if ch else None
    return x, t0, dt, ch, src


def fetch_cut(event, det, run, src, work, expected_sha256=None, min_free_gb=20.0, keep_raw=False):
    """download one source file, cut it, write <work>/strain/<event>/<det>.npz + .json, delete the raw file"""
    out = Path(work) / "strain" / event
    rec_p, npz_p = out / f"{det}.json", out / f"{det}.npz"
    if rec_p.exists() and npz_p.exists():
        r = load(rec_p)
        if r.get("npz_sha256") == sha256(npz_p):
            return r
    raw = Path(work) / "raw" / "strain" / f"{event}_{src['key']}"
    got = fetch(src["url"], raw, size=src.get("size"), md5=src.get("md5"), sha256=expected_sha256, min_free_gb=min_free_gb)
    try:
        x, t0, dt, ch, ch_info = read_source(raw, src["kind"], event, det, run)
    except Exception:
        raw.unlink(missing_ok=True)
        raise
    assert abs(t0 - round(t0)) < 1e-9 and int(round(t0)) == src["t0"], (t0, src["t0"])
    t0 = int(round(t0))
    a, b = src["cut"]
    i0, i1 = int(round((a - t0) / dt)), int(round((b - t0) / dt))
    assert 0 <= i0 < i1 <= len(x), (i0, i1, len(x))
    data = np.ascontiguousarray(x[i0:i1], dtype=np.float64)
    assert x.dtype == np.float64, x.dtype                      # no conversion: the samples are the file's
    runs = nan_runs(x, t0, dt, i0, i1)
    rate = 1.0 / dt
    assert abs(rate - round(rate)) < 1e-6, rate
    write_npz(npz_p, dict(strain=data, gps_start=np.int64(a), sample_rate=np.float64(round(rate)), detector=det,
                          channel=ch or "", kind=src["kind"], source_url=src["url"], source_file=src["key"],
                          source_sha256=got["sha256"], source_bytes=np.int64(got["bytes"]), source_gps_start=np.int64(t0),
                          release=src.get("release") or ""))
    rec = dict(event=event, detector=det, kind=src["kind"], url=src["url"], key=src["key"], bytes=got["bytes"],
               sha256=got["sha256"], md5=got["md5"], md5_published=bool(src.get("md5")), release=src.get("release"),
               zenodo_record=src.get("zenodo_record"), doi=src.get("doi"), source_gps_start=t0, source_samples=int(len(x)),
               sample_rate=round(rate), gps_start=a, seconds=b - a, nan_runs=runs, nan_samples=int((~np.isfinite(data)).sum()),
               channel=ch, channel_source=("frame" if src["kind"] == "lvk_glitch_subtracted" else ch_info),
               frame_channels=ch_info if src["kind"] == "lvk_glitch_subtracted" else None, note=src.get("note"),
               npz_sha256=sha256(npz_p), download_seconds=got["seconds"], retries=got["retries"])
    dump(rec, rec_p)
    if not keep_raw:
        raw.unlink(missing_ok=True)
    return rec


def size_of(src):
    return src.get("size") or head_size(src["url"])
