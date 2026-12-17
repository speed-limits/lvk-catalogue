"""Selection: the confident BBH events with published LVK PE, and the PE release file of each.

Rules (speed-limit tools/catalogue/build_index.py and results/catalogue/make_configs.py):
- confident: every event of GWOSC's cumulative `GWTC` list (each catalogue's own definition: GWTC-2.1 and GWTC-3
  p_astro > 0.5; GWTC-4.x/5.0/6.0 p_astro >= 0.5 or FAR < 1/yr; the GWTC-1 BBHs as re-analysed in GWTC-2.1);
- published PE: the event has a file in one of the PE releases of sources.PE_RELEASES;
- BBH: from GWOSC's median source masses with a 3 Msun threshold (BNS m1 < 3, NSBH m2 < 3 <= m1, BBH otherwise).
The PE file: GWTC-2.1 and GWTC-3 publish a cosmo and a nocosmo file per event; the analysis is taken from the
nocosmo file (as speed-limit did). GWTC-4.1, GWTC-5.0 and GWTC-6.0 publish one combined file.
"""
import datetime as dt
import re

from .sources import DOIS, MARGINAL_LISTS, NS_ANALYSIS, PE_RELEASES, run_of
from .util import SNAPSHOT, load

EVENT_RE = re.compile(r"(GW\d{6}(?:_\d{6})?)")


def pe_name(common_name, pe_names, gps=None):
    """GWOSC commonName (e.g. 'GW150914') -> event name used in the PE release files ('GW150914_095045').
    Ambiguous prefixes (GW190521 -> GW190521_030229 / GW190521_074359) are resolved by the UTC time of the GPS."""
    if common_name in pe_names:
        return common_name
    c = [n for n in pe_names if n.startswith(common_name + "_")]
    if len(c) > 1 and gps is not None:
        leap = 17 if gps < 1167264018 else 18                       # GPS-UTC offset (leap second 2017-01-01)
        utc = dt.datetime(1980, 1, 6) + dt.timedelta(seconds=float(gps) - leap)
        c = [n for n in c if abs((dt.datetime.strptime(n[2:], "%y%m%d_%H%M%S") - utc).total_seconds()) < 3]
    return c[0] if len(c) == 1 else None


def cls(e):
    m1, m2 = e.get("mass_1_source"), e.get("mass_2_source")
    if m1 is None or m2 is None:
        return "unknown"
    return "BNS" if m1 < 3 else "NSBH" if m2 < 3 else "BBH"


def pe_files(snap=SNAPSHOT):
    """event -> list of PE-release h5 files (dict(release, key, url, size, md5, zenodo_record, doi))"""
    out = {}
    for rel, (ids, _) in PE_RELEASES.items():
        for rid in ids:
            rec = load(snap / "zenodo" / f"record_{rid}.json")
            for f in rec["files"]:
                m = EVENT_RE.search(f["key"])
                if not m or not re.search(r"\.(h5|hdf5)$", f["key"]):
                    continue
                algo, md5 = f["checksum"].split(":")
                assert algo == "md5"
                out.setdefault(m.group(1), []).append(dict(release=rel, key=f["key"], url=f["url"], size=f["size"], md5=md5,
                                                         zenodo_record=rid, doi=rec.get("doi") or DOIS.get(rid)))
    return out


def choose_file(files):
    """the one PE file an event's analysis is read from: nocosmo where the release has cosmo + nocosmo"""
    nc = [f for f in files if "nocosmo" in f["key"]]
    if nc:
        files = nc
    files = [f for f in files if "_cosmo" not in f["key"]]
    assert len(files) == 1, files
    return files[0]


def ns_file(name, f):
    """the PE file of an NS event whose followed analysis is in another release (sources.NS_ANALYSIS)"""
    spec = NS_ANALYSIS.get(name, {})
    if "url" not in spec:
        return f
    key = spec["url"].rsplit("/", 1)[1] if not spec["url"].endswith("/content") else spec["url"].split("/files/")[1].split("/")[0]
    return dict(release=spec["release"], key=key, url=spec["url"], size=None, md5=spec["md5"],
                zenodo_record=None, doi=spec.get("doi"), source=spec["source"])


def select(snap=SNAPSHOT, events=None, classes=None, selections=None, releases=None):
    """the selected events, sorted by GPS time: every event with published PE of GWOSC's cumulative GWTC list
    (selection "confident") and of the GWTC-1/2.1/3 marginal lists ("marginal"); dicts with the GWOSC list entry,
    the class and the PE file the followed analysis is read from. classes / selections / releases filter."""
    lists = [("confident", load(snap / "gwosc_eventapi_GWTC.json")["events"])]
    for c in MARGINAL_LISTS:
        p = snap / f"gwosc_eventapi_{c}.json"
        if p.exists():
            lists.append(("marginal", load(p)["events"]))
    pf = pe_files(snap)
    out, seen = [], set()
    for sel, gw in lists:
        for key, e in gw.items():
            name = pe_name(e["commonName"], pf, e["GPS"])
            if name is None and e["commonName"] in NS_ANALYSIS:          # GW170817: GWTC-1, not in the Zenodo PE releases
                name = e["commonName"]
            if name is None or name in seen:
                continue
            seen.add(name)
            f = ns_file(name, choose_file(pf[name]) if name in pf else None)
            out.append(dict(event=name, gwosc_key=key, gwosc_name=e["commonName"], catalog=e["catalog.shortName"],
                            run=run_of(e["catalog.shortName"], e["GPS"]), gps=e["GPS"],
                            release=catalogue_release(e["catalog.shortName"]), cls=cls(e), selection=sel,
                            network_snr=e.get("network_matched_filter_snr"), p_astro=e.get("p_astro"), far=e.get("far"),
                            jsonurl=e["jsonurl"], pe=f))
    out.sort(key=lambda r: r["gps"])
    if classes:
        out = [r for r in out if r["cls"] in classes]
    if selections:
        out = [r for r in out if r["selection"] in selections]
    if releases:
        out = [r for r in out if r["release"] in releases]
    if events:
        want = set(events)
        out = [r for r in out if r["event"] in want or r["gwosc_name"] in want]
        missing = want - {r["event"] for r in out} - {r["gwosc_name"] for r in out}
        if missing:
            raise SystemExit(f"not in the selection: {sorted(missing)}")
    return out


def catalogue_release(short):
    """GWOSC catalogue short name -> release name (GWTC-2.1-confident -> GWTC-2.1)"""
    return short.replace("-confident", "").replace("-marginal", "")


def counts(sel):
    """BBH per (release, run), plus every class"""
    from collections import Counter
    c = Counter((r["release"], r["run"]) for r in sel if r["cls"] == "BBH")
    c.update(Counter(r["cls"] for r in sel))
    return c
