"""Selection: the confident BBH events with published LVK PE, and the PE release file of each.

Rules (speed-limit tools/catalogue/build_index.py and results/catalogue/make_configs.py):
- confident: every event of GWOSC's cumulative `GWTC` list (each catalogue's own definition: GWTC-2.1 and GWTC-3
  p_astro > 0.5; GWTC-4.x/5.0 p_astro >= 0.5 or FAR < 1/yr; the GWTC-1 BBHs as re-analysed in GWTC-2.1);
- published PE: the event has a file in one of the PE releases of sources.PE_RELEASES;
- BBH: from GWOSC's median source masses with a 3 Msun threshold (BNS m1 < 3, NSBH m2 < 3 <= m1, BBH otherwise).
The PE file: GWTC-2.1 and GWTC-3 publish a cosmo and a nocosmo file per event; the analysis is taken from the
nocosmo file (as speed-limit did). GWTC-4.1 and GWTC-5.0 publish one combined file.
"""
import datetime as dt
import re

from .sources import DOIS, PE_RELEASES, run_of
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


def select(snap=SNAPSHOT, events=None):
    """the selected events, sorted by GPS time: dicts with the GWOSC list entry and the chosen PE file"""
    gw = load(snap / "gwosc_eventapi_GWTC.json")["events"]
    pf = pe_files(snap)
    out = []
    for key, e in sorted(gw.items(), key=lambda kv: kv[1]["GPS"]):
        name = pe_name(e["commonName"], pf, e["GPS"])
        if name is None or cls(e) != "BBH":
            continue
        f = choose_file(pf[name])
        out.append(dict(event=name, gwosc_key=key, gwosc_name=e["commonName"], catalog=e["catalog.shortName"],
                        run=run_of(e["catalog.shortName"], e["GPS"]), gps=e["GPS"], release=f["release"],
                        network_snr=e.get("network_matched_filter_snr"), jsonurl=e["jsonurl"], pe=f))
    if events:
        want = set(events)
        out = [r for r in out if r["event"] in want or r["gwosc_name"] in want]
        missing = want - {r["event"] for r in out} - {r["gwosc_name"] for r in out}
        if missing:
            raise SystemExit(f"not in the selection: {sorted(missing)}")
    return out


def counts(sel):
    from collections import Counter
    return Counter((r["release"], r["run"]) for r in sel)
