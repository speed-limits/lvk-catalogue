"""Snapshot the upstream metadata (GWOSC event lists and per-event records, Zenodo file lists) into the package's
data/snapshot/ folder. The snapshot is committed: it fixes the selection, the URLs and the published checksums, so a
rebuild from a tagged commit fetches exactly the same files even if the portals change later.

    lvk-catalogue snapshot [--refresh]      (maintainers; a normal rebuild uses the committed snapshot)

Writes
  gwosc_eventapi_GWTC.json         GWOSC's cumulative GWTC event list (https://gwosc.org/eventapi/json/GWTC/)
  gwosc_eventapi_GWTC-*-marginal.json   the GWTC-1 / 2.1 / 3 marginal lists
  gwosc_events/<event>.json        GWOSC per-event record of every selected event (strain URLs, PE links)
  zenodo/record_<id>.json          Zenodo records of the PE and glitch-subtraction releases, trimmed to the stable
                                   fields (id, doi, title, version, publication date, files: key, size, checksum, url)
"""
from concurrent.futures import ThreadPoolExecutor

from .net import get_json
from .sources import CLEANED_RELEASES, GWOSC, MARGINAL_LISTS, PE_RELEASES, ZENODO
from .util import SNAPSHOT, dump


def trim_zenodo(rec):
    md = rec.get("metadata", {})
    return dict(id=rec["id"], doi=rec.get("doi"), title=rec.get("title") or md.get("title"), version=md.get("version"),
                publication_date=md.get("publication_date"),
                files=sorted([dict(key=f["key"], size=f["size"], checksum=f["checksum"], url=f["links"]["self"])
                              for f in rec["files"]], key=lambda f: f["key"]))


def snapshot(refresh=False, snap=SNAPSHOT, log=print):
    from .select import select
    p = snap / "gwosc_eventapi_GWTC.json"
    if refresh or not p.exists():
        dump(get_json(f"{GWOSC}/eventapi/json/GWTC/"), p)
    for c in MARGINAL_LISTS:
        q = snap / f"gwosc_eventapi_{c}.json"
        if refresh or not q.exists():
            dump(get_json(f"{GWOSC}/eventapi/json/{c}/"), q)
    recs = [r for ids, _ in PE_RELEASES.values() for r in ids] + list(CLEANED_RELEASES)
    for r in recs:
        q = snap / "zenodo" / f"record_{r}.json"
        if refresh or not q.exists():
            dump(trim_zenodo(get_json(f"{ZENODO}/api/records/{r}")), q)
    sel = select(snap)

    def one(e):
        q = snap / "gwosc_events" / f"{e['event']}.json"
        if refresh or not q.exists():
            dump(get_json(e["jsonurl"]), q)
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(one, sel))
    log(f"snapshot: {len(sel)} selected events, {len(recs)} zenodo records -> {snap}")
    return sel
