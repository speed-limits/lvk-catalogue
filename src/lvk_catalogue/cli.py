"""lvk-catalogue: build the LVK confident-BBH analysis-input dataset from GWOSC and Zenodo.

    uv run lvk-catalogue all --out <dataset dir> [--work <work dir>]        fetch, build, plots, validate
    uv run lvk-catalogue fetch|build|plots|validate [--events E ...]        one stage (each resumable, idempotent)
    uv run lvk-catalogue publish --repo-id <namespace>/<name> [--tag v1.0]   optional: upload to Hugging Face
    uv run lvk-catalogue download --repo-id <namespace>/<name> --out DIR    a published copy
    uv run lvk-catalogue snapshot | manifest | compare                       maintainer commands (README)

Directories: --work (env LVK_CATALOGUE_WORK, default ./work) holds downloads in progress and extracted inputs;
--out (env LVK_CATALOGUE_OUT, default ./dataset) is the dataset folder.
"""
import argparse
import os
import sys

from .util import Log, Settings, limit_threads


def common(p):
    p.add_argument("--work", default=os.environ.get("LVK_CATALOGUE_WORK", "work"), help="work folder (default ./work)")
    p.add_argument("--out", default=os.environ.get("LVK_CATALOGUE_OUT", "dataset"), help="dataset folder (default ./dataset)")
    p.add_argument("--events", nargs="*", default=[], help="only these events (default: all 351)")
    p.add_argument("--class", dest="classes", nargs="*", default=[], choices=["BBH", "NSBH", "BNS"],
                   help="only these source classes (default: all)")
    p.add_argument("--selection", dest="selections", nargs="*", default=[], choices=["confident", "marginal"],
                   help="only confident / marginal events (default: both)")
    p.add_argument("--release", dest="releases", nargs="*", default=[],
                   help="only the events of these catalogues, e.g. GWTC-6.0 (default: all)")
    p.add_argument("--threads", type=int, default=int(os.environ.get("LVK_CATALOGUE_THREADS", 4)),
                   help="processes / threads for CPU work (default 4)")
    p.add_argument("--nice", type=int, default=int(os.environ.get("LVK_CATALOGUE_NICE", 10)), help="niceness increment (default 10)")
    p.add_argument("--max-downloads", type=int, default=int(os.environ.get("LVK_CATALOGUE_MAX_DOWNLOADS", 3)),
                   help="concurrent downloads (default 3; please keep it small)")
    p.add_argument("--min-free-gb", type=float, default=float(os.environ.get("LVK_CATALOGUE_MIN_FREE_GB", 20)),
                   help="never start a download that would leave less free space (default 20 GB)")
    p.add_argument("--keep-raw", action="store_true", help="keep the downloaded source files (default: delete after extraction)")
    p.add_argument("--keep-pe", action="store_true", help="keep the downloaded PE release files (~100 GB; allows re-extraction offline)")
    p.add_argument("--draws", type=int, default=200, help="posterior draws for the waveform band in posterior.png")
    p.add_argument("--repo-id", default=os.environ.get("LVK_CATALOGUE_REPO_ID"),
                   help="Hugging Face dataset repo (<namespace>/<name>) for publish / download and the card's loading example")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="lvk-catalogue", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, hlp in [("all", "fetch, build, plots, validate"), ("fetch", "download, verify, extract and cut the inputs"),
                      ("fetch-extra", "download the PE files again and extract the extra LVK analyses (SEOBNRv5PHM)"),
                      ("build", "assemble the dataset folder from the work folder"),
                      ("build-extra", "write the extra LVK analyses (fetch-extra) into the event folders of a dataset"), ("plots", "draw the per-event plots"),
                      ("validate", "check a dataset folder"), ("publish", "upload the dataset folder to Hugging Face"),
                      ("download", "download a published copy"), ("snapshot", "refresh the committed upstream metadata"),
                      ("manifest", "write the committed manifest from the work folder"),
                      ("compare", "compare a build with a speed-limit checkout"), ("select", "list the selected events")]:
        p = sub.add_parser(name, help=hlp)
        common(p)
        if name == "snapshot":
            p.add_argument("--refresh", action="store_true", help="re-download the snapshot files that exist")
        if name in ("plots", "all"):
            p.add_argument("--force", action="store_true", help="redraw existing plots")
        if name == "validate":
            p.add_argument("--require-plots", action="store_true")
        if name == "publish":
            p.add_argument("--tag", default=None)
            p.add_argument("--public", action="store_true")
            p.add_argument("--revision", "--branch", dest="revision", default=None, help="branch to upload to (default main)")
        if name == "download":
            p.add_argument("--revision", default=None)
        if name == "compare":
            p.add_argument("--reference", required=True, help="a speed-limit checkout")
            p.add_argument("--reference-python", default=None, help="its Python (default <reference>/.venv/bin/python)")
            p.add_argument("--write-reference", action="store_true", help="write data/reference_segments.json")
    a = ap.parse_args(argv)
    if a.nice:
        try:
            os.nice(a.nice)
        except OSError:
            pass
    limit_threads(a.threads)
    S = Settings(work=a.work, out=a.out, events=a.events, classes=a.classes, selections=a.selections, releases=a.releases,
                 max_downloads=a.max_downloads, min_free_gb=a.min_free_gb, threads=a.threads, keep_raw=a.keep_raw, keep_pe=a.keep_pe, repo_id=a.repo_id, draws=a.draws)
    log = Log(S.work / "logs" / f"{a.cmd}.log")
    rc = 0
    if a.cmd == "select":
        from .select import counts, select
        sel = select(events=S.events, classes=S.classes, selections=S.selections, releases=S.releases)
        for e in sel:
            print(e["event"], e["cls"], e["selection"], e["release"], e["run"], e["pe"]["key"])
        print(dict(sorted(counts(sel).items(), key=str)), len(sel))
    elif a.cmd == "snapshot":
        from .snapshot import snapshot
        snapshot(refresh=a.refresh, log=log)
    elif a.cmd == "fetch":
        from .fetch import run
        rc = run(S, log)
    elif a.cmd == "fetch-extra":
        from .fetch import run_extra
        rc = run_extra(S, log)
    elif a.cmd == "build-extra":
        from .extras import run
        rc = run(S, log)
    elif a.cmd == "build":
        from .build import run
        rc = run(S, log)
    elif a.cmd == "plots":
        from .build import finalize
        from .plots import run
        rc = run(S, log, force=a.force)
        finalize(S, log)
    elif a.cmd == "validate":
        from .validate import run
        rc = run(S, log, require_plots=a.require_plots)
    elif a.cmd == "manifest":
        from .fetch import write_manifest
        files = write_manifest(S)
        log(f"manifest: {len(files)} files")
    elif a.cmd == "compare":
        from .compare import run
        run(S, a.reference, a.reference_python, a.write_reference, log)
    elif a.cmd == "publish":
        if not S.repo_id:
            ap.error("publish needs --repo-id <namespace>/<name>")
        from .publish import publish
        publish(S, S.repo_id, tag=a.tag, public=a.public, log=log, revision=a.revision)
    elif a.cmd == "download":
        if not S.repo_id:
            ap.error("download needs --repo-id <namespace>/<name>")
        from .publish import download
        download(S.repo_id, S.out, a.revision, S.threads, log)
    elif a.cmd == "all":
        from .build import finalize, run as build
        from .fetch import run as fetch
        from .plots import run as plots
        from .validate import run as validate
        rc = fetch(S, log)
        if rc:
            log(f"all: fetch had {rc} failures; building what is there")
        rc += build(S, log)
        rc += plots(S, log, force=a.force)
        finalize(S, log)
        rc += validate(S, log, require_plots=True)
    sys.exit(1 if rc else 0)


if __name__ == "__main__":
    main()
