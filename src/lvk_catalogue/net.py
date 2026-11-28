"""Polite, resumable, verified downloads (ported from speed-limit's tools/catalogue/download.py).

- resumable: a partial file is kept as <dest>.part and continued with an HTTP Range request;
- verified: the size (where known), the published md5 (Zenodo) and the expected sha256 (from the committed manifest,
  where a previous build recorded it) must match, else the partial file is discarded and re-fetched;
- polite: one stream per call; the caller limits concurrency (--max-downloads); retries back off exponentially;
- safe: a download is not started if it would leave less than --min-free-gb free.
"""
import json
import time
import urllib.request

import requests

from .sources import USER_AGENT
from .util import check_disk, file_hashes

CHUNK = 1 << 22


class ChecksumMismatch(IOError):
    pass


def get_json(url, tries=6, timeout=120):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.load(r)
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(5 + 10 * k)


def head_size(url, tries=5):
    for k in range(tries):
        try:
            r = requests.head(url, headers={"User-Agent": USER_AGENT}, allow_redirects=True, timeout=60)
            r.raise_for_status()
            return int(r.headers["Content-Length"])
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(5 * 2 ** k)


def fetch(url, dest, size=None, md5=None, sha256=None, min_free_gb=0.0, tries=8):
    """download url to dest; returns dict(bytes, sha256, md5, seconds, retries). Raises after `tries` attempts."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    t0 = time.time()
    if dest.exists():                     # a kept file (--keep-raw / --keep-pe) is only ever renamed from .part after verification
        h = file_hashes(dest)
        if (not size or dest.stat().st_size == size) and (not md5 or h["md5"] == md5) and (not sha256 or h["sha256"] == sha256):
            return dict(bytes=dest.stat().st_size, **h, seconds=round(time.time() - t0, 1), retries=0, reused=True)
        dest.unlink()
    check_disk(dest.parent, (size or 0) - (part.stat().st_size if part.exists() else 0), min_free_gb)
    last = None
    for k in range(tries):
        try:
            have = part.stat().st_size if part.exists() else 0
            if size and have > size:
                part.unlink()
                have = 0
            headers = {"User-Agent": USER_AGENT}
            if have and (not size or have < size):
                headers["Range"] = f"bytes={have}-"
            if not (size and have == size):
                with requests.get(url, headers=headers, stream=True, timeout=(30, 300), allow_redirects=True) as r:
                    if r.status_code != 416:          # 416: already complete
                        r.raise_for_status()
                        mode = "ab" if (have and r.status_code == 206) else "wb"
                        with open(part, mode) as f:
                            for b in r.iter_content(CHUNK):
                                f.write(b)
            got = part.stat().st_size
            if size and got != size:
                raise IOError(f"size {got} != {size}")
            h = file_hashes(part)
            if md5 and h["md5"] != md5:
                part.unlink()
                raise ChecksumMismatch(f"md5 {h['md5']} != published {md5} (discarded)")
            if sha256 and h["sha256"] != sha256:
                part.unlink()
                raise ChecksumMismatch(f"sha256 {h['sha256']} != manifest {sha256} (discarded)")
            part.replace(dest)
            return dict(bytes=got, **h, seconds=round(time.time() - t0, 1), retries=k)
        except Exception as e:  # noqa: BLE001
            last = f"{type(e).__name__}: {e}"
            if k < tries - 1:
                time.sleep(min(300, 10 * 2 ** k))
    raise RuntimeError(f"{url}: giving up after {tries} tries: {last}")
