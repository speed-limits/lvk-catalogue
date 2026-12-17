"""Small helpers: hashing, deterministic file writers, logging, disk guard, settings."""
import hashlib
import io
import json
import os
import shutil
import time
import zipfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"          # committed package data: snapshot/, manifest.json
SNAPSHOT = DATA / "snapshot"
MANIFEST = DATA / "manifest.json"
STYLE = Path(__file__).resolve().parent / "style"
ZIP_DATE = (1980, 1, 1, 0, 0, 0)                          # fixed timestamp: npz files are bit-reproducible


@dataclass
class Settings:
    """Where things go and how hard the machine is used. Every field has a CLI option (cli.py)."""
    work: Path = field(default_factory=lambda: Path(os.environ.get("LVK_CATALOGUE_WORK", "work")))
    out: Path = field(default_factory=lambda: Path(os.environ.get("LVK_CATALOGUE_OUT", "dataset")))
    events: list = field(default_factory=list)
    classes: list = field(default_factory=list)
    selections: list = field(default_factory=list)
    releases: list = field(default_factory=list)
    max_downloads: int = 3
    min_free_gb: float = 20.0
    threads: int = 4
    keep_raw: bool = False
    keep_pe: bool = False
    reference: Path | None = None
    repo_id: str | None = None
    draws: int = 200

    def __post_init__(self):
        self.work, self.out = Path(self.work).resolve(), Path(self.out).resolve()


def file_hashes(path, algos=("sha256", "md5")):
    hs = {a: hashlib.new(a) for a in algos}
    with open(path, "rb") as f:
        while b := f.read(1 << 22):
            for h in hs.values():
                h.update(b)
    return {a: h.hexdigest() for a, h in hs.items()}


def sha256(path):
    return file_hashes(path, ("sha256",))["sha256"]


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def dump(obj, path, indent=1):
    """write JSON atomically"""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(obj, indent=indent) + "\n")
    tmp.replace(path)


def load(path):
    return json.loads(Path(path).read_text())


def write_bytes(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_bytes(data)
    tmp.replace(path)


def savetxt_bytes(arr, header, fmt="%.10e"):
    """the text format of speed-limit's extracted PSD / calibration files (np.savetxt, %.10e)"""
    buf = io.StringIO()
    np.savetxt(buf, arr, fmt=fmt, header=header)
    return buf.getvalue().encode()


def text_rows(path):
    """the data rows of a text file (comment lines dropped): for comparing files that differ only in their header"""
    return b"".join(l for l in Path(path).read_bytes().splitlines(keepends=True) if not l.startswith(b"#"))


def write_npz(path, arrays):
    """np.savez with a fixed zip timestamp and member order, so the same arrays give the same bytes.
    Strings are stored as numpy unicode scalars (no pickle needed to load)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_STORED) as z:
        for k in sorted(arrays):
            v = arrays[k]
            a = np.asarray(v) if not isinstance(v, str) else np.array(v, dtype=f"<U{max(len(v), 1)}")
            assert a.dtype != object, k
            info = zipfile.ZipInfo(k + ".npy", date_time=ZIP_DATE)
            info.external_attr = 0o644 << 16
            buf = io.BytesIO()
            np.lib.format.write_array(buf, a, allow_pickle=False)
            z.writestr(info, buf.getvalue())
    tmp.replace(path)


def read_npz(path):
    with np.load(path, allow_pickle=False) as z:
        return {k: (z[k].item() if z[k].ndim == 0 and z[k].dtype.kind in "U" else z[k]) for k in z.files}


def free_bytes(path):
    p = Path(path)
    while not p.exists():
        p = p.parent
    return shutil.disk_usage(p).free


class DiskFloor(RuntimeError):
    pass


def check_disk(path, need_bytes, min_free_gb):
    free = free_bytes(path)
    if free - need_bytes < min_free_gb * 1e9:
        raise DiskFloor(f"disk floor: {free / 1e9:.1f} GB free, need {need_bytes / 1e9:.1f} GB + {min_free_gb:g} GB floor")


class Log:
    def __init__(self, path):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)

    def __call__(self, msg):
        line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} {msg}"
        print(line, flush=True)
        with open(self.path, "a") as f:
            f.write(line + "\n")


def limit_threads(n):
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_MAX_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[k] = str(n)
