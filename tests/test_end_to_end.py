"""One event from download to finished event folder (GW150914; ~0.7 GB download, a few minutes).

    uv run pytest -m network tests/test_end_to_end.py
"""
import json

import numpy as np
import pytest

from lvk_catalogue import build, fetch, plots, validate
from lvk_catalogue.util import Settings, load

EV = "GW150914_095045"


@pytest.mark.network
def test_gw150914_end_to_end(tmp_path):
    S = Settings(work=tmp_path / "work", out=tmp_path / "dataset", events=[EV], max_downloads=2, min_free_gb=5, threads=2)
    assert fetch.run(S) == 0
    assert build.run(S) == 0
    assert plots.run(S) == 0
    build.finalize(S)
    assert validate.run(S, require_plots=True) == 0
    E = S.out / "events" / EV
    rec = json.loads((E / "event.json").read_text())
    md = json.loads((E / "lvk_metadata.json").read_text())
    assert rec["detectors_lvk"] == rec["detectors_with_strain"] == ["H1", "L1"]
    assert rec["analysis_segment"]["duration"] == 4.0 and rec["lvk"]["analysis"] == "C01:IMRPhenomXPHM"
    assert md["settings"]["f_max"] == {"H1": 896.0, "L1": 896.0} and md["settings"]["f_ref"] == 20.0
    for d in rec["detectors_lvk"]:
        z = np.load(E / "strain" / f"{d}.npz")
        assert str(z["kind"]) == "gwosc_16k" and float(z["sample_rate"]) == 16384.0
    for p in ("lvk_posterior.parquet", "lvk_metadata.json", "psd/H1.txt", "calibration/H1.txt", "plots/posterior.png"):
        assert (E / p).exists(), p
    # the segment equals the reference recorded from speed-limit (validate checks it; make sure it was listed)
    rep = load(S.work / "validate.json")
    assert rep["events"][EV]["segment_reference"] == ["H1", "L1"]
