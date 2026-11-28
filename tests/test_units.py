"""Unit tests of the small pieces (no network)."""
import numpy as np
import pytest

from lvk_catalogue import config, select, strain, util
from lvk_catalogue.sources import EXPECTED_CLASSES, EXPECTED_COUNTS, NS_ANALYSIS


def test_selection_counts():
    sel = select.select()
    assert dict(select.counts(sel)) == {**EXPECTED_COUNTS, **EXPECTED_CLASSES}
    assert len(sel) == 283 == len({e["event"] for e in sel})
    assert {e["event"] for e in sel if e["cls"] != "BBH"} == set(NS_ANALYSIS)
    assert [e["event"] for e in sel if e["selection"] == "marginal"] == ["GW200105_162426"]
    assert len(select.select(classes=["BBH"], selections=["confident"])) == 273


def test_pe_name_disambiguates_by_gps():
    names = {"GW190521_030229", "GW190521_074359"}
    assert select.pe_name("GW190521", names, 1242442967.4) == "GW190521_030229"
    assert select.pe_name("GW190521", names, 1242459857.5) == "GW190521_074359"


def test_choose_file_prefers_nocosmo():
    fs = [dict(key="X_cosmo.h5"), dict(key="X_nocosmo.h5")]
    assert select.choose_file(fs)["key"] == "X_nocosmo.h5"


def test_npz_is_deterministic(tmp_path):
    arr = dict(strain=np.arange(10.0), gps_start=np.int64(5), kind="gwosc_16k")
    util.write_npz(tmp_path / "a.npz", arr)
    util.write_npz(tmp_path / "b.npz", arr)
    assert (tmp_path / "a.npz").read_bytes() == (tmp_path / "b.npz").read_bytes()
    z = util.read_npz(tmp_path / "a.npz")
    assert z["kind"] == "gwosc_16k" and z["strain"].dtype == np.float64 and int(z["gps_start"]) == 5


def test_cut_range_whole_seconds_with_pad():
    assert strain.cut_range(1000, 5096, 3000.3, 4.0) == (2992, 3013)
    assert strain.cut_range(1000, 5096, 1002.0, 4.0) == (1000, 1014)          # clipped to the file


@pytest.mark.parametrize("fs", [4096.0, 16384.0])
def test_segment_matches_speedlimit_rule(fs):
    t0, dt = 1000, 1 / fs
    x = np.arange(int(40 * fs), dtype=float)
    seg, t_start = strain.segment(x, t0, dt, trigger_time=1020.123456, post=2.0, duration=8.0)
    assert t_start == t0 + np.floor((1014.123456 - t0) * 4096 + 1e-9) / 4096
    assert len(seg) == 8 * fs and seg[0] == round((t_start - t0) * fs)


def test_nan_runs_cover_whole_run():
    x = np.zeros(100)
    x[10:30] = np.nan
    assert strain.nan_runs(x, 0, 1.0, 25, 50) == [(10.0, 30.0)]
    assert strain.nan_runs(x, 0, 1.0, 40, 50) == []


def test_pick_channel():
    names = ["L1:DCS-CALIB_STRAIN_CLEAN_C01", "L1:DCS-CALIB_STRAIN_CLEAN_C01_BAYESWAVE_S00",
             "L1:DCS-CALIB_STRAIN_CLEAN_C01_BAYESWAVE_S00_glitch"]
    assert strain.pick_channel(names, "L-L1_HOFT_BAYESWAVE_S00-1-4096.gwf") == names[1]


def test_config_parsers():
    assert config.pdict("{ H1:20,L1:20, waveform: 13.33 }") == {"H1": 20.0, "L1": 20.0}
    assert config.plist("['H1', 'L1']") == ["H1", "L1"]
    assert config.plist("H1 L1") == ["H1", "L1"]
    assert config.num("Uniform(minimum=0.05, maximum=1.0)", "minimum") == 0.05
    assert config.parse_dict("{H1:GDS-CALIB_STRAIN, L1:GDS-CALIB_STRAIN}") == {"H1": "GDS-CALIB_STRAIN", "L1": "GDS-CALIB_STRAIN"}


def test_no_machine_specific_strings_in_package():
    """the package must not depend on one HF repo, user or machine"""
    from pathlib import Path
    root = Path(config.__file__).parent
    for p in list(root.rglob("*.py")) + [root.parents[1] / "pyproject.toml"]:
        t = p.read_text()
        for bad in ("/data/jbga2", "alveyjbg", "/home/"):
            assert bad not in t, (p, bad)
