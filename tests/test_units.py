"""Unit tests of the small pieces (no network)."""
import numpy as np
import pytest

from lvk_catalogue import event, lvk, select, strain, util
from lvk_catalogue.sources import EXPECTED_CLASSES, EXPECTED_COUNTS, NS_ANALYSIS


def test_selection_counts():
    sel = select.select()
    assert dict(select.counts(sel)) == {**EXPECTED_COUNTS, **EXPECTED_CLASSES}
    assert len(sel) == 351 == len({e["event"] for e in sel})
    assert {e["event"] for e in sel if e["cls"] != "BBH"} == set(NS_ANALYSIS)
    assert [e["event"] for e in sel if e["selection"] == "marginal"] == ["GW200105_162426"]
    assert len(select.select(classes=["BBH"], selections=["confident"])) == 340
    assert len(select.select(releases=["GWTC-6.0"])) == 68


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


def test_glitch_subtracted_frame_of_another_event():
    """GW250725_040944 lies in the L1 frame released for GW250725_042050; the LVK read the unsubtracted channel for it"""
    gps = {e["event"]: e["gps"] for e in select.select(events=["GW250725_040944", "GW250725_042050"])}
    plan = lambda ev, ch: strain.plan_detector(ev, gps[ev], "L1", gps[ev] - 14, 16.0, lvk_channels=ch)["kind"]  # noqa: E731
    assert plan("GW250725_040944", ["GDS-CALIB_STRAIN_CLEAN_AR"]) == "gwosc_16k"
    assert plan("GW250725_042050", ["GDS-CALIB_STRAIN_CLEAN_BAYESWAVE_S00"]) == "lvk_glitch_subtracted"


def test_pick_channel():
    names = ["L1:DCS-CALIB_STRAIN_CLEAN_C01", "L1:DCS-CALIB_STRAIN_CLEAN_C01_BAYESWAVE_S00",
             "L1:DCS-CALIB_STRAIN_CLEAN_C01_BAYESWAVE_S00_glitch"]
    assert strain.pick_channel(names, "L-L1_HOFT_BAYESWAVE_S00-1-4096.gwf") == names[1]


def test_lvk_parsers():
    assert lvk.pdict("{ H1:20,L1:20, waveform: 13.33 }") == {"H1": 20.0, "L1": 20.0}
    assert lvk.plist("['H1', 'L1']") == ["H1", "L1"]
    assert lvk.plist("H1 L1") == ["H1", "L1"]
    assert lvk.num("Uniform(minimum=0.05, maximum=1.0)", "minimum") == 0.05
    assert lvk.parse_dict("{H1:GDS-CALIB_STRAIN, L1:GDS-CALIB_STRAIN}") == {"H1": "GDS-CALIB_STRAIN", "L1": "GDS-CALIB_STRAIN"}


def test_no_machine_specific_strings_in_package():
    """the package must not depend on one HF repo, user or machine"""
    from pathlib import Path
    root = Path(lvk.__file__).parent
    for p in list(root.rglob("*.py")) + [root.parents[1] / "pyproject.toml"]:
        t = p.read_text()
        for bad in ("/data/jbga2", "alveyjbg", "/home/"):
            assert bad not in t, (p, bad)


def test_config_discrepancies():
    meta = dict(config={"duration": "128", "sampling_frequency": "4096"},
                meta_data=dict(meta_data=dict(duration=64.0), other=dict(config_file={"duration": "64", "sampling-frequency": "4096"})))
    d = lvk.config_discrepancies(meta)
    assert [x["field"] for x in d] == ["duration"] and d[0]["meta_data/meta_data"] == 64.0


def test_dataset_holds_no_analysis_choices():
    """the event output carries no fields of an analysis of ours (waveform, group, runnable, priors bounds, search ranges)"""
    import inspect
    src = inspect.getsource(event) + inspect.getsource(lvk)
    for word in ("runnable", "search_mc", "group=", "waveform=", "q_min", "chi_max"):
        assert word not in src, word
    assert set(event.NOTE_CODES) >= {"nan_in_segment", "lvk_config_discrepancy"}


def test_unbroken_strain():
    from lvk_catalogue.plots import unbroken
    x = np.arange(16.0)
    y, t0 = unbroken(x, 100.0, 0.5, 104.0)
    assert t0 == 100.0 and np.array_equal(y, x)
    x[:3] = x[12:] = np.nan                      # gaps in the padding on both sides
    y, t0 = unbroken(x, 100.0, 0.5, 104.0)
    assert t0 == 101.5 and np.array_equal(y, np.arange(3.0, 12.0))


def test_extra_settings():
    from lvk_catalogue import extras
    sel = {"event": "GW250204_055259", "gps": 1422683597.0}
    dingo = {"analysis": "C00:SEOBNRv5PHM:DINGO", "md_IFOs": "H1 L1", "md_delta_f": 0.125, "md_f_ref": 20.0,
             "config": {"detectors": "['H1', 'L1']", "sampling-frequency": "4096", "trigger-time": "1422683597.0",
                        "minimum-frequency": "{H1:20, L1:20}", "maximum-frequency": "{H1:896, L1:896}",
                        "importance-sampling-updates": "{maximum_frequency: {H1: 1792,L1: 1792},}"}}
    S = extras.settings(sel, dingo)
    assert S["duration"] == 8.0 and S["f_max"] == {"H1": 1792.0, "L1": 1792.0} and len(S["assumed"]) == 2
    one = {"analysis": "SEOBNRv5PHM_highSpin", "md_IFOs": "L1",
           "config": {"detectors": "['L1']", "duration": "128.0", "sampling-frequency": "4096.0",
                      "trigger-time": "1369419318.75", "minimum-frequency": "20", "maximum-frequency": "1792.0",
                      "reference-frequency": "20.0"}}
    S = extras.settings({"event": "GW230529_181500", "gps": 1369419318.75}, one)
    assert S["detectors"] == ["L1"] and S["f_min"] == {"L1": 20.0} and S["f_max"] == {"L1": 1792.0}
    assert extras.label_folder("C00:SEOBNRv5PHM:RIFT") == "C00_SEOBNRv5PHM_RIFT"
