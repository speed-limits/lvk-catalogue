"""Configurations of the NS events followed through a tidal LVK analysis (sources.NS_ANALYSIS, route "tidal").

A port of speed-limit's results/catalogue_ns/make_configs_tidal.py (PI decisions D1, D5, D7 of 2026-11-11), reading
the values it read from the h5 file from <work>/pe/<event>/analysis.json (pe.tidal_inputs) instead:
  GW170817         GWTC-1 IMRPhenomPv2NRT_lowSpin (flag lvk_nrtidal_v1; the LVK fixed the sky at NGC 4993)
  GW190425_081805  discovery (LIGO-P2000026) PhenomDNRT-LS (flag lvk_nrtidal_v1)
  GW191219_163120  GWTC-3 C01:IMRPhenomNSBH:LowSpin
  GW200105_162426  discovery (LIGO-P2100143) C01:PhenomNSBH_low_spin (flag marginal)
  GW200115_042309  GWTC-3 C01:IMRPhenomNSBH:LowSpin (the run's own config copy: flag config_mismatch)
  GW230518_125908  GWTC-4.1 C00:IMRPhenomNSBH:LowSpin
  GW230529_181500  discovery (zenodo 10845779) IMRPhenomNSBH
Prior bounds: the analysis' analytic priors where the release has them, else the extremes of its released prior samples
(rounded outward), else the GWTC-1 / ladder values (GW170817). Strain: glitch-subtracted where released, else the
GWOSC 16 kHz cut. PSD and calibration: the analysis' own (envelope read as bilby, template correction).
"""
import math
import re

import numpy as np

from .calib import envelope_prior
from .sources import NS_ANALYSIS, SEARCH_MC_TIDAL
from .strain import load_cut, segment

ORDER = ["H1", "L1", "V1"]


def num(s, key):
    m = re.search(r"\b" + key + r"=([-0-9.e+]+)", s or "")
    return float(m.group(1)) if m else None


def pdict(s):
    out = {}
    for part in str(s).strip().strip("{}").split(","):
        if ":" in part:
            k, v = part.split(":", 1)
            k = k.strip().strip("'\" ")
            if k in ORDER:
                out[k] = float(v.strip().strip("'\" "))
    return out


def settings_tidal(sel, a):
    """detectors, segment, band, f_ref of the followed analysis (make_configs_tidal.main, first part)"""
    ev = sel["event"]
    notes = []
    if ev == "GW170817":                                           # GWTC-1: samples only
        dets, trig, duration, post, roll = ["H1", "L1", "V1"], 1187008882.43, 128.0, 2.0, 0.4
        fmin = {d: 23.0 for d in dets}
        fmax = {d: 2048.0 for d in dets}
        fref, srate = 23.0, 4096.0
    else:
        T = a["tidal_inputs"]
        cfg, md = T["run_config"], T["md"]
        if "seglen" in (a.get("config_full") or {}) or ev == "GW190425_081805":     # LALInference (GW190425 discovery)
            dets = ["L1", "V1"]
            duration, srate, post, roll = 128.0, 4096.0, 2.0, 0.4
            trig = float(sel["gps"])
            fmin = {d: 20.0 for d in dets}
            fmax = {d: 2048.0 for d in dets}
            fref = 20.0
            notes.append("LALInference analysis: no trigger time, sampling rate or f_high in the released config: GWOSC GPS time, "
                         "4096 Hz, 20-2048 Hz (its seglen 128 s, flow 20 Hz; the segment ends 2 s after the trigger: index pe_segment)")
        else:
            dets = [d for d in ORDER if d in str(md.get("IFOs") or cfg.get("detectors"))]
            duration = float(md.get("duration", cfg.get("duration")))
            srate = float(md.get("sampling_frequency", cfg.get("sampling-frequency")))
            trig = float(cfg["trigger-time"])
            post = float(cfg.get("post-trigger-duration") or 2.0)
            roll = float(cfg["tukey-roll-off"]) if cfg.get("tukey-roll-off") not in (None, "None") else 0.4
            fmin = pdict(cfg["minimum-frequency"]) or {d: float(cfg["minimum-frequency"]) for d in dets}
            mf = cfg.get("maximum-frequency")
            fmax = pdict(mf) or {d: float(mf) for d in dets}
            fref = float(md.get("f_ref") or cfg.get("reference-frequency"))
            if float(md.get("duration", duration)) != float(str(cfg.get("duration")).strip("[]")):
                notes.append(f"duration: meta_data {md.get('duration')}, {T['run_config_section']} {cfg.get('duration')}")
    return dict(dets=dets, trig=trig, duration=duration, post=post, roll=roll, fmin=fmin, fmax=fmax, fref=fref, srate=srate,
                notes=notes, seg_start=trig + post - duration)


def tidal_prior(ev, T):
    if ev == "GW170817":
        return dict(q_min=0.125, chi_max_1=0.05, chi_max_2=0.05, spin_prior="aligned components of isotropic |a| <= chi_max (AlignedSpin)",
                    lambda_1=[0.0, 5000.0], lambda_2=[0.0, 5000.0], d_L=[1.0, 75.0], d_L_prior="PowerLaw", chirp_mass_lvk=[None, None],
                    mass_constraints=None, sky_fixed=[3.44616, -0.408084],
                    source="GWTC-1 (LIGO-P1800370) / GW170817 properties paper: low-spin prior; the ladder's values (rung 11)")
    pri, ps = T["priors"], {k: tuple(v) for k, v in T["prior_sample_bounds"].items()}
    amax = lambda k, kk: num(pri.get(k), "maximum") if k in pri else (math.ceil(max(abs(x) for x in ps[kk]) * 20 - 1e-9) / 20 if kk in ps else None)  # noqa: E731
    lam = lambda k: ([0.0, 0.0] if "DeltaFunction" in pri.get(k, "") else [num(pri[k], "minimum"), num(pri[k], "maximum")]) if k in pri else \
        ([0.0, 0.0] if k in ps and ps[k][1] == 0 else ([0.0, float(math.ceil(ps[k][1] / 100) * 100)] if k in ps else None))  # noqa: E731
    q_min = num(pri.get("mass_ratio"), "minimum") if "mass_ratio" in pri else (math.floor(ps["q"][0] * 1000) / 1000 if "q" in ps else None)
    dl = [num(pri["luminosity_distance"], "minimum"), num(pri["luminosity_distance"], "maximum")] if "luminosity_distance" in pri else \
        ([1.0, math.ceil(ps["d_L"][1])] if "d_L" in ps else None)
    prior = dict(q_min=q_min, chi_max_1=amax("chi_1", "chi_1"), chi_max_2=amax("chi_2", "chi_2"),
                 spin_prior="aligned components of isotropic |a| <= chi_max (AlignedSpin)", lambda_1=lam("lambda_1"), lambda_2=lam("lambda_2"),
                 d_L=dl, d_L_prior=(pri.get("luminosity_distance", "").split("(")[0].split(".")[-1] or None),
                 chirp_mass_lvk=[num(pri.get("chirp_mass"), "minimum"), num(pri.get("chirp_mass"), "maximum")],
                 mass_constraints={k: [num(pri[k], "minimum"), num(pri[k], "maximum")] for k in ("mass_1", "mass_2") if k in pri} or None,
                 sky_fixed=None, source="analytic priors" if pri else "extremes of the released prior samples (rounded outward)")
    if ev == "GW190425_081805" and prior["chi_max_1"] is None:
        prior.update(chi_max_1=0.05, chi_max_2=0.05)
    return prior


def make_config_tidal(sel, a, files_dir, strain):
    """(config, files): as make_config, for the tidal route"""
    ev = sel["event"]
    spec = NS_ANALYSIS[ev]
    S = settings_tidal(sel, a)
    dets, trig, duration, post, roll = S["dets"], S["trig"], S["duration"], S["post"], S["roll"]
    fmin, fmax, fref, srate = S["fmin"], S["fmax"], S["fref"], S["srate"]
    flags, notes, reasons = list(spec["flags"]), list(S["notes"]), []
    T = a.get("tidal_inputs") or {}
    pri = T.get("priors", {})
    prior = tidal_prior(ev, T)
    lnbf = a.get("sampler_ln_bayes_factor") if ev != "GW170817" else None
    cal = {}
    for d in dets:
        keys = [f"recalib_{d}_{x}_{i}" for x in ("amplitude", "phase", "frequency") for i in range(10)]
        env = files_dir / f"calibration_{d}.txt"
        if all(k in pri for k in keys):
            cal[d] = dict(f_nodes=[num(pri[f"recalib_{d}_frequency_{i}"], "peak") for i in range(10)],
                          mu_A=[num(pri[f"recalib_{d}_amplitude_{i}"], "mu") for i in range(10)], sig_A=[num(pri[f"recalib_{d}_amplitude_{i}"], "sigma") for i in range(10)],
                          mu_P=[num(pri[f"recalib_{d}_phase_{i}"], "mu") for i in range(10)], sig_P=[num(pri[f"recalib_{d}_phase_{i}"], "sigma") for i in range(10)],
                          source=f"{a['file']}:{a['analysis']}/priors/analytic")
        elif env.exists():
            p = envelope_prior(np.loadtxt(env), fmin[d], fmax[d], 10, correction="template")
            cal[d] = dict(f_nodes=list(np.geomspace(fmin[d], fmax[d], 10)), **{k: list(map(float, p[k])) for k in ("mu_A", "sig_A", "mu_P", "sig_P")},
                          source=f"calibration/{d}.txt (envelope, read as bilby: template correction)")
        else:
            reasons.append(f"no calibration prior for {d}")
    files = {}
    for d in dets:
        p = files_dir / f"psd_{d}.txt"
        if p.exists():
            files[f"psd/{d}.txt"] = p
        else:
            reasons.append(f"no PSD for {d} in the analysis")
    st = {}
    for d in dets:
        s = strain.get(d)
        if s is None:
            reasons.append(f"no strain for {d}")
            continue
        if s["version"] == "cleaned":
            st[d] = dict(path=f"strain/{d}.npz", sha256=s["npz_sha256"], version="cleaned", channel=s["channel"], kind=s["kind"])
            continue
        x, t0, dt, _ = load_cut(s["npz"])
        seg, _ = segment(x, t0, dt, trig, post, duration)
        n_in = int(np.sum(~np.isfinite(seg)))
        if n_in:
            reasons.append(f"{d}: {n_in} NaN samples inside the analysis segment")
        elif s["nan_samples"]:
            notes.append(f"{d}: {s['nan_samples']} NaN samples in the 16 kHz file's pad, outside the analysis segment")
        st[d] = dict(path=f"strain/{d}.npz", sha256=s["npz_sha256"], version="gwosc", rate=int(s["sample_rate"]), channel=s["channel"], kind=s["kind"])
    if any(v["version"] == "cleaned" for v in st.values()):
        flags.append("glitch_subtracted_strain: " + ", ".join(d for d, v in st.items() if v["version"] == "cleaned"))
    if len(dets) < 2:
        notes.append(f"single-detector analysis ({dets[0]}): the one-detector chart (sky axis on the detector's zenith)")
    cfg = dict(event=ev, catalog=sel["catalog"], run=sel["run"], ns_class=sel["cls"], gps_gwosc=float(sel["gps"]),
               network_snr_gwosc=float(sel["network_snr"]), waveform=spec["waveform"],
               lvk=dict(release=a["release"], file=a["file"], file_sha256=a["file_sha256"], analysis=a["analysis"], nsamples=a["nsamples"],
                        ln_bayes_factor=lnbf, sampling_frequency=srate, posterior="lvk_posterior.parquet", metadata="lvk_metadata.json"),
               detectors=dets, trigger_time=trig, duration=duration, post_trigger_duration=post, tukey_roll_off=roll, f_min=fmin, f_max=fmax,
               f_ref=fref, psd={d: f"psd/{d}.txt" for d in dets}, calibration=cal, prior=prior, strain=st, flags=flags, notes=notes,
               runnable=not reasons, reasons=reasons,
               group=f"{spec['waveform']}_d{len(dets)}_T{duration:g}_f{min(fmin.values()):g}-{max(fmax.values()):g}", strain_rate="16k",
               search_mc=list(SEARCH_MC_TIDAL))
    return cfg, files
