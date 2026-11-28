"""The per-event analysis configuration, taken from the LVK's own XPHM analysis of the event.

A port of speed-limit's results/catalogue/make_configs.py (run there as `make_configs.py --strain-rate 16k`). The
logic is unchanged; what changed is only where the inputs come from (this package's work folder instead of
speed-limit's data/catalogue/) and that file paths are written relative to the event folder. From the analysis:

  detectors        the detectors the analysis used (config detectors / ifos), in the order H1, L1, V1
  segment          duration, post-trigger duration (bilby default 2 s) and trigger time (config trigger-time; the
                   LALInference analyses of 6 GWTC-2.1 events have no trigger time in their config: GWOSC's GPS time)
  band             minimum / maximum frequency per detector (config; LALInference flow / fhigh); the sampling rate
  f_ref            reference frequency (config reference-frequency, else meta_data f_ref)
  window           Tukey roll-off in seconds (config tukey-roll-off; bilby default 0.4 s; LALInference 0.4 s)
  PSD              the analysis' own PSD per detector
  calibration      the analysis' own calibration prior per detector: the 10 spline nodes and the Gaussian mean / sigma
                   of amplitude and phase at each (h5 priors/analytic recalib_*; where absent, the LVK envelope read as
                   bilby does, calib.envelope_prior(..., correction="template"))
  prior            the analysis' mass-ratio lower bound, spin magnitude bound and luminosity-distance bounds
  strain           per detector (strain.py): glitch-subtracted where the LVK released it, GWOSC 16 kHz otherwise,
                   GWOSC 4 kHz where GWOSC has no 16 kHz file (flag v1_4k_fallback / 4k_fallback:<det>)

Two data-gap rules (speed-limit PI decisions 2026-11-10), each flagged in the config:
  PSD-source fallback   a detector without a PSD in the analysis' release takes it from the GWTC-1 PSD release of the
                        same event (LIGO-P1900011), if that covers the band: flag psd_from_gwtc1
  detector drop         a detector whose strain has a gap (NaN, GWOSC data quality) inside the analysis segment is
                        dropped when at least two detectors remain: flag <det>_dropped_gwosc_gap
`runnable` / `reasons` / `group` say whether speed-limit's pipeline can run the configuration as is.
"""
import ast
import re

import numpy as np

from .calib import envelope_prior
from .sources import O4B_GLITCH
from .strain import load_cut

NYQ_MARGIN = 0.875                           # bilby's band edge for a resampled analysis: f_max <= 0.875 f_s / 2
STRAIN_RATE = 4096.0                         # speed-limit's base rate (the 16 kHz file is used above its band)
ORDER = ["H1", "L1", "V1"]


def norm(cfg):
    return {k.replace("_", "-"): v for k, v in cfg.items()}


def pdict(s):
    """bilby / LALInference per-detector dict strings: "{ H1:20,L1:20, waveform: 13.33 }" -> {det: float}"""
    if s in (None, "None", ""):
        return None
    out = {}
    for part in str(s).strip().strip("{}").split(","):
        if ":" not in part:
            continue
        k, v = part.split(":", 1)
        k = k.strip().strip("'\" ")
        if k in ORDER:
            out[k] = float(v.strip().strip("'\" "))
    return out


def plist(s):
    if s in (None, "None", ""):
        return None
    s = str(s).replace('"', "")
    v = ast.literal_eval(s) if s.strip().startswith("[") else s.split()
    return [str(x).strip("'\" ") for x in v]


def num(s, key):
    m = re.search(key + r"=([-0-9.e+]+)", s)
    return float(m.group(1)) if m else None


def parse_dict(sv):
    """'{ H1:chan , L1:chan }' -> dict (speed-limit plan_strain.parse_dict)"""
    if sv is None or str(sv) in ("None", ""):
        return {}
    out = {}
    for part in re.split(r"[,\n]", str(sv).strip().strip("{}")):
        if ":" in part:
            k, v = part.split(":", 1)
            out[k.strip().strip("'\"")] = v.strip().strip("'\"")
    return out


def pe_channels(analyses):
    """detector -> the channels the published PE configs of the event read (speed-limit plan_strain)"""
    chans = {}
    for r in analyses:
        c = r.get("config") or {}
        for key in ("channel-dict", "channel_dict", "channels"):
            if key in c and str(c[key]) not in ("None", ""):
                for ifo, ch in parse_dict(c[key]).items():
                    chans.setdefault(ifo, set()).add(ch.split(":", 1)[-1])
                break
    return {k: sorted(v) for k, v in chans.items()}


def chnorm(ch):
    return str(ch).strip().strip("'\"").split(":", 1)[-1]


def settings(a, gps):
    """the analysis' detectors, segment and band (the first part of make_configs.main)"""
    c = norm(a.get("config_full") or a["config"])
    notes = []
    lalinf = "seglen" in c
    dets = plist(c.get("detectors")) or plist(c.get("ifos"))
    dets = [d for d in ORDER if d in set(dets)]
    if lalinf:
        duration, srate = float(c["seglen"]), float(c["srate"])
        fmin, fmax = pdict(c["flow"]), pdict(c["fhigh"])
        post, roll = 2.0, 0.4
        trig = float(gps)
        notes.append("LALInference analysis: no trigger time in its config, GWOSC's GPS time used; Tukey roll-off 0.4 s")
    else:
        duration, srate = float(c["duration"]), float(c["sampling-frequency"])
        fmin, fmax = pdict(c.get("minimum-frequency")), pdict(c.get("maximum-frequency"))
        if fmin is None:                                               # GW231123_135430: a config without the band
            fmin = {d: float(a["md_f_low"]) for d in dets}
            notes.append("config without minimum / maximum frequency, reference frequency and roll-off: meta_data f_low, "
                         "f_max = 0.875 f_s / 2 (= meta_data f_final), f_ref from meta_data, roll-off 0.4 s (bilby default) assumed")
        post = float(c.get("post-trigger-duration") or 2.0)
        roll = float(c["tukey-roll-off"]) if c.get("tukey-roll-off") not in (None, "None") else 0.4
        trig = float(c["trigger-time"])
    fmin = {d: fmin[d] for d in dets}
    fmax = {d: (fmax or {}).get(d, NYQ_MARGIN * srate / 2) for d in dets}
    return dict(c=c, dets=dets, duration=duration, srate=srate, fmin=fmin, fmax=fmax, post=post, roll=roll, trig=trig,
                notes=notes, seg_start=trig + post - duration)


def make_config(ev, sel, a, pri, files_dir, strain, channel_mismatch, gwtc1_dir=None):
    """the configuration of one event, as speed-limit's make_configs.py --strain-rate 16k writes it.

    sel: the selection entry (catalog, run, gps, network_snr); a: the chosen analysis' record (pe.inspect);
    pri: its analytic priors; files_dir: its extracted PSD / calibration files; strain: det -> strain record
    (strain.fetch_cut) with 'npz' (path) and 'version' / 'channel_matches_pe'; gwtc1_dir: GWTC-1 PSDs (fallback).
    Returns (config, files) where files maps the config's dataset paths to the source files to copy."""
    S = settings(a, sel["gps"])
    c, dets, duration, srate, fmin, fmax = S["c"], S["dets"], S["duration"], S["srate"], S["fmin"], S["fmax"]
    post, roll, trig, notes = S["post"], S["roll"], S["trig"], list(S["notes"])
    reasons = []
    fref = float(c["reference-frequency"]) if c.get("reference-frequency") not in (None, "None") else float(a["md_f_ref"])
    wfa = c.get("waveform-arguments-dict")
    prec = re.search(r"PhenomXPrecVersion['\"]?\s*:\s*(\d+)", str(wfa)) if wfa else None
    prec = int(prec.group(1)) if prec else None
    nsamp = a["nsamples"]
    g = lambda k, key: num(pri[k], key) if k in pri else None  # noqa: E731
    prior = dict(q_min=g("mass_ratio", "minimum"), a_max=g("a_1", "maximum"), d_L=(g("luminosity_distance", "minimum"), g("luminosity_distance", "maximum")),
                 d_L_prior=(pri.get("luminosity_distance", "").split("(")[0].split(".")[-1] or None),
                 d_L_cosmology=(re.search(r"cosmology='([^']+)'", pri.get("luminosity_distance", "")) or [None, None])[1],
                 chirp_mass_lvk=(g("chirp_mass", "minimum"), g("chirp_mass", "maximum")), chirp_mass_prior=pri.get("chirp_mass", "").split("(")[0].split(".")[-1] or None,
                 mass_ratio_prior=pri.get("mass_ratio", "").split("(")[0].split(".")[-1] or None,
                 time_prior=next((k for k in pri if k.endswith("_time")), None))
    if prior["q_min"] is None:                                         # LALInference analyses: no analytic priors in the file
        prior.update(q_min=0.05, a_max=0.99, d_L=(10.0, 10000.0), d_L_prior="PowerLaw", note="no analytic priors in the file "
                     "(LALInference): q_min 0.05, a_max 0.99, d_L 10-10000 Mpc uniform in volume assumed (GWTC-2.1 defaults)")
        notes.append("LVK prior bounds not in the release file")
    cal = {}
    for d in dets:
        keys = [f"recalib_{d}_{x}_{i}" for x in ("amplitude", "phase", "frequency") for i in range(10)]
        envp = files_dir / f"calibration_{d}.txt"
        env = np.loadtxt(envp) if envp.exists() else None
        if all(k in pri for k in keys):
            cal[d] = dict(f_nodes=[num(pri[f"recalib_{d}_frequency_{i}"], "peak") for i in range(10)],
                          mu_A=[num(pri[f"recalib_{d}_amplitude_{i}"], "mu") for i in range(10)], sig_A=[num(pri[f"recalib_{d}_amplitude_{i}"], "sigma") for i in range(10)],
                          mu_P=[num(pri[f"recalib_{d}_phase_{i}"], "mu") for i in range(10)], sig_P=[num(pri[f"recalib_{d}_phase_{i}"], "sigma") for i in range(10)],
                          source=f"{a['file']}:{a['analysis']}/priors/analytic")
        elif env is not None:
            p = envelope_prior(env, fmin[d], fmax[d], 10, correction="template")
            cal[d] = dict(f_nodes=list(np.geomspace(fmin[d], fmax[d], 10)), **{k: list(map(float, p[k])) for k in ("mu_A", "sig_A", "mu_P", "sig_P")},
                          source=f"calibration/{d}.txt (envelope, read as bilby: template correction)")
        else:
            reasons.append(f"no calibration prior for {d}")
    if len(dets) < 2:
        notes.append(f"single-detector analysis ({dets[0]}): sky basis on {dets[0]}'s zenith, one-detector engine builds")
    if len(set(fmax.values())) > 1:
        reasons.append("per-detector f_max (" + ", ".join(f"{d} {fmin[d]:g}-{fmax[d]:g} Hz" for d in dets) + "): not supported")
    for d in dets:
        if d in cal and not np.allclose(cal[d]["f_nodes"], np.geomspace(fmin[d], fmax[d], 10), rtol=1e-6):
            reasons.append(f"{d} calibration nodes not log-spaced over the band")
    st, flags = {}, []
    for d in dets:
        s = strain.get(d)
        if s is None or s.get("kind") is None:
            reasons.append(f"no strain for {d}")
            continue
        st[d] = dict(path=f"strain/{d}.npz", sha256=s["npz_sha256"], version=s["version"], channel=s["channel"],
                     channel_matches_pe=s.get("channel_matches_pe"), kind=s["kind"])
        if s["kind"] == "gwosc_16k":
            st[d]["rate"] = 16384
        elif s["kind"] == "gwosc_4k":                                 # GWOSC has no 16 kHz file for the detector
            st[d]["rate"] = 4096
            flags.append("v1_4k_fallback: no GWOSC 16 kHz V1 file; V1 from the 4 kHz file" if d == "V1" else
                         f"4k_fallback:{d}: no GWOSC 16 kHz {d} file; {d} from the 4 kHz file")
        rate_ = float(s["sample_rate"])
        if fmax[d] > NYQ_MARGIN * rate_ / 2:
            reasons.append(f"f_max {max(fmax.values()):g} Hz (sampled at {srate:g} Hz) is above the band of the {rate_ / 1024:g} kHz strain we hold for {d}")
    psd = {d: (files_dir / f"psd_{d}.txt") for d in dets}
    for d in dets:
        if not psd[d].exists():
            fb = gwtc1_dir / f"psd_{d}.txt" if gwtc1_dir else None
            fb_f = np.loadtxt(fb)[:, 0] if fb is not None and fb.exists() else None
            if fb_f is not None and fb_f[0] <= fmin[d] and fmax[d] <= fb_f[-1]:
                psd[d] = fb
                flags.append(f"psd_from_gwtc1: the {a['release']} release has no {d} PSD for this analysis; {d}'s PSD is the GWTC-1 analysis' "
                             f"(LIGO-P1900011, GWTC1_{ev.split('_')[0]}_PSDs.dat), not {a['release']}'s")
            else:
                reasons.append(f"the LVK release has no PSD for {d} in this analysis")
    if not reasons:
        start = trig + post - duration
        gaps = {}
        for d, s_ in st.items():
            x_, t0_, dt_, _ = load_cut(strain[d]["npz"])
            i0_ = int(np.floor((start - t0_) / dt_))
            seg_ = x_[max(i0_, 0):i0_ + int(round(duration / dt_)) + 1]
            if not np.all(np.isfinite(seg_)):
                bad = np.flatnonzero(~np.isfinite(seg_))
                ta, tb = t0_ + (max(i0_, 0) + bad[0]) * dt_, t0_ + (max(i0_, 0) + bad[-1] + 1) * dt_
                runs = [r for r in strain[d]["nan_runs"] if r[0] < tb and r[1] > ta]     # the whole NaN runs in the source file
                ga, gb = min(r[0] for r in runs), max(r[1] for r in runs)
                gaps[d] = (ga, gb, len(bad) * dt_, bad.size == np.ptp(bad) + 1)
        if len(dets) - len(gaps) >= 2:                                  # detector drop
            for d, (ga, gb, gin, contig) in gaps.items():
                flags.append(f"{d.lower()}_dropped_gwosc_gap: {d} dropped (the LVK analysed it); its GWOSC strain is NaN (data quality) over GPS "
                             f"{ga:.1f}-{gb:.1f} ({gb - ga:g} s{'' if contig else ', not contiguous in the segment'}), which covers {gin:.2f} s of the "
                             f"analysis segment {start:.1f}-{start + duration:.1f} (gap end = trigger time {trig:.1f} {gb - trig:+.1f} s); run with {', '.join(d_ for d_ in dets if d_ not in gaps)}")
            dets = [d_ for d_ in dets if d_ not in gaps]
            fmin, fmax, cal, st, psd = ({d_: v[d_] for d_ in dets if d_ in v} for v in (fmin, fmax, cal, st, psd))
        else:
            for d in gaps:
                reasons.append(f"{d} strain has a gap (NaN, GWOSC data quality) inside the analysis segment")
    if ev in O4B_GLITCH:
        flags.append("o4b_glitch_subtraction_not_public: LVK analysed BayesWave glitch-subtracted data (" + channel_mismatch + "); we run the GWOSC strain")
    elif channel_mismatch:
        flags.append("channel_mismatch: " + channel_mismatch)
    if prec == 320 or "SpinTaylor" in a["analysis"]:
        flags.append("lvk_precession_spintaylor: the LVK's XPHM uses SpinTaylor precession (PhenomXPrecVersion 320); ours is MSA (223)")
    if any(s_["version"] == "cleaned" for s_ in st.values()):
        flags.append("glitch_subtracted_strain: " + ", ".join(d for d, s_ in st.items() if s_["version"] == "cleaned"))
    if len(set(fmin.values())) > 1:
        flags.append("per_detector_band: " + ", ".join(f"{d} {fmin[d]:g}-{fmax[d]:g} Hz" for d in dets)
                     + "; each detector analysed over its own band, its calibration spline over its own band")
    group = f"d{len(dets)}_T{duration:g}_f{min(fmin.values()):g}-{max(fmax.values()):g}" + ("_pd" if len(set(fmin.values())) > 1 else "")
    cfg = dict(event=ev, catalog=sel["catalog"], run=sel["run"], gps_gwosc=float(sel["gps"]),
               network_snr_gwosc=float(sel["network_snr"]) if sel["network_snr"] is not None else float("nan"),
               lvk=dict(release=a["release"], file=a["file"], file_sha256=a["file_sha256"], analysis=a["analysis"], nsamples=nsamp,
                        ln_bayes_factor=a.get("sampler_ln_bayes_factor"), ln_evidence=a.get("sampler_ln_evidence"),
                        ln_evidence_error=a.get("sampler_ln_evidence_error"), pe_algorithm=a.get("sampler_pe_algorithm"),
                        precession_version=prec, waveform_arguments=str(wfa) if wfa else None, time_reference=c.get("time-reference"),
                        sampling_frequency=srate, phase_marginalization=c.get("phase-marginalization"), distance_marginalization=c.get("distance-marginalization"),
                        posterior="lvk_posterior.parquet", metadata="lvk_metadata.json"),
               detectors=dets, trigger_time=trig, duration=duration, post_trigger_duration=post, tukey_roll_off=roll, f_min=fmin, f_max=fmax,
               f_ref=fref, psd={d: f"psd/{d}.txt" for d in dets}, calibration=cal, prior=prior,
               strain=st, flags=flags, notes=notes, runnable=not reasons, reasons=reasons, group=group, strain_rate="16k")
    return cfg, {f"psd/{d}.txt": psd[d] for d in dets}
