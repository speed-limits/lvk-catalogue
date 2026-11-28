"""The LVK analysis' settings, read from its release file (facts about what the LVK did; no choices of ours).

Read by the fetch stage (the segment to cut) and the build stage (lvk_metadata.json "settings"). The reading rules
are speed-limit's (results/catalogue/make_configs.py for analyses chosen by the default rule,
results/catalogue_ns/make_configs_tidal.py for the NS analyses named in sources.NS_ANALYSIS), so the segments are the
same as there:
  - bilby analyses: the release's config (config_file/config: detectors, duration, sampling-frequency,
    minimum/maximum-frequency, trigger-time, post-trigger-duration, tukey-roll-off, reference-frequency); for the
    analyses named in sources.NS_ANALYSIS, the run's own config copy (meta_data/other/config_file) and meta_data,
    which is what the run used where the two copies disagree (GW200115_042309);
  - LALInference analyses (config with seglen / srate / flow / fhigh): GWOSC's GPS time as trigger time (the config has
    none), post-trigger duration 2 s and Tukey roll-off 0.4 s (LALInference's defaults);
  - where the release lacks a value, what is assumed is listed in `assumed` (GW170817 GWTC-1: samples only; GW190425's
    discovery analysis: no trigger time, sampling rate or f_high; GW231123_135430: no band, f_ref or roll-off).
Where the release's config copies disagree with each other, `discrepancies` lists what each says.
"""
import ast
import re

ORDER = ["H1", "L1", "V1"]
NYQ_MARGIN = 0.875                       # bilby's band edge: f_max = 0.875 f_s / 2 (what bilby used where the config has none)
SEGMENT_KEYS = ["detectors", "duration", "sampling-frequency", "minimum-frequency", "maximum-frequency", "trigger-time",
                "post-trigger-duration", "tukey-roll-off", "reference-frequency"]
CLEAN_CHAN = re.compile(r"BAYESWAVE|T1700406|P1800169|glitch|DEGLITCH|GATED|SUB_GLITCH", re.I)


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
    m = re.search(r"\b" + key + r"=([-0-9.e+]+)", s or "")
    return float(m.group(1)) if m else None


def parse_dict(sv):
    """'{ H1:chan , L1:chan }' -> dict"""
    if sv is None or str(sv) in ("None", ""):
        return {}
    out = {}
    for part in re.split(r"[,\n]", str(sv).strip().strip("{}")):
        if ":" in part:
            k, v = part.split(":", 1)
            out[k.strip().strip("'\"")] = v.strip().strip("'\"")
    return out


def pe_channels(analyses):
    """detector -> the channels the event's published PE configs read"""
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


def analysis_settings(sel, a):
    """the LVK analysis' detectors, segment and band, with where each came from"""
    ev = sel["event"]
    assumed = []
    if ev == "GW170817":                                           # GWTC-1: samples only
        dets, trig, duration, post, roll = ["H1", "L1", "V1"], 1187008882.43, 128.0, 2.0, 0.4
        fmin, fmax = {d: 23.0 for d in dets}, {d: 2048.0 for d in dets}
        fref, srate = 23.0, 4096.0
        source = "not in the release (GWTC-1 published samples only)"
        assumed.append("GWTC-1 GW170817 (LIGO-P1800370) has no config: the GWTC-1 paper's analysis is taken: H1, L1, V1; 128 s ending "
                       "2 s after 1187008882.43; 23-2048 Hz; 4096 Hz; f_ref 23 Hz and Tukey roll-off 0.4 s assumed")
    elif "tidal_inputs" in a:                                      # sources.NS_ANALYSIS: the run's own config copy
        T = a["tidal_inputs"]
        cfg, md = T["run_config"], T["md"]
        source = f"{T['run_config_section']} and meta_data/meta_data"
        if ev == "GW190425_081805":                                # LALInference (discovery release)
            dets = ["L1", "V1"]
            duration, srate, post, roll = 128.0, 4096.0, 2.0, 0.4
            trig = float(sel["gps"])
            fmin, fmax = {d: 20.0 for d in dets}, {d: 2048.0 for d in dets}
            fref = 20.0
            assumed.append("LALInference analysis: no trigger time, sampling rate or f_high in the released config: GWOSC's GPS "
                           "time, 4096 Hz, 20-2048 Hz (its seglen 128 s, flow 20 Hz); post-trigger duration 2 s and roll-off 0.4 s "
                           "(LALInference defaults)")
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
    else:                                                          # the default rule: the release's config
        c = norm(a.get("config_full") or a["config"])
        if "seglen" in c:
            dets = [d for d in ORDER if d in set(plist(c.get("detectors")) or plist(c.get("ifos")))]
            duration, srate = float(c["seglen"]), float(c["srate"])
            fmin, fmax = pdict(c["flow"]), pdict(c["fhigh"])
            post, roll = 2.0, 0.4
            trig = float(sel["gps"])
            source = "config_file/config (LALInference)"
            assumed.append("LALInference analysis: no trigger time in its config: GWOSC's GPS time; post-trigger duration 2 s and "
                           "Tukey roll-off 0.4 s (LALInference defaults)")
        else:
            dets = [d for d in ORDER if d in set(plist(c.get("detectors")) or plist(c.get("ifos")))]
            duration, srate = float(c["duration"]), float(c["sampling-frequency"])
            fmin, fmax = pdict(c.get("minimum-frequency")), pdict(c.get("maximum-frequency"))
            source = "config_file/config"
            if fmin is None:                                       # GW231123_135430: a config without the band
                fmin = {d: float(a["md_f_low"]) for d in dets}
                assumed.append("config without minimum / maximum frequency, reference frequency and roll-off: meta_data f_low, "
                               "f_max = 0.875 f_s / 2 (= meta_data f_final), f_ref from meta_data, roll-off 0.4 s (bilby default)")
            post = float(c.get("post-trigger-duration") or 2.0)
            roll = float(c["tukey-roll-off"]) if c.get("tukey-roll-off") not in (None, "None") else 0.4
            trig = float(c["trigger-time"])
        fmin = {d: fmin[d] for d in dets}
        fmax = {d: (fmax or {}).get(d, NYQ_MARGIN * srate / 2) for d in dets}
        fref = float(c["reference-frequency"]) if c.get("reference-frequency") not in (None, "None") else float(a["md_f_ref"])
    return dict(detectors=dets, trigger_time=trig, duration=duration, post_trigger_duration=post, tukey_roll_off=roll,
                sampling_frequency=srate, f_min=fmin, f_max=fmax, f_ref=fref, start=trig + post - duration,
                source=source, assumed=assumed)


def model_settings(a, meta):
    """the LVK's waveform, likelihood and sampler settings as the release states them"""
    c = norm((a.get("tidal_inputs") or {}).get("run_config") or a.get("config_full") or a.get("config") or {})
    full = norm(meta.get("config") or {})
    g = lambda k: full.get(k, c.get(k))  # noqa: E731
    wfa = g("waveform-arguments-dict")
    prec = re.search(r"PhenomXPrecVersion['\"]?\s*:\s*(\d+)", str(wfa)) if wfa else None
    return dict(approximant=meta.get("waveform_approximant") or meta.get("approximant"), waveform_arguments=wfa,
                precession_version=int(prec.group(1)) if prec else None, reference_frame=g("reference-frame"),
                time_reference=g("time-reference"), frequency_domain_source_model=g("frequency-domain-source-model"),
                likelihood_type=g("likelihood-type"), phase_marginalization=g("phase-marginalization"),
                distance_marginalization=g("distance-marginalization"), time_marginalization=g("time-marginalization"),
                calibration_model=g("calibration-model"), spline_calibration_nodes=g("spline-calibration-nodes"),
                calibration_marginalization=g("calibration-marginalization"), sampler=meta.get("sampler"))


def config_discrepancies(meta):
    """the segment-relevant fields where the release's config copies (config_file/config, meta_data/other/config_file)
    and meta_data disagree"""
    a = norm(meta.get("config") or {})
    other = ((meta.get("meta_data") or {}).get("other") or {}).get("config_file")
    b = norm(other) if isinstance(other, dict) else {}
    md = (meta.get("meta_data") or {}).get("meta_data") or {}
    mdmap = {"duration": md.get("duration"), "sampling-frequency": md.get("sampling_frequency")}
    out = []
    if not a or not b:
        return out
    clean = lambda v: None if v is None else re.sub(r"\s+", "", str(v)).strip("[]'\"")  # noqa: E731
    for k in SEGMENT_KEYS:
        va, vb, vm = clean(a.get(k)), clean(b.get(k)), mdmap.get(k)
        same_ab = va == vb or va is None or vb is None
        try:
            same_ab = same_ab or float(va) == float(vb)
        except (TypeError, ValueError):
            pass
        if not same_ab:
            out.append({"field": k, "config_file/config": a.get(k), "meta_data/other/config_file": b.get(k),
                        **({"meta_data/meta_data": vm} if vm is not None else {})})
    return out
