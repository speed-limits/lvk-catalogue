"""The LVK PE release files: inspect every analysis, choose the one we follow, extract what the dataset needs.

Ported from speed-limit's tools/catalogue/inspect_pe.py (inspection, text extraction) and build_index.py (the
default analysis). The PE files are downloaded data and are read with h5py only (nothing in them is executed).

Per event, into <work>/pe/<event>/:
  analyses.json        one record per analysis in the file (config subset, PSD / calibration presence, sampler
                       numbers), as speed-limit's meta/pe_analyses.json
  analysis.json        the chosen analysis' record (+ its analytic priors)
  files/psd_<IFO>.txt, calibration_<IFO>.txt (priors/calibration), calibration_raw_<IFO>.txt (priors/calibration_raw,
                       where present), calibration_envelope_<IFO>.txt (the PESummary calibration_envelope group)
  gwtc1/psd_<IFO>.txt  GWTC-1 PSDs (LIGO-P1900011) for the two events with the PSD-source fallback
  posterior.parquet    the chosen analysis' samples (selected columns, float64)
  metadata.json        the chosen analysis' metadata (release, file, checksums, approximant, waveform arguments,
                       sampler settings, config, priors as text, ln Z / ln BF, versions)
  done.json            the download record (url, bytes, sha256, md5): the stage is complete for this event
"""
import re
from pathlib import Path

import h5py
import numpy as np

from .util import dump, load, savetxt_bytes, write_bytes

KEEP_CFG = ["detectors", "channel-dict", "frame-type-dict", "data-dict", "data-format", "duration", "trigger-time",
            "post-trigger-duration", "sampling-frequency", "maximum-frequency", "minimum-frequency", "psd-dict",
            "psd-method", "psd-length", "spline-calibration-envelope-dict", "spline-calibration-nodes",
            "waveform-approximant", "reference-frequency", "tukey-roll-off", "resampling-method", "deltaT",
            "time-reference", "reference-frame", "calibration-model", "gps-file", "gps-tuple", "zero-noise",
            "gaussian-noise", "likelihood-type", "phase-marginalization", "distance-marginalization",
            "time-marginalization", "calibration-marginalization", "sampler", "frequency-domain-source-model",
            "enforce-signal-duration", "mode-array", "waveform-arguments-dict"]
# LALInference / RIFT configs use other names (channels, types, srate, seglen, fhigh, flow, padding, ...)
KEEP_RE = re.compile(r"chan|types|frame|data|seglen|srate|sampl|fhigh|flow|fmax|fmin|trig|ifo|detector|psd|calib|"
                     r"approx|padding|segment|gps|duration|cache", re.I)

SAMPLED = ["chirp_mass", "mass_ratio", "a_1", "a_2", "tilt_1", "tilt_2", "phi_12", "phi_jl", "theta_jn",
           "luminosity_distance", "ra", "dec", "psi", "phase", "geocent_time"]
DERIVED = ["mass_1", "mass_2", "total_mass", "mass_1_source", "mass_2_source", "chirp_mass_source", "total_mass_source",
           "redshift", "chi_eff", "chi_p", "final_mass", "final_mass_source", "final_spin"]
TAIL = ["network_matched_filter_snr", "network_optimal_snr", "log_likelihood", "log_prior"]
NS_EXTRA = ["chi_1", "chi_2", "lambda_1", "lambda_2", "lambda_tilde", "delta_lambda_tilde"]    # tidal analyses only
# GWTC-1 (GW170817) column names -> the PESummary / bilby names used everywhere else
GWTC1_NAMES = {"m1_detector_frame_Msun": "mass_1", "m2_detector_frame_Msun": "mass_2", "luminosity_distance_Mpc": "luminosity_distance",
               "right_ascension": "ra", "declination": "dec", "spin1": "a_1", "spin2": "a_2", "costilt1": "cos_tilt_1",
               "costilt2": "cos_tilt_2", "costheta_jn": "cos_theta_jn", "lambda1": "lambda_1", "lambda2": "lambda_2"}


def s(x):
    """an h5py dataset / group as plain Python (speed-limit's inspect_pe.s)"""
    if isinstance(x, h5py.Group):
        return {k: s(x[k]) for k in x}
    v = x[()]
    if isinstance(v, np.ndarray):
        v = [w.decode() if isinstance(w, bytes) else (w.item() if hasattr(w, "item") else w) for w in v.ravel()]
        v = v[0] if len(v) == 1 else v
    elif isinstance(v, bytes):
        v = v.decode()
    elif hasattr(v, "item"):
        v = v.item()
    return v


def jsonable(x):
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, bytes):
        return x.decode(errors="replace")
    if isinstance(x, np.generic):
        x = x.item()
    if isinstance(x, float) and not np.isfinite(x):
        return str(x)
    return x


def flat_config(g):
    out = {}

    def walk(h):
        for k in h:
            o = h[k]
            if isinstance(o, h5py.Dataset):
                try:
                    out[k] = s(o)
                except Exception:  # noqa: BLE001
                    out[k] = "<unreadable>"
            else:
                walk(o)
    walk(g)
    return out


def inspect(path, event, release, key, sha256, file_label=None):
    """one record per analysis in the file (speed-limit inspect_pe.inspect_file, without writing)"""
    recs = []
    file_label = file_label or f"pe/{release}/{key}"
    with h5py.File(path, "r") as f:
        for a in [k for k in f if k not in ("history", "version")]:
            g = f[a]
            if not isinstance(g, h5py.Group):
                continue
            rec = dict(event=event, release=release, file=file_label, file_sha256=sha256, analysis=a,
                       nsamples=int(g["posterior_samples"].shape[0]) if "posterior_samples" in g else None)
            if "approximant" in g:
                rec["approximant"] = s(g["approximant"])
            md = g.get("meta_data")
            if md is not None:
                mm = md.get("meta_data")
                if mm is not None:
                    for k in ["IFOs", "duration", "sampling_frequency", "start_time", "f_low", "f_final", "f_ref",
                              "delta_f", "approximant"]:
                        if k in mm:
                            rec["md_" + k] = s(mm[k])
                oth = md.get("other")
                if oth is not None and "preferred" in oth:
                    rec["preferred"] = s(oth["preferred"])
                smp = md.get("sampler")
                if smp is not None:
                    for k in ["ln_evidence", "ln_evidence_error", "ln_bayes_factor", "pe_algorithm"]:
                        if k in smp:
                            rec["sampler_" + k] = s(smp[k])
            if "config_file" in g:
                cfg = flat_config(g["config_file"])
                rec["config"] = {k: cfg[k] for k in cfg if k in KEEP_CFG or KEEP_RE.search(k)}
                rec["config_keys"] = len(cfg)
            psds = g.get("psds")
            cal = g.get("priors/calibration") if "priors" in g else None
            env = g.get("calibration_envelope")
            rec["psd_ifos"] = sorted(psds.keys()) if psds is not None else []
            rec["calibration_ifos"] = sorted(cal.keys()) if cal is not None else []
            rec["calibration_envelope_ifos"] = sorted(env.keys()) if isinstance(env, h5py.Group) else []
            recs.append(jsonable(rec))
    return recs


def preferred_label(gwosc_event_record):
    """GWOSC's preferred PE analysis label (waveform_family of the preferred parameter set with a data URL)"""
    ev = next(iter(gwosc_event_record["events"].values()))
    pref = [p for p in ev.get("parameters", {}).values() if p.get("is_preferred") and p.get("data_url")]
    return pref[0].get("waveform_family") if pref else None


def default_analysis(recs, pref_label):
    """speed-limit build_index: the preferred analysis if it carries PSDs; for "Mixed" (no PSD of its own) the
    IMRPhenomXPHM analysis; else the first analysis with PSDs (nocosmo file first; here there is one file)"""
    with_psd = [r for r in recs if r.get("psd_ifos")]

    def pick(c):
        nc = [r for r in c if "nocosmo" in r["file"]] or c
        return nc[0] if nc else None
    d = pick([r for r in with_psd if r["analysis"] == pref_label]) if pref_label else None
    if d is None:
        d = pick([r for r in with_psd if "IMRPhenomXPHM" in r["analysis"] and "Mixed" not in r["analysis"]])
    if d is None and with_psd:
        d = pick(with_psd)
    return d


def posterior_columns(names, extra=()):
    """the dataset's posterior columns: every sampled parameter, the main derived ones, per-detector and network SNRs,
    log likelihood and prior (+ `extra`: the tidal parameters of an NS analysis). Returns [(output name, source name)]."""
    names = list(names)
    out = [(k, k) for k in SAMPLED + DERIVED + list(extra) if k in names]
    dets = sorted({m.group(1) for n in names if (m := re.match(r"([HLVKG]1)_optimal_snr$", n))})
    for d in dets:
        for src in (f"{d}_matched_filter_abs_snr", f"{d}_matched_filter_snr_abs"):
            if src in names:
                out.append((f"{d}_matched_filter_abs_snr", src))
                break
        out.append((f"{d}_optimal_snr", f"{d}_optimal_snr"))
    out += [(k, k) for k in TAIL if k in names]
    return out


def write_posterior(ps, path, meta, extra=(), cols=None):
    import pyarrow as pa
    import pyarrow.parquet as pq
    cols = cols or posterior_columns(ps.dtype.names, extra)
    tab = pa.table({o: pa.array(np.asarray(ps[src], dtype=np.float64)) for o, src in cols})
    tab = tab.replace_schema_metadata({k: str(v) for k, v in meta.items()})
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    pq.write_table(tab, tmp, compression="zstd", compression_level=9, write_statistics=True)
    tmp.replace(path)
    return [o for o, _ in cols], [k for k in SAMPLED + DERIVED + TAIL + list(extra) if k not in {o for o, _ in cols}]


def extract(path, event, rel, fileinfo, analysis, outdir, extra=()):
    """write the chosen analysis' PSDs, calibration files, posterior and metadata into outdir"""
    outdir = Path(outdir)
    key = fileinfo["key"]
    files = {}
    src_note = f"LVK analysis {analysis} of {rel} file {key}"
    hdr_cal = "frequency median_amp median_phase lower_amp lower_phase upper_amp upper_phase"
    with h5py.File(path, "r") as f:
        g = f[analysis]
        for ifo in sorted(g["psds"].keys()) if "psds" in g else []:
            files[f"psd_{ifo}.txt"] = savetxt_bytes(np.asarray(g["psds"][ifo]), f"{event} {ifo} PSD ({src_note})\nfrequency[Hz] PSD[1/Hz]")
        pri = g["priors"] if "priors" in g else {}
        for grp, stem, what in (("calibration", "calibration", "priors/calibration: the calibration uncertainty envelope "
                                 "the analysis' calibration prior was built from"),
                                ("calibration_raw", "calibration_raw", "priors/calibration_raw: the raw calibration envelope file")):
            if grp in pri:
                for ifo in sorted(pri[grp].keys()):
                    files[f"{stem}_{ifo}.txt"] = savetxt_bytes(np.asarray(pri[grp][ifo]), f"{event} {ifo} {what} ({src_note})\n{hdr_cal}")
        env = g.get("calibration_envelope")
        if isinstance(env, h5py.Group):
            for ifo in sorted(env.keys()):
                files[f"calibration_envelope_{ifo}.txt"] = savetxt_bytes(
                    np.asarray(env[ifo]), f"{event} {ifo} PESummary calibration_envelope group ({src_note})\n{hdr_cal}")
        analytic = {k: s(v) for k, v in g["priors/analytic"].items()} if "priors" in g and "analytic" in g["priors"] else {}
        md = s(g["meta_data"]) if "meta_data" in g else {}
        cfg = flat_config(g["config_file"]) if "config_file" in g else {}
        ps = g["posterior_samples"][()]
        version = s(g["version"]) if "version" in g else None
        file_version = s(f["version"]) if "version" in f else None
        approximant = s(g["approximant"]) if "approximant" in g else None
        description = s(g["description"]) if "description" in g else None
    for name, data in files.items():
        write_bytes(outdir / "files" / name, data)
    sampler = md.get("sampler", {}) if isinstance(md, dict) else {}
    cfgn = {k.replace("_", "-"): v for k, v in cfg.items()}
    mm = md.get("meta_data", {}) if isinstance(md, dict) else {}
    oth = md.get("other", {}) if isinstance(md, dict) else {}
    cols, missing = write_posterior(ps, outdir / "posterior.parquet",
                                    dict(event=event, release=rel, file=key, analysis=analysis, sha256=fileinfo["sha256"]), extra)
    meta = dict(event=event, release=rel, file=key, source=fileinfo.get("source"), url=fileinfo["url"], doi=fileinfo.get("doi"),
                zenodo_record=fileinfo.get("zenodo_record"), sha256=fileinfo["sha256"], md5=fileinfo["md5"],
                bytes=fileinfo["bytes"], analysis=analysis, description=description, approximant=approximant,
                waveform_approximant=cfgn.get("waveform-approximant"), waveform_arguments=cfgn.get("waveform-arguments-dict"),
                reference_frequency=cfgn.get("reference-frequency", mm.get("f_ref")),
                sampler=dict(name=cfgn.get("sampler") or sampler.get("pe_algorithm"), kwargs=cfgn.get("sampler-kwargs"),
                             **{k: v for k, v in sampler.items()}),
                ln_evidence=sampler.get("ln_evidence"), ln_evidence_error=sampler.get("ln_evidence_error"),
                ln_bayes_factor=sampler.get("ln_bayes_factor"), ln_noise_evidence=sampler.get("ln_noise_evidence"),
                nsamples=int(len(ps)), posterior_columns=cols, posterior_columns_not_in_release=missing,
                versions=dict(analysis_version=version, file_version=file_version,
                              lal=mm.get("lal_version"), lalsimulation=mm.get("lalsimulation_version"),
                              bilby=oth.get("bilby_version"), bilby_pipe=oth.get("bilby_pipe_version")),
                priors=analytic, meta_data=md, config=cfg)
    dump(jsonable(meta), outdir / "metadata.json")
    return analytic


def gwtc1_psds(dat, event, outdir):
    """GWTC-1 PSDs (LIGO-P1900011; columns f, H1, L1, V1), speed-limit inspect_pe.gwtc1_psd_fallback"""
    psd = np.loadtxt(dat)
    name = Path(dat).name
    for i, ifo in enumerate(["H1", "L1", "V1"]):
        write_bytes(Path(outdir) / "gwtc1" / f"psd_{ifo}.txt",
                    savetxt_bytes(psd[:, [0, i + 1]], f"{event} GWTC-1 PSD {ifo} from {name} (LIGO-P1900011)\nfrequency[Hz] PSD[1/Hz]"))


def chosen(work, event):
    """the extracted record of an event (after the fetch stage)"""
    d = Path(work) / "pe" / event
    return load(d / "analysis.json"), d


# ------------------------------------------------------------------------------------------- the NS events (tidal route)
def dec(v):
    """speed-limit make_configs_tidal.dec: a dataset's first element, decoded"""
    v = v[()] if hasattr(v, "shape") else v
    if isinstance(v, np.ndarray):
        v = v.ravel()[0] if v.size else ""
    return v.decode() if isinstance(v, bytes) else v


def tidal_inputs(path, analysis):
    """what speed-limit's make_configs_tidal.py reads from the h5 file, so the config can be made offline: the run's
    own config copy (meta_data/other/config_file, else config_file/config), meta_data, analytic priors and the
    extremes of the released prior samples"""
    with h5py.File(path, "r") as h:
        g = h[analysis]
        cfg, sec = {}, None
        for sec_ in ("meta_data/other/config_file", "config_file/config"):
            if sec_ in g:
                cfg = {k.replace("_", "-"): dec(g[sec_][k]) for k in g[sec_] if not isinstance(g[sec_][k], h5py.Group)}
                sec = sec_
                break
        md = {k: dec(v) for k, v in g["meta_data/meta_data"].items() if not isinstance(v, h5py.Group)} if "meta_data/meta_data" in g else {}
        pri = {k: dec(g["priors/analytic"][k]) for k in g["priors/analytic"]} if "priors" in g and "analytic" in g["priors"] else {}
        ps = {}
        if "priors" in g and "samples" in g["priors"]:
            smp = g["priors/samples"]
            for out, k in dict(q="mass_ratio", chi_1="chi_1", chi_2="chi_2", a_1="a_1", a_2="a_2", d_L="luminosity_distance",
                               lambda_1="lambda_1", lambda_2="lambda_2", m_c="chirp_mass").items():
                if k in smp:
                    ps[out] = (float(np.min(smp[k][()])), float(np.max(smp[k][()])))
        n = len(g["posterior_samples"])
    return jsonable(dict(run_config=cfg, run_config_section=sec, md=md, priors=pri, prior_sample_bounds=ps, nsamples=n))


def extract_gw170817(h5, psd_dat, cal_tar, outdir, info, analysis):
    """GWTC-1 GW170817 (speed-limit inspect_pe.gwtc1_gw170817): samples from LIGO-P1800370 (no PSDs in the file), PSDs from
    LIGO-P1900011 (columns f, H1, L1, V1), calibration envelopes from LIGO-P1900040 (one file per detector)"""
    import tarfile
    outdir = Path(outdir)
    psd = np.loadtxt(psd_dat)
    for i, ifo in enumerate(["H1", "L1", "V1"]):
        write_bytes(outdir / "files" / f"psd_{ifo}.txt", savetxt_bytes(
            psd[:, [0, i + 1]], f"GW170817 GWTC-1 PSD {ifo} from GWTC1_GW170817_PSDs.dat (LIGO-P1900011)\nfrequency[Hz] PSD[1/Hz]"))
    cal = []
    with tarfile.open(cal_tar) as t:
        for m in t.getmembers():
            mm = re.search(r"_([HLV])_CalEnv\.txt$", m.name)
            if m.isfile() and mm:
                ifo = mm.group(1) + "1"
                cal.append(ifo)
                write_bytes(outdir / "files" / f"calibration_{ifo}.txt", savetxt_bytes(
                    np.loadtxt(t.extractfile(m)), f"GW170817 GWTC-1 calibration {ifo} from {m.name} (LIGO-P1900040)\n"
                    "frequency median_amp median_phase lower_amp lower_phase upper_amp upper_phase"))
    with h5py.File(h5, "r") as f:
        ps = f[analysis][()]
    cols = [(GWTC1_NAMES.get(n, n), n) for n in ps.dtype.names]
    names, _ = write_posterior(ps, outdir / "posterior.parquet", dict(event="GW170817", release="GWTC-1", file=info["key"],
                                                                     analysis=analysis, sha256=info["sha256"]), cols=cols)
    meta = dict(event="GW170817", release="GWTC-1", file=info["key"], source=info.get("source"), url=info["url"], doi=None,
                sha256=info["sha256"], md5=info["md5"], bytes=info["bytes"], analysis=analysis,
                description="GWTC-1 GW170817 posterior samples, IMRPhenomPv2_NRTidal, low-spin prior (LALInference)",
                approximant="IMRPhenomPv2_NRTidal", waveform_approximant="IMRPhenomPv2_NRTidal", waveform_arguments=None,
                reference_frequency=None, sampler=dict(name="LALInference"), ln_evidence=None, ln_evidence_error=None,
                ln_bayes_factor=None, ln_noise_evidence=None, nsamples=int(len(ps)), posterior_columns=names,
                posterior_column_names_in_release={GWTC1_NAMES.get(n, n): n for n in ps.dtype.names},
                posterior_columns_not_in_release=[k for k in SAMPLED if k not in names],
                psd_source="LIGO-P1900011 GWTC1_GW170817_PSDs.dat", calibration_source="LIGO-P1900040 GWTC1_GW170817_CalEnv.tar.gz",
                versions={}, priors={}, meta_data={}, config={},
                note="GWTC-1 released the samples without phase, polarisation, coalescence time or a config; the sky was fixed at NGC 4993")
    dump(jsonable(meta), outdir / "metadata.json")
    return dict(event="GW170817", release="GWTC-1", file="pe/GWTC-1/GW170817_GWTC-1.hdf5", file_sha256=info["sha256"],
                analysis=analysis, nsamples=int(len(ps)), psd_ifos=["H1", "L1", "V1"], calibration_ifos=sorted(cal))
