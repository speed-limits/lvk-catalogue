"""Per-event plots (ported from the approved prototype make_plots.py), in the house style (plotting.py).

    lvk-catalogue plots [--events ...] [--threads N] [--draws 200]

    plots/posterior.png     corner plot of the LVK posterior (the 15 sampled parameters) with the data reconstruction
                            (whitened data and the LVK waveform's 90% band from --draws posterior draws, bilby +
                            LALSimulation with the LVK's approximant and PhenomX waveform arguments) in the top right
    plots/asd.png           amplitude spectrum of the strain cut against the LVK PSD, analysis band shaded
    plots/qtransform.png    Q-transform around the trigger, whitened with the LVK PSD, one panel per detector
    plots/calibration.png   LVK calibration envelopes (amplitude and phase, median and 1 sigma)
Reads only the event folder. Random draws are seeded, so the plots are reproducible on the same platform.
"""
import ast
import json
import os
from pathlib import Path

import numpy as np

from .pe import SAMPLED
from .strain import load_cut, segment as cut_segment

LABEL = dict(chirp_mass=r"$\mathcal{M}$ [M$_\odot$]", mass_ratio=r"$q$", a_1=r"$a_1$", a_2=r"$a_2$", tilt_1=r"$\theta_1$",
             tilt_2=r"$\theta_2$", phi_12=r"$\phi_{12}$", phi_jl=r"$\phi_{JL}$", theta_jn=r"$\theta_{JN}$",
             luminosity_distance=r"$d_L$ [Mpc]", ra=r"$\alpha$", dec=r"$\delta$", psi=r"$\psi$", phase=r"$\phi$",
             geocent_time=r"$t_c - t_{\rm trig}$ [ms]", mass_1=r"$m_1$ [M$_\odot$]", mass_2=r"$m_2$ [M$_\odot$]",
             lambda_1=r"$\Lambda_1$", lambda_2=r"$\Lambda_2$")
NS_KEYS = ["lambda_1", "lambda_2"]


def segment(cfg, det, E):
    """the analysis segment, its sample spacing and start, and the whole cut"""
    full, t0, dt, _ = load_cut(E / cfg["strain"][det]["path"])
    x, t_start = cut_segment(full, t0, dt, cfg["trigger_time"], cfg["post_trigger_duration"], cfg["duration"])
    return x, dt, t_start, np.asarray(full, float), t0


def psd_of(E, cfg, det):
    f, s = np.loadtxt(E / cfg["psd"][det], unpack=True)[:2]
    return f, s


def analysis_rate(cfg):
    fmax = max(cfg["f_max"][d] for d in cfg["detectors"])
    r = 4096.0
    while r / 2 < fmax / 0.875 - 1e-9:
        r *= 2
    return r


def whiten(fd, freqs, cfg, det, E, T):
    """whitened time series (unit variance for Gaussian noise of the PSD) of a one-sided FFT fd (= rfft * dt)"""
    pf, ps = psd_of(E, cfg, det)
    S = np.interp(freqs, pf, ps, left=np.inf, right=np.inf)
    band = (freqs >= cfg["f_min"][det]) & (freqs <= cfg["f_max"][det]) & np.isfinite(S) & (S > 0)
    w = np.where(band, fd / np.sqrt(np.where(band, S, 1.0) * T / 2.0), 0.0)
    n = 2 * (len(freqs) - 1)
    return np.fft.irfft(w, n) * np.sqrt(n)


def lvk_samples(E, n_draw, rng):
    """(all samples, draws for the waveform band, the corner's parameters). BBH: the 15 sampled parameters. NS events:
    those of the 15 the release has (aligned-spin analyses lack phi_12 / phi_jl; GWTC-1 GW170817 has no phase, psi or
    time), plus the component masses where the chirp mass is missing, plus the tidal deformabilities; constant columns
    (a fixed sky) are left out."""
    import pandas as pd
    df = pd.read_parquet(E / "lvk_posterior.parquet")
    X = {k: df[k].to_numpy(float) for k in df.columns}
    if all(k in X for k in SAMPLED) and not any(k in X for k in NS_KEYS):
        keys = list(SAMPLED)
    else:
        keys = [k for k in SAMPLED if k in X] + [k for k in ("mass_1", "mass_2") if "chirp_mass" not in X and k in X] + [k for k in NS_KEYS if k in X]
        keys = [k for k in keys if np.ptp(X[k]) > 0]
    n = len(df)
    i = rng.choice(n, min(n_draw, n), replace=False)
    return X, {k: v[i] for k, v in X.items()}, keys


def waveform_arguments(cfg, md):
    wargs = dict(waveform_approximant=md.get("waveform_approximant") or "IMRPhenomXPHM", reference_frequency=cfg["f_ref"],
                 minimum_frequency=min(cfg["f_min"][d] for d in cfg["detectors"]))
    wa = cfg["lvk"].get("waveform_arguments")
    if isinstance(wa, str):
        wa = ast.literal_eval(wa)
    if wa:
        wargs.update({k: v for k, v in wa.items() if k.startswith("PhenomX")})
    return wargs


def reconstruction(cfg, md, E, draws):
    """whitened data and whitened LVK waveforms per detector on the analysis grid (no waveforms where the release
    lacks the parameters to draw them: GWTC-1 GW170817)"""
    import bilby
    from scipy.signal.windows import tukey
    bilby.core.utils.logger.setLevel("ERROR")
    T = cfg["duration"]
    fs = analysis_rate(cfg)
    wargs = waveform_arguments(cfg, md)
    tidal = "lambda_1" in draws or "lambda_2" in draws
    if tidal:
        wargs["waveform_approximant"] = md.get("waveform_approximant") or md.get("approximant")
        if "lambda_1" in draws and "lambda_2" in draws:
            # bilby rederives Lambda_1,2 from (lambda_tilde, delta_lambda_tilde) when those are present; use the
            # released Lambda_1,2 directly
            for k in ("lambda_tilde", "delta_lambda_tilde"):
                draws.pop(k, None)
        if wargs["waveform_approximant"] == "IMRPhenomNSBH" and "lambda_1" in draws:
            # the model fixes the black hole's Lambda_1 = 0 and LAL rejects anything else; NSBH releases (GW191219)
            # carry Lambda_1 ~ 1e-4 from their parameter conversion, so draw it as the model defines it
            draws["lambda_1"] = np.zeros_like(draws["lambda_1"])
    can_draw = all(k in draws for k in ("phase", "geocent_time", "psi", "ra", "dec", "luminosity_distance", "theta_jn"))
    if can_draw:
        n = len(draws["phase"])
        for k in ("phi_12", "phi_jl", "tilt_1", "tilt_2"):          # aligned-spin analyses: angles irrelevant to the model
            draws.setdefault(k, np.zeros(n))
    out = {}
    for det in cfg["detectors"]:
        x, dt, t_start, _, _ = segment(cfg, det, E)
        n = len(x)
        fd = np.fft.rfft(x * tukey(n, 2 * cfg["tukey_roll_off"] / T)) * dt
        freqs = np.fft.rfftfreq(n, dt)
        keep = freqs <= fs / 2
        fd, freqs = fd[keep], freqs[keep]
        wd = whiten(fd, freqs, cfg, det, E, T)
        ifo = bilby.gw.detector.get_empty_interferometer(det)
        ifo.set_strain_data_from_zero_noise(sampling_frequency=fs, duration=T, start_time=t_start)
        wfg = bilby.gw.WaveformGenerator(duration=T, sampling_frequency=fs, start_time=t_start,
                                         frequency_domain_source_model=bilby.gw.source.lal_binary_neutron_star if tidal else bilby.gw.source.lal_binary_black_hole,
                                         parameter_conversion=bilby.gw.conversion.convert_to_lal_binary_neutron_star_parameters if tidal
                                         else bilby.gw.conversion.convert_to_lal_binary_black_hole_parameters,
                                         waveform_arguments=wargs)
        W = []
        for j in range(len(draws["phase"]) if can_draw else 0):
            p = {k: float(v[j]) for k, v in draws.items()}
            try:
                h = ifo.get_detector_response(wfg.frequency_domain_strain(p), p)
            except Exception:  # noqa: BLE001
                continue
            W.append(whiten(h[: len(freqs)], freqs, cfg, det, E, T))
        out[det] = dict(t=t_start + np.arange(len(wd)) / fs, data=wd, model=np.array(W))
    return out


def plot_posterior(cfg, X, rec, outdir, plt, C, keys=SAMPLED):
    import corner
    Y = np.column_stack([(X[k] - cfg["trigger_time"]) * 1e3 if k == "geocent_time" else X[k] for k in keys])
    rng = np.random.default_rng(0)
    Y = Y[rng.choice(len(Y), min(len(Y), 20000), replace=False)]
    K = len(keys)
    fig = plt.figure(figsize=(2.0 * max(K, 13), 2.0 * max(K, 13)))   # (NS events with fewer parameters: room for the data panels)
    corner.corner(Y, fig=fig, labels=[LABEL[k] for k in keys], color=C["reference"], bins=30, smooth=1.0,
                  levels=(0.68, 0.95), plot_datapoints=False, fill_contours=True, max_n_ticks=3,
                  quantiles=None, hist_kwargs=dict(density=True, histtype="stepfilled", alpha=0.6, lw=0),
                  label_kwargs=dict(fontsize=26), labelpad=0.08)
    for ax in fig.axes:
        ax.tick_params(labelsize=16)
        try:
            ax.ticklabel_format(useOffset=False)
        except AttributeError:
            pass
    dets = cfg["detectors"]
    nd = len(dets)
    left, right, top, bottom = 0.50, 0.985, 0.93, 0.60
    h = (top - bottom) / nd
    mc = np.median(X["chirp_mass"]) if "chirp_mass" in X else float(np.median((X["mass_1"] * X["mass_2"]) ** 0.6 / (X["mass_1"] + X["mass_2"]) ** 0.2))
    tau = 2.18 * (1.21 / mc) ** (5 / 3) * (100 / 40.0) ** (8 / 3)
    t_lo = -float(np.clip(tau, 0.15, 0.4))
    t_hi = 0.05
    tm = np.median(X["geocent_time"]) - cfg["trigger_time"] if "geocent_time" in X else 0.0
    axs = []
    for i, det in enumerate(dets):
        ax = fig.add_axes([left, top - (i + 1) * h + 0.012, right - left, h - 0.024], sharex=axs[0] if axs else None)
        r = rec[det]
        t = r["t"] - cfg["trigger_time"]
        m = (t > tm + t_lo - 0.05) & (t < tm + t_hi + 0.05)
        ax.plot(t[m], r["data"][m], color=C["data"], lw=1.0, label="whitened data")
        if len(r["model"]):
            lo, med, hi = np.percentile(r["model"][:, m], [5, 50, 95], axis=0)
            ax.fill_between(t[m], lo, hi, color=C["reference"], alpha=0.5, lw=0, label=r"LVK waveform, 90\%" if plt.rcParams["text.usetex"] else "LVK waveform, 90%")
            ax.plot(t[m], med, color=C["truth"], lw=1.0)
        ax.set_xlim(tm + t_lo, tm + t_hi)
        ax.text(0.015, 0.92, det, transform=ax.transAxes, fontsize=24, va="top")
        ax.set_ylabel(r"whitened strain [$\sigma$]", fontsize=22)
        ax.tick_params(labelsize=18)
        if i < nd - 1:
            plt.setp(ax.get_xticklabels(), visible=False)
        axs.append(ax)
    axs[-1].set_xlabel(r"$t - t_{\rm trig}$ [s]", fontsize=22)
    axs[0].legend(loc="upper right", fontsize=16, ncol=2)
    lv = cfg["lvk"]
    esc = (lambda x: x.replace("_", r"\_")) if plt.rcParams["text.usetex"] else (lambda x: x)
    fig.text(left, 0.995, esc(cfg["event"]), fontsize=40, va="top")
    fig.text(left, 0.968, cfg["catalog"].replace("-confident", "") + f", {cfg['run']}, " + "+".join(dets)
             + ";  LVK " + esc(lv["analysis"]) + f", {len(next(iter(X.values()))):,} samples", fontsize=22, va="top")
    fig.savefig(outdir / "posterior.png", dpi=55)
    plt.close(fig)


def unbroken(full, t0, dt, t):
    """the stretch of strain around time t without NaN samples, and its start: the padding of a cut can lack data
    (GW250207_115645 H1)"""
    bad = np.flatnonzero(~np.isfinite(full))
    i = int(round((t - t0) / dt))
    a = int(bad[bad < i].max()) + 1 if (bad < i).any() else 0
    b = int(bad[bad >= i].min()) if (bad >= i).any() else len(full)
    return full[a:b], t0 + a * dt


def plot_asd(cfg, E, outdir, plt, C):
    from scipy.signal import welch
    dets = cfg["detectors"]
    fig, axs = plt.subplots(1, len(dets), figsize=(6 * len(dets), 4.5), squeeze=False)
    axs = axs[0]
    for ax, det in zip(axs, dets):
        _, dt, _, full, t0 = segment(cfg, det, E)
        full, _ = unbroken(full, t0, dt, cfg["trigger_time"])
        nper = int(min(4.0, len(full) * dt / 4) / dt)
        f, p = welch(full, fs=1 / dt, nperseg=nper)
        pf, ps = psd_of(E, cfg, det)
        fmin, fmax = cfg["f_min"][det], cfg["f_max"][det]
        ax.axvspan(fmin, fmax, color=C["data"], alpha=0.12, lw=0)
        ax.loglog(f[f > 5], np.sqrt(p[f > 5]), color=C["data"], lw=0.8, label=f"strain ({len(full) * dt:.0f} s, Welch)")
        ax.loglog(pf, np.sqrt(ps), color=C["truth"], lw=1.0, label="LVK PSD")
        ax.set_xlim(8, max(1.2 * fmax, 1024))
        ax.set_ylim(np.sqrt(np.nanmin(ps)) / 3, np.sqrt(np.nanmin(ps)) * 3e3)
        ax.set_xlabel(r"$f$ [Hz]")
        ax.text(0.04, 0.92, det, transform=ax.transAxes, va="top")
    axs[0].set_ylabel(r"ASD [Hz$^{-1/2}$]")
    axs[0].legend(loc="upper right", fontsize=11)
    fig.tight_layout()
    fig.savefig(outdir / "asd.png", dpi=110)
    plt.close(fig)


def plot_q(cfg, E, outdir, plt, C):
    from gwpy.frequencyseries import FrequencySeries
    from gwpy.timeseries import TimeSeries
    dets = cfg["detectors"]
    fig, axs = plt.subplots(len(dets), 1, figsize=(8, 2.8 * len(dets)), squeeze=False, sharex=True)
    axs = axs[:, 0]
    tr = cfg["trigger_time"]
    for ax, det in zip(axs, dets):
        _, dt, _, full, t0 = segment(cfg, det, E)
        full, t0 = unbroken(full, t0, dt, tr)
        ts = TimeSeries(full, t0=t0, dt=dt)
        lo, hi = max(t0, tr - 8), min(t0 + len(full) * dt, tr + 4)
        ts = ts.crop(lo, hi)
        pf, ps = psd_of(E, cfg, det)
        fmin = cfg["f_min"][det]
        fr = np.arange(0, 1 / (2 * dt) + 1e-9, 1 / (hi - lo))
        asd = FrequencySeries(np.sqrt(np.interp(fr, pf, ps, left=ps[0], right=ps[-1])), frequencies=fr)
        q = ts.q_transform(outseg=(tr - 0.5, tr + 0.2), frange=(fmin, 512), whiten=asd, qrange=(4, 64))
        ax.imshow(q.value.T, origin="lower", aspect="auto", cmap="plasma", vmin=0, vmax=25,
                  extent=[q.xindex.value[0] - tr, q.xindex.value[-1] - tr, q.yindex.value[0], q.yindex.value[-1]])
        ax.set_yscale("log")
        ax.set_ylim(fmin, 512)
        ax.set_ylabel(r"$f$ [Hz]")
        ax.text(0.02, 0.9, det, transform=ax.transAxes, color="w", va="top")
    axs[-1].set_xlabel(r"$t - t_{\rm trig}$ [s]")
    fig.tight_layout()
    fig.savefig(outdir / "qtransform.png", dpi=110)
    plt.close(fig)


def calibration_file(E, cfg, det):
    """the envelope to draw: PESummary's in-band envelope (what the approved prototype drew), else the LVK
    uncertainty envelope restricted to the band"""
    p = E / "calibration" / f"{det}_pesummary_envelope.txt"
    if p.exists():
        return np.loadtxt(p)
    p = E / "calibration" / f"{det}.txt"
    if p.exists():
        e = np.loadtxt(p)
        return e[(e[:, 0] >= cfg["f_min"][det]) & (e[:, 0] <= cfg["f_max"][det])]
    return None


def plot_cal(cfg, E, outdir, plt, C):
    fig, axs = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
    cols = [C["main"], C["comparison"], C["comparison2"]]
    pct = r"amplitude [\%]" if plt.rcParams["text.usetex"] else "amplitude [%]"
    for det, c in zip(cfg["detectors"], cols):
        e = calibration_file(E, cfg, det)
        if e is None:
            continue
        f = e[:, 0]
        axs[0].fill_between(f, 100 * (e[:, 3] - 1), 100 * (e[:, 5] - 1), color=c, alpha=0.25, lw=0)
        axs[0].plot(f, 100 * (e[:, 1] - 1), color=c, lw=1, label=det)
        axs[1].fill_between(f, np.degrees(e[:, 4]), np.degrees(e[:, 6]), color=c, alpha=0.25, lw=0)
        axs[1].plot(f, np.degrees(e[:, 2]), color=c, lw=1)
    axs[0].set_xscale("log")
    axs[0].set_ylabel(pct)
    axs[1].set_ylabel(r"phase [deg]")
    axs[1].set_xlabel(r"$f$ [Hz]")
    axs[0].legend(loc="upper left", ncol=3)
    fig.tight_layout()
    fig.savefig(outdir / "calibration.png", dpi=110)
    plt.close(fig)


def plot_config(rec, md):
    """what the plots read, from event.json and the LVK's settings (lvk_metadata.json). Detectors whose strain has NaN
    samples in the analysis segment are not drawn (no whitening across a gap)."""
    st = md["settings"]
    dets = [d for d in rec["detectors_with_strain"] if not rec["strain"][d]["nan_samples_in_segment"]]
    seg = rec["analysis_segment"]
    return dict(event=rec["event"], catalog=rec["catalog"], run=rec["run"], detectors=dets,
                strain={d: rec["strain"][d] for d in dets}, psd={d: rec["psd"][d]["path"] for d in dets},
                trigger_time=seg["trigger_time"], post_trigger_duration=seg["post_trigger_duration"], duration=seg["duration"],
                tukey_roll_off=st["tukey_roll_off"], f_min=st["f_min"], f_max={d: st["f_max"][d] for d in st["f_max"]},
                f_ref=st["f_ref"], lvk=dict(analysis=rec["lvk"]["analysis"], waveform_arguments=st.get("waveform_arguments")))


def one(args):
    ev, root, draws = args
    import gwpy.frequencyseries  # noqa: F401  (gwpy changes rcParams on import: load it before the house style)
    import gwpy.timeseries  # noqa: F401
    from .plotting import C, use_style
    plt = use_style()
    plt.rcParams["axes.grid"] = False
    E = Path(root) / "events" / ev
    md = json.loads((E / "lvk_metadata.json").read_text())
    cfg = plot_config(json.loads((E / "event.json").read_text()), md)
    outdir = E / "plots"
    outdir.mkdir(exist_ok=True)
    X, dr, keys = lvk_samples(E, draws, np.random.default_rng(1))
    rec = reconstruction(cfg, md, E, dr)
    plot_posterior(cfg, X, rec, outdir, plt, C, keys)
    plot_asd(cfg, E, outdir, plt, C)
    plot_q(cfg, E, outdir, plt, C)
    plot_cal(cfg, E, outdir, plt, C)
    return ev


def run(S, log=print, force=False):
    from multiprocessing import get_context
    evs = S.events or sorted(os.listdir(S.out / "events"))
    from .select import select
    if S.events or S.classes or S.selections or S.releases:
        evs = [e["event"] for e in select(events=S.events, classes=S.classes, selections=S.selections, releases=S.releases) if e["event"] in evs]
    todo = [e for e in evs if force or not all((S.out / "events" / e / "plots" / f"{k}.png").exists()
                                               for k in ("posterior", "asd", "qtransform", "calibration"))]
    log(f"plots: {len(todo)} of {len(evs)} events to draw, {S.threads} processes")
    nf = 0
    with get_context("spawn").Pool(S.threads) as p:
        it = p.imap_unordered(_safe, [(e, str(S.out), S.draws) for e in todo])
        for i, (e, err) in enumerate(it):
            if err:
                nf += 1
            log(f"plots [{i + 1}/{len(todo)}] {e}" + (f" FAIL {err}" if err else ""))
    return nf


def _safe(args):
    os.environ["OMP_NUM_THREADS"] = "1"
    try:
        return one(args), None
    except Exception as x:  # noqa: BLE001
        import traceback
        traceback.print_exc()
        return args[0], f"{type(x).__name__}: {x}"
