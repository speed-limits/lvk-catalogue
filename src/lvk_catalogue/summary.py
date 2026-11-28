"""Catalogue-level plots, from the built dataset folder (LVK posteriors as released, no reweighting):

    summary/mass_plane.png   source-frame m1-m2: each event's 90% credible region (KDE, reflected about m1 = m2)
    summary/reach.png        source-frame total mass against redshift: medians and 90% intervals, by observing run
    summary/counts.png       events per observing run, by class and by the LVK analysis' detector network

Drawn by `finalize` once every event's plots exist. Events whose release has no source-frame columns (GWTC-1
GW170817) are left out of the first two and named in their titles. Seeded, so reproducible on one platform.
"""
from pathlib import Path

import numpy as np

SUMMARY = ("mass_plane", "reach", "counts")
CLASSES = ("BBH", "NSBH", "BNS")
RUNS = ("O1", "O2", "O3a", "O3b", "O4a", "O4b", "O4c")
RUN_COLOURS = ("#bdbdbd", "#6baed6", "#6a3d9a", "#c2187a", "#ff6600", "#e6a100", "#2ca02c")
NET_COLOURS = ("#bdbdbd", "#6baed6", "#6a3d9a", "#c2187a", "#ff6600", "#e6a100", "#2ca02c", "#8c564b")
KEYS = ("mass_1_source", "mass_2_source", "total_mass_source", "redshift")
N_SAMPLES = 2000


def contour90(ax, x, y, color, lw=0.8, logx=False, logy=False, below_diagonal=False, bw=0.8, n=120):
    """90% highest-density contour of a Gaussian KDE (bandwidth bw x Scott's rule). below_diagonal: the density is
    only defined for y <= x (m2 <= m1), so the KDE is reflected about y = x (Z(x, y) + Z(y, x)) and zero above it."""
    from scipy.stats import gaussian_kde
    P = np.vstack([np.log10(x) if logx else x, np.log10(y) if logy else y])
    k = gaussian_kde(P)
    k.set_bandwidth(k.factor * bw)
    lo, hi = np.percentile(P, 0.05, axis=1), np.percentile(P, 99.95, axis=1)
    pad = 0.3 * (hi - lo)
    GX, GY = np.meshgrid(np.linspace(lo[0] - pad[0], hi[0] + pad[0], n), np.linspace(lo[1] - pad[1], hi[1] + pad[1], n))
    G = np.vstack([GX.ravel(), GY.ravel()])
    Z = k(G)
    if below_diagonal:
        Z = np.where(G[1] <= G[0], Z + k(G[::-1]), 0.0)
    Z = Z.reshape(GX.shape)
    z = np.sort(Z.ravel())[::-1]
    c = np.cumsum(z)
    level = z[np.searchsorted(c / c[-1], 0.9)]
    ax.contour(10 ** GX if logx else GX, 10 ** GY if logy else GY, Z, [level], colors=[color], linewidths=lw)


def load(out, rows):
    import pandas as pd
    rng = np.random.default_rng(0)
    E, missing = {}, []
    for r in rows:
        df = pd.read_parquet(Path(out) / r["folder"] / "lvk_posterior.parquet", columns=None)
        if not all(k in df for k in KEYS):
            missing.append(r["event"])
            continue
        i = rng.choice(len(df), min(N_SAMPLES, len(df)), replace=False)
        E[r["event"]] = dict(cls=r["class"], run=r["run"], **{k: df[k].to_numpy(float)[i] for k in KEYS})
    return E, missing


def title(n, missing):
    t = f"{n} events; LVK posteriors as released"
    return t + (f" (no source-frame masses in the release: {', '.join(missing)})" if missing else "")


def run(out, rows, log=print):
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from .plotting import C, use_style
    plt = use_style()
    pc = r"\%" if plt.rcParams["text.usetex"] else "%"
    out = Path(out)
    (out / "summary").mkdir(exist_ok=True)
    CC = dict(BBH=C["main"], NSBH=C["comparison"], BNS=C["comparison2"])
    RC = dict(zip(RUNS, RUN_COLOURS))
    E, missing = load(out, rows)
    names = list(E)

    # mass plane
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    ax.fill_between([0.5, 500], [0.5, 500], 500, color="0.94", zorder=0)
    ax.plot([0.5, 500], [0.5, 500], color="0.5", lw=0.8)
    for n in names:
        contour90(ax, E[n]["mass_1_source"], E[n]["mass_2_source"], CC[E[n]["cls"]], logx=True, logy=True, below_diagonal=True)
    m1 = max(np.percentile(E[n]["mass_1_source"], 99) for n in names)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1, max(200, 1.2 * m1))
    ax.set_ylim(1, 0.6 * max(200, 1.2 * m1))
    ax.set_xlabel(r"$m_1^{\rm src}\ [M_\odot]$")
    ax.set_ylabel(r"$m_2^{\rm src}\ [M_\odot]$")
    cls = [E[n]["cls"] for n in names]
    ax.legend(handles=[Line2D([], [], color=CC[c], lw=1.5, label=f"{c} ({cls.count(c)})") for c in CLASSES if c in cls],
              loc="lower right", fontsize=9)
    ax.set_title(f"90{pc} credible regions; " + title(len(names), missing), fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "summary" / "mass_plane.png", dpi=150)
    plt.close(fig)

    # reach by run
    fig, ax = plt.subplots(figsize=(7.5, 6))
    present = [r for r in RUNS if any(E[n]["run"] == r for n in names)]
    for r in present:
        s = [n for n in names if E[n]["run"] == r]
        x = np.array([np.percentile(E[n]["total_mass_source"], [5, 50, 95]) for n in s])
        y = np.array([np.percentile(E[n]["redshift"], [5, 50, 95]) for n in s])
        ax.errorbar(x[:, 1], y[:, 1], xerr=[x[:, 1] - x[:, 0], x[:, 2] - x[:, 1]], yerr=[y[:, 1] - y[:, 0], y[:, 2] - y[:, 1]],
                    fmt="o", ms=3.5, color=RC[r], elinewidth=0.6, capsize=0, alpha=0.9, mec="k", mew=0.3)
    ax.set_xscale("log")
    ax.set_xlim(2, 500)
    ax.set_ylim(0, None)
    ax.set_xlabel(r"$M^{\rm src}\ [M_\odot]$")
    ax.set_ylabel(r"$z$")
    runs = [E[n]["run"] for n in names]
    ax.legend(handles=[Line2D([], [], color=RC[r], lw=2, label=f"{r} ({runs.count(r)})") for r in present], loc="upper left", fontsize=9)
    ax.set_title(f"Medians and 90{pc} intervals by observing run; " + title(len(names), missing), fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "summary" / "reach.png", dpi=150)
    plt.close(fig)

    # counts (all events, including those without source-frame columns)
    fig, axs = plt.subplots(1, 2, figsize=(14, 5))
    rr = [r for r in RUNS if any(x["run"] == r for x in rows)]
    bottom = np.zeros(len(rr))
    for c in CLASSES:
        v = np.array([sum(x["run"] == r and x["class"] == c for x in rows) for r in rr])
        axs[0].bar(rr, v, bottom=bottom, color=CC[c], label=c)
        bottom += v
    axs[0].set_ylabel("events")
    axs[0].legend(fontsize=9)
    axs[0].set_title(f"Events by run and class ({len(rows)} events)", fontsize=10)
    nets = sorted({x["detectors_lvk"] for x in rows}, key=lambda s: (s.count(","), s))
    bottom = np.zeros(len(rr))
    for j, net in enumerate(nets):
        v = np.array([sum(x["run"] == r and x["detectors_lvk"] == net for x in rows) for r in rr])
        axs[1].bar(rr, v, bottom=bottom, color=NET_COLOURS[j % len(NET_COLOURS)])
        bottom += v
    axs[1].legend(handles=[Patch(color=NET_COLOURS[j % len(NET_COLOURS)], label=net.replace(",", "")) for j, net in enumerate(nets)],
                  fontsize=8, ncol=2, loc="upper left")
    axs[1].set_title("Events by run and detector network (the LVK analysis held)", fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "summary" / "counts.png", dpi=150)
    plt.close(fig)
    log(f"summary: {', '.join(SUMMARY)} ({len(names)} events with source-frame masses; {len(rows)} counted)")
