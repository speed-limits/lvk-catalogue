"""House plotting style (copied from speed-limit's speedlimit.plotting and style/): the ja-v1.5 mplstyle (serif,
inward ticks on all sides, no grid, frameless legends) plus the colour roles of style/colours.txt.
LaTeX text is used if a `latex` binary is on PATH, mathtext with Computer Modern otherwise (set
LVK_CATALOGUE_USETEX=0/1 to force either); the two render slightly differently."""
import os
import re
import shutil

import matplotlib

from .util import STYLE


class _Colours(dict):
    def __missing__(self, role):
        raise KeyError(f"colour role '{role}' is not in style/colours.txt: {sorted(self)}")


def _load_colours():
    out = _Colours()
    for line in (STYLE / "colours.txt").read_text().splitlines():
        m = re.match(r"^\s*([A-Za-z_]\w*)\s*:\s*(#[0-9a-fA-F]{6})\b", line)
        if m:
            out[m.group(1)] = m.group(2)
    return out


C = _load_colours()


def usetex():
    v = os.environ.get("LVK_CATALOGUE_USETEX")
    return shutil.which("latex") is not None if v is None else v == "1"


def use_style(tex=None):
    import matplotlib.pyplot as plt
    matplotlib.use("Agg")
    plt.style.use(STYLE / "ja-v1.5.mplstyle")
    tex = usetex() if tex is None else tex
    plt.rcParams["text.usetex"] = tex
    if tex:
        plt.rcParams["text.latex.preamble"] = r"\usepackage{amsmath,amssymb}"
    else:
        plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10", "DejaVu Serif"], "mathtext.fontset": "cm",
                             "axes.formatter.use_mathtext": True})
    plt.rcParams["figure.facecolor"] = "w"
    return plt
