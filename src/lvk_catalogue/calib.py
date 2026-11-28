"""The calibration prior from an LVK envelope file, as bilby reads it (speed-limit src/speedlimit/calib.py,
envelope_prior; used only where the release has no analytic recalib_* priors)."""
import numpy as np
from scipy.interpolate import InterpolatedUnivariateSpline


def envelope_prior(env, f_lo, f_hi, n=10, correction="data"):
    """env: (N, 7) [f, median amp, median phase, 16% amp, 16% phase, 84% amp, 84% phase] (LVK file / release)
    -> dict(mu_A, sig_A, mu_P, sig_P) at the n nodes (bilby CalibrationPriorDict.from_envelope_file)"""
    e = np.asarray(env, float).T
    lf = np.log(e[0])
    if correction == "data":
        mA, mP = 1 / e[1] - 1, -e[2]
        sA, sP = np.abs(1 / e[3] - 1 / e[5]) / 2, np.abs(e[6] - e[4]) / 2
    else:
        mA, mP = e[1] - 1, e[2]
        sA, sP = np.abs(e[5] - e[3]) / 2, np.abs(e[6] - e[4]) / 2
    ln = np.linspace(np.log(f_lo), np.log(f_hi), n)
    sp = lambda y: InterpolatedUnivariateSpline(lf, y)(ln)  # noqa: E731
    SIG_FLOOR = 1e-3        # some release envelopes begin with a zero-width row: that node is then effectively fixed
    return dict(mu_A=sp(mA), sig_A=np.maximum(np.abs(sp(sA)), SIG_FLOOR), mu_P=sp(mP), sig_P=np.maximum(np.abs(sp(sP)), SIG_FLOOR),
                f_lo=f_lo, f_hi=f_hi, n=n)
