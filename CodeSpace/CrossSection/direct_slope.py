"""Origin-constrained log transfer; calibration uses training endpoints only."""

import numpy as np

from .direct_templates import FACTORS


def fit_log_slope(raw, moments, nominal_support):
    """GLS with a shared noisy 1x log denominator, no sign constraint.

    moments: training endpoint [sumw,sumw2] per (factor,truth bin), before
    division by the produced cohort (which is identical across factors).
    nominal_support is frozen before delete-block resampling.
    """
    one = list(FACTORS).index(1.)
    x = (FACTORS - 1)[:, None]
    s, s2 = moments[:, 0], moments[:, 1]
    n = np.divide(s*s, s2, out=np.zeros_like(s), where=s2 > 0)
    ok = np.isfinite(raw) & (raw > 0) & (n > 0)
    used = nominal_support & (x != 0)
    valid = (nominal_support[one] & ok[one] & np.all(~used | ok, axis=0) &
             (used & (x < 0)).any(axis=0) & (used & (x > 0)).any(axis=0))
    w = np.where(used & ok, n, 0)
    y = np.log(np.where(used & ok, raw, 1))

    # C = diag(1/n_f) + 11'/n_1; center the normal equations using the
    # rank-one inverse. The shared-reference term must not be counted 31 times.
    total = w.sum(axis=0) + n[one]
    xbar = np.divide((w*x).sum(axis=0), total, out=np.zeros_like(total), where=total > 0)
    num = (w*(x-xbar)*y).sum(axis=0)
    den = (w*(x-xbar)**2).sum(axis=0) + n[one]*xbar**2
    slope = np.divide(num, den, out=np.full_like(num, np.nan), where=valid & (den > 0))
    with np.errstate(over="ignore", under="ignore"):
        weights = np.exp(x*slope)
    weights[~(nominal_support & np.isfinite(weights) & (weights > 0))] = np.nan
    weights[one] = np.where(nominal_support[one] & ok[one], 1., np.nan)
    return weights, slope
