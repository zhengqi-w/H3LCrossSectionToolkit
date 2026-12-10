"""Paired, simulation-only diagnostics. No observed fitted multiplier is an input."""

import numpy as np

from .direct_templates import FACTORS

ONE = list(FACTORS).index(1.)


def reco_shape(model, held, groups):
    """Equal-cell RMS log contrasts after removing a constant per reco pT."""
    with np.errstate(invalid="ignore", divide="ignore"):
        m, h = (np.log(a/a[ONE]) for a in (model, held))
    for g in np.unique(groups):
        idx = groups == g
        for a in (m, h):
            a[:, idx] -= a[:, idx].mean(axis=1, keepdims=True)
    rms = lambda x: np.sqrt(np.mean(x*x, axis=1))
    return np.array([rms(m), rms(h), rms(m-h)])


def recovery(z, tau, t, truth):
    valid = np.isfinite(z).all(axis=0)
    if not valid.all():
        return dict(status="incomplete", missing_factors=FACTORS[~valid].tolist())
    j = list(FACTORS).index(truth)
    k, i = np.unravel_index(z.argmin(), z.shape)
    f = float(FACTORS[i])
    best = z.min()
    profile = z.min(axis=0)
    return dict(status="complete", injected_f=truth, injected_tau_ps=float(tau[t]), best_f=f,
                best_tau_ps=float(tau[k]), f_error=f-truth, tau_error_ps=float(tau[k]-tau[t]),
                distance_reduction_toward_1x=abs(truth-1)-abs(f-1),
                crossed_nominal=bool((truth-1)*(f-1) < 0),
                best_f_tau_fixed=float(FACTORS[z[t].argmin()]),
                delta_at_injected_f=float(profile[j]-best),
                chi2_1x_minus_injected_f=float(profile[ONE]-profile[j]),
                delta_at_true_pair=float(z[t,j]-best), delta_at_1x=float(profile[ONE]-best),
                tied_best_f=FACTORS[np.isclose(profile, best, rtol=0, atol=1e-9)].tolist(),
                tau_on_edge=bool(k in (0,len(tau)-1)), f_on_edge=bool(i in (0,len(FACTORS)-1)))


def numbers(values):
    return [float(v) if np.isfinite(v) else None for v in values]
