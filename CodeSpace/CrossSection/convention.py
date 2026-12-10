"""Measurement inputs for reco-cell forward folding (WP efficiency held fixed)."""
import numpy as np

SCHEMA = "rad_pt_ct/2"
CONVENTION = "reco_mc_no_bdt__data_over_wp_eff"


def fit_inputs(raw, stat, wp_eff):
    raw, stat, eff = (np.asarray(x, dtype=float) for x in (raw, stat, wp_eff))
    if (raw.shape != stat.shape or raw.shape != eff.shape or
            not np.all(np.isfinite(raw) & np.isfinite(stat) & np.isfinite(eff)) or
            np.any((raw <= 0) | (stat <= 0) | (eff <= 0) | (eff > 1))):
        raise ValueError("Invalid per-cell mass-fit yield, statistical error or WP efficiency")
    return raw / eff, stat / eff
