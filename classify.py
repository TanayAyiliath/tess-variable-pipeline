"""Decide how far to trust a period."""
import numpy as np


def compare_periods(p, p_ref, tol=0.10):
    """Return match, half, double or different. half means that p is about half of p_ref."""
    for name, ratio in (("match", 1.0), ("half", 0.5), ("double", 2.0)):
        if abs(p / (p_ref * ratio) - 1) < tol:
            return name
    return "different"


def amplitude(flux):
    """95th minus 5th percentile."""
    lo, hi = np.percentile(flux, [5, 95])
    return float(hi - lo)


def classify_rotation(result, time_span, min_power=0.3, max_fap=1e-4):
    """Return periodic, uncertain or not_periodic for a best_period() result."""
    if result["at_edge"] or result["fap"] > max_fap:
        return "not_periodic"
    if result["power"] < min_power or result["period"] > time_span / 2:
        return "uncertain"
    return "periodic"


def sectors_agree(periods, tol=0.10):
    """True if there are at least two periods and all lie within tol of their median."""
    p = np.asarray(periods, float)
    return len(p) > 1 and bool(np.all(np.abs(p / np.median(p) - 1) < tol))
