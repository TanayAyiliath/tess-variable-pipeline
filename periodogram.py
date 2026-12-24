"""Search a light curve for a period with the Lomb-Scargle periodogram."""
import numpy as np
from astropy.timeseries import LombScargle


def period_grid(time, p_min=0.1, p_max=None, oversample=10):
    """Trial periods in days, longest first, evenly spaced in frequency.

    The longest is half the time span by default, so that at least two cycles are seen.
    """
    span = np.ptp(time)
    p_max = span / 2 if p_max is None else p_max
    n = int(np.ceil(oversample * span * (1 / p_min - 1 / p_max))) + 1
    return 1 / np.linspace(1 / p_max, 1 / p_min, n)


def lomb_scargle(time, flux, periods):
    """Lomb-Scargle power (0 to 1) at each trial period."""
    return LombScargle(time, flux).power(1 / np.asarray(periods))


def best_period(time, flux, periods):
    """Describe the highest peak.

    period_width is half the peak's width at half its height. It is not a formal error.
    fap assumes independent noise, so it is far too optimistic for stars that vary slowly.
    """
    ls = LombScargle(time, flux)
    freq = 1 / np.asarray(periods)
    power = ls.power(freq)
    k = int(np.argmax(power))
    fap = float(ls.false_alarm_probability(power[k], minimum_frequency=freq.min(), maximum_frequency=freq.max()))
    lo = hi = k
    while lo > 0 and power[lo] > power[k] / 2:
        lo -= 1
    while hi < len(power) - 1 and power[hi] > power[k] / 2:
        hi += 1
    p = float(1 / freq[k])
    return dict(period=p, period_width=float(p**2 * abs(freq[hi] - freq[lo]) / 2), power=float(power[k]), fap=fap,
                at_edge=k in (0, len(power) - 1))


def phase_fold(time, period, t0=None):
    """Phase from 0 up to 1. Phase 0 is at t0, or at the first point."""
    time = np.asarray(time)
    t0 = time.min() if t0 is None else t0
    return ((time - t0) / period) % 1.0
