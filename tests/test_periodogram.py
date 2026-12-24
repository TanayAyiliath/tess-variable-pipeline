import numpy as np
import pytest

import periodogram


def fake(period, span=22.0, amp=0.03, noise=0.01, seed=0):
    """A TESS-like sector: 30-minute points with a gap in the middle."""
    rng = np.random.default_rng(seed)
    t = np.arange(0, span, 1 / 48)
    t = t[(t < 8) | (t > 10)]
    return t, 1 + amp * np.sin(2 * np.pi * t / period) + rng.normal(0, noise, len(t))


def test_grid():
    t = np.linspace(100, 120, 50)
    p = periodogram.period_grid(t)
    f = 1 / p
    assert p[0] == pytest.approx(10) and p[-1] == pytest.approx(0.1)
    assert np.allclose(np.diff(f), np.diff(f)[0]) and np.diff(f)[0] <= 1 / (10 * 20) * 1.01


@pytest.mark.parametrize("period", [0.5, 1.7, 4.5, 8.0])
def test_finds_known_period(period):
    t, f = fake(period)
    r = periodogram.best_period(t, f, periodogram.period_grid(t))
    assert r["period"] == pytest.approx(period, rel=0.03)
    assert r["fap"] < 1e-4 and not r["at_edge"]
    assert 0 < r["period_width"] < 0.5 * period
    assert abs(r["period"] - period) < r["period_width"]


def test_noise_is_not_significant():
    rng = np.random.default_rng(3)
    t = np.arange(0, 22, 1 / 48)
    r = periodogram.best_period(t, 1 + rng.normal(0, 0.01, len(t)), periodogram.period_grid(t))
    assert r["fap"] > 0.01


def test_trend_is_marked_as_edge():
    t = np.arange(0, 22, 1 / 48)
    assert periodogram.best_period(t, 1 + 0.01 * t, periodogram.period_grid(t))["at_edge"]


def test_power_matches_best():
    t, f = fake(3)
    p = periodogram.period_grid(t)
    power = periodogram.lomb_scargle(t, f, p)
    assert len(power) == len(p)
    assert p[np.argmax(power)] == pytest.approx(periodogram.best_period(t, f, p)["period"])


def test_fold():
    assert periodogram.phase_fold([10, 11, 12.5, 14], 2.0) == pytest.approx([0, 0.5, 0.25, 0])
    assert periodogram.phase_fold([9], 2.0, t0=10) == pytest.approx([0.5])
