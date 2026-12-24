import numpy as np
import pytest

import classify

GOOD = dict(period=4.0, power=0.6, fap=1e-20, at_edge=False)


@pytest.mark.parametrize("p, ref, want", [(5.0, 5.2, "match"), (2.5, 5.0, "half"), (10.1, 5.0, "double"), (7.0, 5.0, "different")])
def test_compare(p, ref, want):
    assert classify.compare_periods(p, ref) == want


@pytest.mark.parametrize("change, want", [
    ({}, "periodic"), ({"at_edge": True}, "not_periodic"), ({"fap": 0.01}, "not_periodic"),
    ({"power": 0.1}, "uncertain"), ({"period": 13.0}, "uncertain")])
def test_classify(change, want):
    assert classify.classify_rotation(GOOD | change, time_span=22) == want


def test_amplitude_ignores_one_flare():
    f = np.linspace(0.9, 1.1, 1001)
    f[3] = 50
    assert classify.amplitude(f) == pytest.approx(0.18, abs=0.002)


def test_sectors_agree():
    assert classify.sectors_agree([4.5, 4.7, 4.6])
    assert not classify.sectors_agree([2.86, 1.42])
    assert not classify.sectors_agree([4.5])
