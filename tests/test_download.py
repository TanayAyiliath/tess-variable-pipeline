from pathlib import Path

import numpy as np
import pytest

import download

SAMPLE = Path(__file__).parent / "data" / "tic50792972_s0006.fits"


@pytest.mark.parametrize("tmag, radius", [(8, 3.0), (9, 3.0), (9.01, 2.5), (11, 2.5), (13, 2.0), (13.01, 1.5), (16, 1.5)])
def test_aperture_limits(tmag, radius):
    assert download.aperture_for_tmag(tmag) == (radius, radius + 1, radius + 2)


def test_aperture_rejects_nan():
    with pytest.raises(ValueError):
        download.aperture_for_tmag(float("nan"))


def test_aperture_removes_a_flat_sky():
    # one 1000-count star spread over 3x3 pixels on a sky of 50 counts per pixel
    im = np.full((15, 15), 50.0)
    im[6:9, 6:9] += 1000 / 9
    cube = np.stack([im, im])
    flux, err, bkg = download.aperture_lightcurve(cube, np.ones_like(cube), (7.0, 7.0), 2.5, 3.5, 4.5)
    assert bkg == pytest.approx([50, 50])
    assert flux == pytest.approx([1000, 1000], rel=0.01)
    assert err == pytest.approx(np.sqrt(np.pi * 2.5**2), rel=0.01)


def test_frame_with_missing_pixels_is_nan():
    cube = np.full((2, 15, 15), 50.0)
    cube[1, 7, 7] = np.nan
    flux, _, _ = download.aperture_lightcurve(cube, np.ones_like(cube), (7.0, 7.0), 1.5, 2.5, 3.5)
    assert np.isfinite(flux[0]) and np.isnan(flux[1])


def noisy_star(n=400):
    rng = np.random.default_rng(1)
    t = np.linspace(0, 20, n)
    return t, 200 + rng.normal(0, 1, n), np.ones(n), np.zeros(n, int), np.linspace(10, 11, n)


def test_clean_drops_flags_outliers_and_bright_sky():
    t, f, e, q, b = noisy_star()
    q[5], f[50], f[60], b[70] = 128, 1000, np.nan, 500
    t2, f2, e2 = download.clean_lightcurve(t, f, e, q, b)
    assert not set(t[[5, 50, 60, 70]]) & set(t2)
    assert 0.90 * len(t) < len(t2) <= 0.95 * len(t) + 1
    assert np.median(f2) == pytest.approx(1, abs=0.001)
    assert np.median(e2) == pytest.approx(1 / 200, rel=0.01)
    assert np.all(np.diff(t2) > 0)


def test_clean_rejects_negative_star():
    t, f, e, q, b = noisy_star()
    with pytest.raises(ValueError):
        download.clean_lightcurve(t, f - 400, e, q, b)


def test_detrend():
    t = np.linspace(0, 20, 500)
    wave = 1 + 0.05 * np.sin(2 * np.pi * t / 3)
    assert np.std(download.detrend(t, wave * (1 + 0.02 * t), 1) - wave) < 0.01
    assert download.detrend(t, 7 * wave, 0) == pytest.approx(wave / np.median(wave))


@pytest.mark.skipif(not SAMPLE.exists(), reason="sample cutout is not here")
def test_read_real_cutout():
    t, cube, err, q, (x, y) = download.read_cutout(SAMPLE)
    assert cube.shape == err.shape == (len(t), 11, 11) and len(q) == len(t)
    assert abs(x - 5) < 1 and abs(y - 5) < 1            # the star sits near the middle, counted from 0
    row, col = np.unravel_index(np.argmax(np.median(cube, axis=0)[2:9, 2:9]), (7, 7))
    assert abs(col + 2 - x) <= 1 and abs(row + 2 - y) <= 1


def test_aperture_off_the_cutout_is_refused():
    cube = np.full((2, 11, 11), 50.0)
    with pytest.raises(ValueError):
        download.aperture_lightcurve(cube, cube, (0.0, 5.0), 2.5, 3.5, 4.5)
