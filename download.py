"""Get pixels for one star in one sector and turn them into a clean light curve.

The aperture sizes, the sky estimate and the scattered light cut follow TESSExtractor
(Serna et al. 2026, arXiv:2608.25113).
"""
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.stats import sigma_clip
from astropy.wcs import WCS
from photutils.aperture import CircularAperture

S3_CUBE = "s3://stpubdata/tess/public/mast/tess-s{sector:04d}-{cam_ccd}-cube.fits"


def aperture_for_tmag(tmag):
    """Aperture radius, inner and outer sky radius in pixels: Table 1 of the TESSExtractor paper."""
    if not np.isfinite(tmag):
        raise ValueError("tmag must be a finite number")
    radius = 3.0 if tmag <= 9 else 2.5 if tmag <= 11 else 2.0 if tmag <= 13 else 1.5
    return radius, radius + 1, radius + 2


def download_cutout(tic_id, ra, dec, sector, cam_ccd, outdir, size=11):
    """Save a cutout from MAST's public image cubes and return its path. Needs no account."""
    from astrocut import cube_cut
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    path = outdir / f"tic{int(tic_id)}_s{int(sector):04d}.fits"
    if not path.exists():
        part = path.with_suffix(".part")
        cube_cut(S3_CUBE.format(sector=int(sector), cam_ccd=cam_ccd), f"{ra} {dec}", size,
                 target_pixel_file=part.name, output_path=str(outdir), threads=6)
        part.replace(path)                  # a stopped download never leaves half a file
    return path


def read_cutout(path):
    """Return time, flux cube, flux error cube, quality and the star's (x, y), counted from 0."""
    with fits.open(path) as h:
        d, hdr = h[1].data, h[1].header
        x, y = (float(v) for v in WCS(h[2].header).all_world2pix(hdr["RA_OBJ"], hdr["DEC_OBJ"], 0))
        return (np.array(d["TIME"], float), np.array(d["FLUX"], float),
                np.array(d["FLUX_ERR"], float), np.array(d["QUALITY"], int), (x, y))


def aperture_lightcurve(cube, cube_err, xy, radius, r_in, r_out):
    """Return sky-subtracted flux, its error and the sky per pixel, one value per frame.

    The sky is the mode of the ring, estimated as 3 x median - 2 x mean.
    Frames with missing or empty pixels become NaN.
    """
    weight = CircularAperture(xy, radius).to_mask(method="exact").to_image(cube.shape[1:])
    if weight is None or not np.isclose(weight.sum(), np.pi * radius**2, rtol=1e-3):
        raise ValueError("the aperture runs off the cutout")
    yy, xx = np.indices(cube.shape[1:])
    r = np.hypot(xx - xy[0], yy - xy[1])
    ring = cube[:, (r >= r_in) & (r <= r_out)]
    sky = 3 * np.median(ring, axis=1) - 2 * ring.mean(axis=1)
    flux = (cube * weight).sum(axis=(1, 2)) - sky * weight.sum()
    err = np.sqrt((cube_err**2 * weight).sum(axis=(1, 2)))
    bad = ~np.isfinite(cube).all(axis=(1, 2)) | ~cube.any(axis=(1, 2))
    flux[bad] = err[bad] = sky[bad] = np.nan
    return flux, err, sky


def clean_lightcurve(time, flux, flux_err, quality, sky, sky_percentile=95, sigma=5):
    """Return time, flux and error in time order, with median flux 1.

    Removes flagged frames, frames with the brightest sky, and outliers.
    """
    time, flux, flux_err, quality, sky = map(np.asarray, (time, flux, flux_err, quality, sky))
    ok = (quality == 0) & np.isfinite(time) & np.isfinite(flux) & np.isfinite(sky)
    if ok.sum() < 2:
        raise ValueError("no good frames")
    ok &= sky <= np.percentile(sky[ok], sky_percentile)
    t, f, e = time[ok], flux[ok], flux_err[ok]
    med = np.median(f)
    if not med > 0:
        raise ValueError("median flux is not positive: the sky was over-subtracted or the star is too faint")
    keep = ~np.ma.getmaskarray(sigma_clip(f, sigma=sigma, maxiters=3))
    order = np.argsort(t[keep])
    return t[keep][order], f[keep][order] / med, e[keep][order] / med


def detrend(time, flux, order=2):
    """Divide out a polynomial in time. Order 0 only divides by the median."""
    if order == 0:
        return flux / np.median(flux)
    x = 2 * (time - time.min()) / np.ptp(time) - 1
    return flux / np.polyval(np.polyfit(x, flux, order), x)
