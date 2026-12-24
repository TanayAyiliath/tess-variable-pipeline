"""Measure periods for a list of stars.

    python run_pipeline.py examples/first_targets.csv --sectors 6 32 33 --plots

The list needs tic_id, ra, dec, tmag and sector_cam_ccd ("6:1-1;32:1-2" means camera 1, CCD 1 in
sector 6 and camera 1, CCD 2 in sector 32). Writes periods.csv in the results folder.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd

import classify
import download
import periodogram

NEEDED = ["tic_id", "ra", "dec", "tmag", "sector_cam_ccd"]


def run_sector(star, sector, cam_ccd, cutouts, plots=None, detrend_order=2):
    """Measure one star in one sector. A failure goes in the status column and never stops the run."""
    out = dict(tic_id=int(star["tic_id"]), sector=int(sector), status="ok")
    try:
        ap = download.aperture_for_tmag(star["tmag"])
        path = download.download_cutout(star["tic_id"], star["ra"], star["dec"], sector, cam_ccd, cutouts)
        t, cube, err, quality, xy = download.read_cutout(path)
        f, e, sky = download.aperture_lightcurve(cube, err, xy, *ap)
        t, f, e = download.clean_lightcurve(t, f, e, quality, sky)
        f = download.detrend(t, f, detrend_order)
        grid = periodogram.period_grid(t)
        r = periodogram.best_period(t, f, grid)
        out |= r | dict(n_points=len(t), amplitude=classify.amplitude(f), label=classify.classify_rotation(r, np.ptp(t)))
        if plots is not None:
            import plot
            Path(plots).mkdir(parents=True, exist_ok=True)
            plot.summary_plot(t, f, grid, periodogram.lomb_scargle(t, f, grid), r, f"TIC {out['tic_id']}, sector {sector}",
                              Path(plots) / f"tic{out['tic_id']}_s{int(sector):04d}.png")
    except Exception as exc:
        out["status"] = f"failed: {type(exc).__name__}: {exc}"[:200]
    return out


def make_jobs(targets, sectors, *options):
    jobs = []
    for star in targets.to_dict("records"):
        for sector, cam_ccd in dict(item.split(":") for item in star["sector_cam_ccd"].split(";")).items():
            if not sectors or int(sector) in sectors:
                jobs.append((star, int(sector), cam_ccd, *options))
    return jobs


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("targets", type=Path)
    ap.add_argument("--sectors", type=int, nargs="*", default=[], help="default: every sector listed for the star")
    ap.add_argument("--cutouts", type=Path, default=Path("cutouts"))
    ap.add_argument("--results", type=Path, default=Path("results"))
    ap.add_argument("--detrend-order", type=int, default=2, help="order of the polynomial trend, 0 for none")
    ap.add_argument("--plots", action="store_true")
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args(argv)
    targets = pd.read_csv(a.targets)
    missing = [c for c in NEEDED if c not in targets]
    if missing:
        ap.error(f"{a.targets} lacks the columns {missing}")
    jobs = make_jobs(targets, a.sectors, a.cutouts, a.results / "plots" if a.plots else None, a.detrend_order)
    if not jobs:
        ap.error("no star in the list has any of these sectors")
    rows = []
    with ProcessPoolExecutor(a.workers, mp_context=get_context("spawn")) as pool:
        for r in pool.map(run_sector, *zip(*jobs)):
            rows.append(r)
            print(f"[{len(rows)}/{len(jobs)}] TIC {r['tic_id']} sector {r['sector']}:",
                  f"{r['period']:.2f} d, {r['label']}" if r["status"] == "ok" else r["status"], flush=True)
    a.results.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(a.results / "periods.csv", index=False)


if __name__ == "__main__":
    main()
