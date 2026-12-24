"""End to end on a real cutout: TIC 50792972, sector 6. Serna et al. (2024) give 1.70 d."""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import periodogram
import plot
import run_pipeline
import validate

DATA = Path(__file__).parent / "data"
STAR = dict(tic_id=50792972, ra=83.174846, dec=-5.656673, tmag=12.2985, sector_cam_ccd="6:1-1;32:1-2")


def test_period_matches_paper():
    r = run_pipeline.run_sector(STAR, 6, "1-1", DATA)
    assert r["status"] == "ok" and r["label"] == "periodic" and r["period"] == pytest.approx(1.70, rel=0.03)


def test_bad_star_is_recorded_and_does_not_stop():
    r = run_pipeline.run_sector(STAR | dict(tmag=float("nan")), 6, "1-1", DATA)
    assert r["status"].startswith("failed") and r["tic_id"] == 50792972


def test_plot_is_written(tmp_path):
    t = np.linspace(0, 20, 500)
    f = 1 + 0.05 * np.sin(2 * np.pi * t / 3)
    p = periodogram.period_grid(t)
    out = tmp_path / "x.png"
    plot.summary_plot(t, f, p, periodogram.lomb_scargle(t, f, p), periodogram.best_period(t, f, p), "x", out, p_ref=3.0)
    assert out.stat().st_size > 5000


def test_command_line(tmp_path):
    pd.DataFrame([STAR]).to_csv(tmp_path / "t.csv", index=False)
    run_pipeline.main([str(tmp_path / "t.csv"), "--sectors", "6", "--cutouts", str(DATA), "--results", str(tmp_path), "--workers", "1"])
    d = pd.read_csv(tmp_path / "periods.csv")
    assert len(d) == 1 and d.sector[0] == 6


def test_missing_columns_are_refused(tmp_path):
    (tmp_path / "t.csv").write_text("tic_id\n1\n")
    with pytest.raises(SystemExit):
        run_pipeline.main([str(tmp_path / "t.csv")])


def test_validation_counts():
    ours = pd.DataFrame(dict(tic_id=[1, 1, 2, 3], sector=[6, 32, 6, 6], period=[2.0, 4.0, 5.0, np.nan], label=["periodic", "periodic", "uncertain", None]))
    ref = pd.DataFrame(dict(tic_id=[1, 1, 2, 3, 9], sector=[6, 32, 6, 6, 6], period=[2.1, 2.0, 12.0, 3.0, 1.0]))
    d, table = validate.compare(ours, ref)
    assert d.verdict.tolist() == ["match", "double", "failed"] and table.loc["all", "all"] == 3
