"""Compare periods.csv with published periods, sector by sector.

    python validate.py results/periods.csv --reference examples/serna2024_periods.csv
    python validate.py results/periods.csv --tars tars_table_2.feather

A reference file needs tic_id, sector and period. TARS table 2 (Boyle, Bouma & Mann 2026) comes from
https://doi.org/10.5281/zenodo.19917941. It holds only stars with an accepted period, and only the
sectors that were used.
"""
import argparse
from pathlib import Path

import pandas as pd

import classify


def read_tars(path):
    t = pd.read_feather(path, columns=["TICID", "sectors", "sector_periods"])
    t = pd.DataFrame(dict(tic_id=t.TICID, sector=t.sectors.str.split(","), period=t.sector_periods.str.split(",")))
    return t.explode(["sector", "period"]).astype({"sector": int, "period": float})


def compare(measured, reference, p_max=10.0):
    """Join on star and sector, and count verdicts for each label. Reference periods from p_max up are left out."""
    ref = reference[reference.period < p_max].rename(columns={"period": "published"})
    d = measured.merge(ref, on=["tic_id", "sector"])
    if "label" not in d:
        d["label"] = "failed"
    d["label"] = d.label.fillna("failed")
    d["verdict"] = [classify.compare_periods(p, r) if p > 0 else "failed" for p, r in zip(d.period, d.published)]
    return d, pd.crosstab(d.label, d.verdict, margins=True, margins_name="all")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("periods", type=Path)
    which = ap.add_mutually_exclusive_group(required=True)
    which.add_argument("--reference", type=Path)
    which.add_argument("--tars", type=Path)
    a = ap.parse_args(argv)
    reference = read_tars(a.tars) if a.tars else pd.read_csv(a.reference)
    print(compare(pd.read_csv(a.periods), reference)[1].to_string())


if __name__ == "__main__":
    main()
