# Accuracy check

Run on 24 December 2026 with the default settings. A match is within 10% of the published period for the same star and sector. Half and double mean within 10% of half or twice that period. Published periods of 10 d or more are left out.

## Orion stars, against Serna et al. (2024)

49 stars, sectors 6, 32 and 33.

| Label | Match | Double | Different | Failed | All |
|---|---|---|---|---|---|
| periodic | 53 | 0 | 7 | 0 | 60 |
| uncertain | 6 | 1 | 5 | 0 | 12 |
| not_periodic | 0 | 0 | 3 | 0 | 3 |
| failed | 0 | 0 | 0 | 3 | 3 |

For the same stars, 33 of 40 `periodic` light curves match TARS.

The order of the polynomial trend was chosen on these stars, so this table is slightly favourable.

## Random stars, against TARS

300 stars drawn at random from TARS (Boyle, Bouma & Mann 2026), one sector each from sectors 1 to 39. 267 have a TARS period below 10 d in that sector.

| Label | Match | Half | Double | Different | Failed | All |
|---|---|---|---|---|---|---|
| periodic | 41 | 2 | 4 | 9 | 0 | 56 |
| uncertain | 45 | 7 | 3 | 32 | 0 | 87 |
| not_periodic | 1 | 0 | 8 | 110 | 0 | 119 |
| failed | 0 | 0 | 0 | 0 | 5 | 5 |

## Stars with no TARS period

300 stars near Orion, within 500 pc and brighter than TESS magnitude 16, in sector 6: 22 `periodic`, 100 `uncertain`, 176 `not_periodic`, 2 failed. TARS may have missed some true periods, so 22 is not a pure false alarm count.

## Matches by chance

Shuffling the published periods among the `periodic` light curves gives matches 14% of the time for Orion and 6% for the random TARS stars.

## Failures

Every failure is a star whose median flux came out below zero after the sky was subtracted.

## Repeating it

```
python run_pipeline.py your_stars.csv
python validate.py results/periods.csv --reference examples/serna2024_periods.csv
python validate.py results/periods.csv --tars tars_table_2.feather
```

TARS table 2 is on [Zenodo](https://doi.org/10.5281/zenodo.19917941).
`examples/serna2024_periods.csv` holds the published periods of the Orion stars. `examples/first_targets.csv` lists 13 of those stars, ready to run. They were picked after seeing results, so do not use them to measure accuracy.
