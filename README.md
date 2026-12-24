# tess-variable-pipeline

Measures the rotation periods of young stars from TESS images. Spots on a star's surface move in and out of view as it turns, so its brightness rises and falls once per rotation.

![Light curve, periodogram and folded light curve of TIC 50792972](examples/tic50792972_s0006.png)

*TIC 50792972 in sector 6. This code finds 1.70 d, the same as Serna et al. (2024).*

## Quick start

Needs Python 3.10 or later.

```
pip install -r requirements.txt
python -m pytest
python run_pipeline.py examples/first_targets.csv --sectors 6 --plots
```

The last command downloads a small cutout per star from MAST's public cloud storage (no account needed), then writes `results/periods.csv` and one plot per star.

To use your own stars, give a CSV with `tic_id`, `ra`, `dec`, `tmag` and `sector_cam_ccd`. For example, `6:1-1;32:1-2` means camera 1, CCD 1 in sector 6 and camera 1, CCD 2 in sector 32.

## How it works

| Step | File | Method |
|---|---|---|
| Pixels to light curve | `download.py` | Aperture sized by brightness, with the sky measured in a ring around it. Flagged frames, the 5% of frames with the brightest sky and 5 sigma outliers are removed. |
| Slow trends | `download.py` | A quadratic in time is divided out. |
| Period | `periodogram.py` | Lomb-Scargle periodogram from 0.1 d to half the time span. |
| Label | `classify.py` | `periodic`, `uncertain` or `not_periodic`, from the height of the peak and its place in the search range. |
| Plot | `plot.py` | Light curve, periodogram and folded light curve. |

The aperture sizes, sky estimate and bright sky cut follow TESSExtractor (Serna et al. 2026).

## Does it work?

Periods measured by this code, compared with published ones in the same sector. A match is within 10%. Only published periods below 10 d are compared.

| Sample | Light curves labelled `periodic` | Match | Expected by chance |
|---|---|---|---|
| Orion stars in Serna et al. (2024) | 60 | 53 (88%) | 14% |
| Random stars in the TARS catalogue | 56 | 41 (73%) | 6% |

The TARS row is the fairer test, because the quadratic trend was chosen for doing best on the Orion stars. [results/validation.md](results/validation.md) has the full tables and how to repeat them.

## Limits

- It suits stars with large brightness changes. Of 300 random TARS light curves, only 61 were labelled `periodic`.
- Of 300 stars near Orion with no TARS period, 22 were labelled `periodic`. Some may be real, but treat a single clear label with care.
- Both catalogues use the same TESS images as this code. Agreement shows that the measurement repeats, not that the period is a rotation.
- One sector lasts about 27 days, so periods longer than about 13 days cannot be found.
- One TESS pixel covers 21 arcseconds, so light from neighbouring stars can mix in. The code does not check for this.
- The false alarm probability assumes independent noise, which makes it far too optimistic for stars that vary slowly.

## References

- Serna et al. (2024), source of the Orion periods: [arXiv:2403.07505](https://arxiv.org/abs/2403.07505)
- Serna et al. (2026), TESSExtractor: [arXiv:2608.25113](https://arxiv.org/abs/2608.25113)
- Boyle, Bouma & Mann (2026), TARS: [arXiv:2603.05586](https://arxiv.org/abs/2603.05586), data at [Zenodo](https://doi.org/10.5281/zenodo.19917941)

The code and tests were written with Claude (Anthropic).
