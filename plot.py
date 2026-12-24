"""Draw the check plot for one star and sector."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from periodogram import phase_fold


def summary_plot(time, flux, periods, power, result, title, path, p_ref=None):
    """Save the light curve, periodogram and folded light curve side by side."""
    fig, ax = plt.subplots(1, 3, figsize=(15, 4), layout="constrained")
    ax[0].plot(time, flux, ".", ms=2, color="#2a5d8f")
    ax[0].set(xlabel="Time (BTJD, days)", ylabel="Normalised flux", title=title)
    ax[1].semilogx(periods, power, color="#2a5d8f", lw=1)
    ax[1].axvline(result["period"], color="#c4511d", ls="--", label=f"Measured {result['period']:.2f} d")
    if p_ref is not None and np.isfinite(p_ref):
        ax[1].axvline(p_ref, color="#444", ls=":", label=f"Published {p_ref:.2f} d")
    ax[1].set(xlabel="Period (days)", ylabel="Lomb-Scargle power")
    ax[1].legend(frameon=False)
    ph = phase_fold(time, result["period"])
    ax[2].plot(np.r_[ph, ph + 1], np.r_[flux, flux], ".", ms=2, color="#2a5d8f")
    ax[2].set(xlabel="Phase", ylabel="Normalised flux", title=f"Folded at {result['period']:.2f} d")
    fig.savefig(path, dpi=130)
    plt.close(fig)
