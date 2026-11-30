"""Matplotlib set-up and small pattern helpers shared by the validation plots."""
import os

import numpy as np


def setup():
    """Select the non-interactive Agg backend (unless MPLBACKEND is set) and return pyplot."""
    import matplotlib
    if not os.environ.get("MPLBACKEND"):
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def hpbw(x, power):
    """Full width at half maximum of a sampled linear power pattern `power(x)` (same unit as x), by linear
    interpolation of the -3 dB crossings either side of the peak. A peak at the first sample means a pattern
    symmetric about x[0], so twice the right-hand crossing is returned. None if the pattern never falls below -3 dB."""
    x = np.asarray(x, dtype=float)
    p = np.asarray(power, dtype=float)
    p = p / p.max()
    i0 = int(np.argmax(p))

    def cross(i, j):                      # between samples i (above half) and j (below half)
        return x[i] + (p[i] - 0.5) / (p[i] - p[j]) * (x[j] - x[i])

    right = next((k for k in range(i0 + 1, len(p)) if p[k] < 0.5), None)
    if right is None:
        return None
    xr = cross(right - 1, right)
    if i0 == 0:
        return 2.0 * (xr - x[0])
    left = next((k for k in range(i0 - 1, -1, -1) if p[k] < 0.5), None)
    if left is None:
        return None
    return xr - cross(left + 1, left)


def savefig(fig, path, dpi=150):
    """Save `fig` to `path` (creating the folder) and close it."""
    folder = os.path.dirname(os.fspath(path))
    if folder:
        os.makedirs(folder, exist_ok=True)
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    import matplotlib.pyplot as plt
    plt.close(fig)
