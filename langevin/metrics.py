"""Distances between an empirical sample and a target law."""

import numpy as np
from scipy import stats


def tv_to_normal(samples, n_bins=100, lim=5.0, scale=1.0):
    """Total variation distance between the histogram of ``samples`` and N(0, scale^2).

    Both densities are discretized on ``n_bins`` regular bins of [-lim, lim]:
    TV ~= 1/2 * sum_i |p_hist(x_i) - p_target(x_i)| * dx.
    With N samples, the Monte Carlo noise makes this estimator plateau at a
    level proportional to N^{-1/2}.
    """
    edges = np.linspace(-lim, lim, n_bins + 1)
    dx = edges[1] - edges[0]
    centers = edges[:-1] + dx / 2
    hist, _ = np.histogram(samples, bins=edges, density=True)
    target = stats.norm.pdf(centers, loc=0.0, scale=scale)
    return 0.5 * np.sum(np.abs(hist - target)) * dx
