"""Fit both models to the same daily, spread-weighted option panel."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import numpy as np
from scipy.optimize import least_squares

from shared.pricing import black_scholes, heston

INITIAL = np.array([0.04, 1.5, 0.04, 0.35, -0.6])
LOWER = [0.0025, 0.1, 0.0025, 0.03, -0.95]
UPPER = [0.64, 12.0, 0.64, 2.0, 0.95]


def fit_panel(spot, strike, years, put, bid, ask, rate, yield_rate, previous=None):
    mid = (bid + ask) / 2
    scale = np.maximum((ask - bid) / 2, 0.50)
    args = (spot, strike, years, put, rate, yield_rate)
    bs = least_squares(
        lambda x: (black_scholes(*args, x[0])[0] - mid) / scale,
        [0.2], bounds=([0.025], [1.5]))
    starts = [INITIAL]
    if previous is not None:
        starts.append(previous)
    if not bs.success:
        raise ValueError("Black–Scholes calibration failed.")
    for nodes, cutoff in ((192, 200), (384, 400), (768, 800)):
        def residual(x):
            prices, _ = heston(*args, x, nodes=nodes, cutoff=cutoff)
            return (prices - mid) / scale

        fits = [least_squares(residual, start, bounds=(LOWER, UPPER),
                              x_scale="jac", max_nfev=180) for start in starts]
        converged = [fit for fit in fits if fit.success and np.isfinite(fit.cost)]
        if not converged:
            raise ValueError("Heston surface calibration failed.")
        best = min(converged, key=lambda fit: fit.cost)
        baseline, base_delta = heston(*args, best.x, nodes=nodes, cutoff=cutoff)
        reference, ref_delta = heston(*args, best.x, nodes=nodes * 2, cutoff=cutoff * 2)
        if (np.max(np.abs(reference - baseline)) <= 0.05
                and np.max(np.abs(ref_delta - base_delta)) <= 0.002):
            bs_prices = black_scholes(*args, bs.x[0])[0]
            return bs.x[0], best.x, bs_prices, reference
        starts = [best.x]
    raise ValueError("Heston Fourier quadrature failed the price/delta refinement check.")
