"""Shared spline fitting routines for the Project 2 sensitivity study."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import numpy as np
from scipy.interpolate import BSpline
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack, eye, kron, vstack

from project_2_volatility_surface_validation.project2_constrained_surface import PRICE_SCALE, call_implied_variance
from project_2_volatility_surface_validation.project2_surface import check_grid


DEGREE = 3
CURVATURE_FLOOR = 1e-6


def basis(lo, hi, segments):
    interior = np.linspace(lo, hi, segments + 1)[1:-1]
    knots = np.r_[np.repeat(lo, DEGREE + 1), interior, np.repeat(hi, DEGREE + 1)]
    n = len(knots) - DEGREE - 1
    return BSpline(knots, np.eye(n), DEGREE, extrapolate=False)


def derivative_map(knots, degree):
    size = len(knots) - degree - 1
    weight = degree / (knots[degree + 1:degree + size] - knots[1:size])
    return csr_matrix(np.diff(np.eye(size), axis=0) * weight[:, None])


def solve(quotes, maturities, xbasis, tbasis, *, midpoint_budget=None):
    """Minimise spread excursions, then weighted absolute distance to midpoint."""
    nx, nt = xbasis.c.shape[0], tbasis.c.shape[0]
    dx = derivative_map(xbasis.t, DEGREE)
    dxx = derivative_map(xbasis.t[1:-1], DEGREE - 1) @ dx
    dt = derivative_map(tbasis.t, DEGREE)
    dx_map = kron(eye(nt), dx, format="csr")
    hard = vstack([dx_map, -dx_map, -kron(eye(nt), dxx), -kron(dt, eye(nx))], format="csr")
    # Scale derivative constraint rows to keep the LP coefficients well conditioned.
    sizes = np.asarray(abs(hard).max(axis=1).toarray()).ravel()
    hard = hard.multiply(1 / sizes[:, None]).tocsr()
    hard_limit = np.zeros(hard.shape[0])
    n_dx = dx_map.shape[0]
    hard_limit[n_dx:2*n_dx] = PRICE_SCALE / sizes[n_dx:2*n_dx]

    x = [q["strike_over_forward"] for q in quotes]
    t = [maturities[q["maturity_index"]] for q in quotes]
    design = csr_matrix((tbasis(t)[:, :, None] * xbasis(x)[:, None, :]).reshape(len(quotes), -1))
    factor = PRICE_SCALE / np.array([q["discount_forward"] for q in quotes])
    parity = np.array([q["put_adjustment"] for q in quotes])
    bid = (np.array([q["quoted_bid"] for q in quotes]) + parity) * factor
    ask = (np.array([q["quoted_ask"] for q in quotes]) + parity) * factor
    midpoint = (bid + ask) / 2
    weight = 1 / np.maximum((ask - bid) / 2, .05 * factor)
    n = len(quotes)
    identity, zero = eye(n, format="csr"), csr_matrix((n, n))
    matrix = vstack([
        hstack([hard, csr_matrix((hard.shape[0], 2*n))]),
        hstack([design, -identity, zero]),
        hstack([-design, -identity, zero]),
        hstack([design, zero, -identity]),
        hstack([-design, zero, -identity]),
    ], format="csr")
    rhs = np.r_[hard_limit, ask, -bid, midpoint, -midpoint]
    # The Greville abscissae are the B-spline coefficients of the identity function.
    greville = [np.mean(xbasis.t[i+1:i+1+DEGREE]) for i in range(nx)]
    bounds = [(PRICE_SCALE * max(0, 1-x), PRICE_SCALE) for x in greville] * nt
    bounds += [(0, None)] * (2*n)
    spread_objective = np.r_[np.zeros(nx*nt), weight, np.zeros(n)]
    mid_objective = np.r_[np.zeros(nx*nt+n), weight]
    settings = dict(bounds=bounds, method="highs",
                    options={"primal_feasibility_tolerance": 1e-9,
                             "dual_feasibility_tolerance": 1e-9})
    first = linprog(spread_objective, A_ub=matrix, b_ub=rhs, **settings)
    if not first.success:
        raise ValueError(f"Spread minimisation failed: {first.message}")
    second = linprog(mid_objective, A_ub=vstack([matrix, csr_matrix(spread_objective)]),
                     b_ub=np.r_[rhs, max(0, first.fun)+1e-6], **settings)
    if not second.success:
        raise ValueError(f"Midpoint fitting failed: {second.message}")
    solution = second.x
    if midpoint_budget is not None:
        if not np.isfinite(midpoint_budget) or midpoint_budget < 0:
            raise ValueError("The midpoint budget must be finite and nonnegative.")
        dxxx = derivative_map(xbasis.t[2:-2], DEGREE - 2) @ dxx
        dtt = derivative_map(tbasis.t[1:-1], DEGREE - 1) @ dt
        strike_roughness = kron(eye(nt), dxxx, format="csr")
        time_roughness = kron(dtt, eye(nx), format="csr")
        # Convert both differentiation coordinates to unit domain length.
        # Penalise mean absolute derivative coefficients in each direction.
        roughness = vstack([
            strike_roughness * (xbasis.t[-1] - xbasis.t[0])**3 / strike_roughness.shape[0],
            time_roughness * (tbasis.t[-1] - tbasis.t[0])**2 / time_roughness.shape[0],
        ], format="csr")
        rough_count = roughness.shape[0]
        derivative_rows = hstack([roughness, csr_matrix((rough_count, 2*n))], format="csr")
        slack = eye(rough_count, format="csr")
        priced = vstack([matrix, csr_matrix(spread_objective), csr_matrix(mid_objective)])
        smooth_matrix = vstack([
            hstack([priced, csr_matrix((priced.shape[0], rough_count))]),
            hstack([derivative_rows, -slack]),
            hstack([-derivative_rows, -slack]),
        ], format="csr")
        smooth_limit = np.r_[rhs, max(0, first.fun) + 1e-6,
                             max(0, second.fun) * (1 + midpoint_budget) + 1e-6,
                             np.zeros(2*rough_count)]
        smooth_settings = dict(settings, bounds=bounds + [(0, None)] * rough_count)
        smooth = linprog(np.r_[np.zeros(nx*nt+2*n), np.ones(rough_count)],
                         A_ub=smooth_matrix, b_ub=smooth_limit, **smooth_settings)
        if not smooth.success:
            raise ValueError(f"Regularised fit failed: {smooth.message}")
        solution = smooth.x
    coeff = solution[:nx*nt].reshape(nt, nx) / PRICE_SCALE
    prices = (design @ coeff.ravel()) * PRICE_SCALE / factor - parity
    outside = np.maximum.reduce([np.zeros(n), bid / factor - parity - prices,
                                 prices - (ask / factor - parity)])
    return coeff, prices, outside


def evaluate(xbasis, tbasis, coeff, strike, years):
    bx, bt = xbasis(strike), tbasis(years)
    calls = bt @ coeff @ bx.T
    maturity_gradient = tbasis(years, nu=1) @ coeff @ bx.T
    strike_curvature = bt @ coeff @ xbasis(strike, nu=2).T
    valid = (strike_curvature > CURVATURE_FLOOR) & (maturity_gradient >= -1e-10)
    local_vol = np.full_like(calls, np.nan)
    local_vol[valid] = np.sqrt(
        np.maximum(2*maturity_gradient, 0)[valid]
        / (strike[None, :]**2 * np.where(valid, strike_curvature, 1))[valid])
    return calls, maturity_gradient, strike_curvature, local_vol


def fit(label, segments, quotes, maturities, strike, days, *, midpoint_budget=None):
    print(f"Fitting {label} spline...", flush=True)
    xb = basis(strike[0], strike[-1], segments[0])
    tb = basis(maturities[0], maturities[-1], segments[1])
    coeff, prices, outside = solve(quotes, maturities, xb, tb, midpoint_budget=midpoint_budget)
    calls, gradient, curvature, local_vol = evaluate(xb, tb, coeff, strike, days/365)
    variance = call_implied_variance(strike, days, calls)
    checks = check_grid(np.log(strike), days, variance, calls)
    return dict(label=label, segments=segments, coeff=coeff, xb=xb, tb=tb, prices=prices,
                outside=outside, implied=np.sqrt(variance/(days[:,None]/365)),
                local=local_vol, gradient=gradient, curvature=curvature, checks=checks)
