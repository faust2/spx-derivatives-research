"""Sparse finite-difference Heston solver with damped Crank–Nicolson."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import numpy as np
from scipy.interpolate import CubicSpline
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import splu

from shared.pricing import heston


def solve(spot, strike, years, put, rate, yield_rate, parameters,
          *, nx=80, nv=32, steps=80, width=1.5, vmax=0.6):
    v0, kappa, theta, xi, rho = parameters
    if not (0 < v0 < vmax and abs(np.log(spot / strike)) < width
            and years > 0 and min(nx, nv, steps) >= 4):
        raise ValueError("Contract or parameters lie outside the PDE grid.")
    x = np.linspace(-width, width, nx + 1)
    variances = np.linspace(0, vmax, nv + 1)
    ds, dv = x[1] - x[0], variances[1]
    stride = nx + 1
    rows, cols, weights = [], [], []

    # The outer spot and upper variance rows carry boundary values.
    for j, variance in enumerate(variances[:-1]):
        drift_x = rate - yield_rate - variance / 2
        drift_v = kappa * (theta - variance)
        for i in range(1, nx):
            row = j * stride + i
            diffusion_x = variance / (2 * ds**2)
            stencil = {0: -rate - 2 * diffusion_x,
                       -1: diffusion_x - drift_x / (2 * ds),
                       1: diffusion_x + drift_x / (2 * ds)}
            if j == 0:
                stencil[0] -= drift_v / dv
                stencil[stride] = drift_v / dv
            else:
                diffusion_v = xi**2 * variance / (2 * dv**2)
                mixed = rho * xi * variance / (4 * ds * dv)
                stencil[0] -= 2 * diffusion_v
                stencil.update({
                    -stride: diffusion_v - drift_v / (2 * dv),
                    stride: diffusion_v + drift_v / (2 * dv),
                    stride + 1: mixed, -stride - 1: mixed,
                    stride - 1: -mixed, -stride + 1: -mixed,
                })
            for offset, weight in stencil.items():
                rows.append(row)
                cols.append(row + offset)
                weights.append(weight)
    size = stride * (nv + 1)
    operator = coo_matrix((weights, (rows, cols)), shape=(size, size)).tocsc()
    identity = eye(size, format="csc")
    dt = years / steps
    implicit = splu(identity - dt / 2 * operator)
    explicit = identity + dt / 2 * operator
    spots = strike * np.exp(x)
    sign = -1 if put else 1
    values = np.tile(np.maximum(sign * (spots - strike), 0), nv + 1)

    def boundary(rhs, time):
        grid = rhs.reshape(nv + 1, stride)
        # Far-spot asymptotes and a semi-analytical upper-variance boundary.
        intrinsic = sign * (spots[[0, -1]] * np.exp(-yield_rate * time)
                            - strike * np.exp(-rate * time))
        grid[-1, :] = heston(spots, strike, time, put, rate, yield_rate,
                            (vmax, kappa, theta, xi, rho), nodes=256, cutoff=250)[0]
        grid[:, [0, -1]] = np.maximum(intrinsic, 0)

    for half in (1, 2):
        boundary(values, half * dt / 2)
        values = implicit.solve(values)
    for n in range(2, steps + 1):
        rhs = explicit @ values
        boundary(rhs, n * dt)
        values = implicit.solve(rhs)
    grid = values.reshape(nv + 1, stride)
    along_spot = CubicSpline(variances, grid, axis=0)(v0)
    interpolant = CubicSpline(x, along_spot)
    point = np.log(spot / strike)
    return float(interpolant(point)), float(interpolant(point, 1) / spot)


def benchmark():
    parameters = (0.04, 1.5, 0.04, 0.35, -0.65)
    rows = []
    for put, strike, years in ((False, 100, 0.5), (True, 108, 0.25)):
        args = (100, strike, years, put, 0.04, 0.015, parameters)
        reference_price, reference_delta = heston(*args, nodes=384, cutoff=400)
        for nx, nv, steps in ((60, 24, 60), (120, 48, 120), (240, 96, 240)):
            price, delta = solve(*args, nx=nx, nv=nv, steps=steps)
            rows.append(dict(right="put" if put else "call", strike=strike, years=years,
                             nx=nx, nv=nv, steps=steps,
                             reference_price=float(reference_price),
                             reference_delta=float(reference_delta), price=price, delta=delta,
                             price_error=abs(price - reference_price),
                             delta_error=abs(delta - reference_delta)))
    return rows
