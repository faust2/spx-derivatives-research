"""Fit smooth constrained SPX call prices and compare their Dupire derivatives."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
from datetime import date
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
from scipy.interpolate import BSpline
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack, eye, kron, vstack

from project_2_volatility_surface_validation.project2_constrained_surface import PRICE_SCALE, observations, call_implied_variance
from project_2_volatility_surface_validation.project2_implied_volatility import DEFAULT_DATE, write
from project_2_volatility_surface_validation.project2_surface import load_smiles, check_grid


HERE = Path(__file__).resolve().parent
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


def solve(quotes, maturities, xbasis, tbasis):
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
    coeff = second.x[:nx*nt].reshape(nt, nx) / PRICE_SCALE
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


def fit(label, segments, quotes, maturities, strike, days):
    print(f"Fitting {label} spline...", flush=True)
    xb = basis(strike[0], strike[-1], segments[0])
    tb = basis(maturities[0], maturities[-1], segments[1])
    coeff, prices, outside = solve(quotes, maturities, xb, tb)
    calls, gradient, curvature, local_vol = evaluate(xb, tb, coeff, strike, days/365)
    variance = call_implied_variance(strike, days, calls)
    checks = check_grid(np.log(strike), days, variance, calls)
    return dict(label=label, segments=segments, coeff=coeff, xb=xb, tb=tb, prices=prices,
                outside=outside, implied=np.sqrt(variance/(days[:,None]/365)),
                local=local_vol, gradient=gradient, curvature=curvature, checks=checks)


def plot(fits, strike, days, core, output):
    base, fine = fits
    local = base["local"]
    difference = 100 * np.abs(local - fine["local"])
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.9), layout="constrained")
    fig.patch.set_facecolor("#F3F7FA")
    fig.suptitle("From implied volatility to local volatility", fontsize=23, weight="bold", color="#132742")
    for ax, values, title, cmap, percent in (
        (axes[0], base["implied"], "Implied volatility", "viridis", True),
        (axes[1], local, "Dupire local volatility · baseline", "viridis", True),
        (axes[2], np.where(core, difference, np.nan), "Sensitivity to knot spacing", "magma", False),
    ):
        masked = np.ma.masked_invalid(values)
        ax.set_facecolor("#E1E8EE")
        if masked.count():
            image = ax.pcolormesh(np.log(strike), days, masked, shading="auto", cmap=cmap)
            cb = fig.colorbar(image, ax=ax, format=PercentFormatter(1) if percent else None)
            cb.set_label("Annualised volatility" if percent else "Absolute difference (volatility points)")
        ax.set_title(title, fontsize=11, weight="bold")
        ax.set_xlabel("Log strike / forward")
        ax.axvline(0, color="white", ls=":", lw=1)
    axes[0].set_ylabel("Calendar days to expiry")
    axes[2].text(.02, .98, "Interior only", transform=axes[2].transAxes, va="top", fontsize=9)
    for suffix in ("png", "pdf"):
        fig.savefig(output / f"spx_smooth_surface.{suffix}", dpi=200)
    plt.close(fig)


def run(day, rate, source, output):
    smiles = load_smiles(source, day)
    lower = max(smile[0]["k"] for smile in smiles)
    upper = min(smile[-1]["k"] for smile in smiles)
    if not lower < 0 < upper:
        raise ValueError("The shared strike range must extend to both sides of the forward.")
    dte = np.array([s[0]["days_to_expiry"] for s in smiles])
    days = np.arange(dte[0], dte[-1] + 1)
    strike = np.linspace(np.exp(lower), np.exp(upper), 301)
    quotes = observations(source, smiles, strike, rate)
    fits = [fit(label, segments, quotes, dte/365, strike, days)
            for label, segments in (("baseline", (12, 1)), ("finer knots", (20, 2)))]
    base, fine = fits
    # Avoid the outer 10% in each coordinate for the sensitivity summary.
    xrank = np.linspace(0, 1, len(strike))
    trank = np.linspace(0, 1, len(days))
    core = ((trank[:, None] >= .1) & (trank[:, None] <= .9)
            & (xrank[None, :] >= .1) & (xrank[None, :] <= .9))
    paired = core & np.isfinite(base["local"]) & np.isfinite(fine["local"])
    delta = 100 * np.abs(base["local"] - fine["local"])[paired]
    output.mkdir(parents=True, exist_ok=True)
    write(output / "quote_fit.csv", [
        dict(fit=item["label"], expiry=q["expiry"], root=q["root"], strike=q["strike"],
             right=q["right"], bid=q["quoted_bid"], ask=q["quoted_ask"], fitted_price=price,
             outside_spread_points=outside)
        for item in fits for q, price, outside in zip(quotes, item["prices"], item["outside"])])
    write(output / "spline_coefficients.csv", [
        dict(fit=item["label"], time_index=i, strike_index=j, coefficient=value)
        for item in fits for i,row in enumerate(item["coeff"]) for j,value in enumerate(row)])
    write(output / "spline_knots.csv", [
        dict(fit=item["label"], coordinate=coord, knot_index=i, value=value)
        for item in fits for coord, basis_object in (("strike_over_forward",item["xb"]),("years",item["tb"]))
        for i,value in enumerate(basis_object.t)])
    write(output / "derivative_grid.csv", [
        dict(days_to_expiry=day, strike_over_forward=x, baseline_implied_vol=base["implied"][i,j],
             baseline_call_time_derivative=base["gradient"][i,j],
             baseline_call_strike_curvature=base["curvature"][i,j],
             baseline_local_vol=base["local"][i,j], finer_local_vol=fine["local"][i,j],
             comparison_interior=bool(core[i,j]))
        for i,day in enumerate(days) for j,x in enumerate(strike)])
    plot(fits, strike, days, core, output)
    lines = ["# Smooth constrained SPX surface", "",
             f"Snapshot: {day}. Selected expiries: "
             + ", ".join(str(s[0]["expiry"]) for s in smiles) + ".",
             f"{len(quotes):,} quotes. Constant annual discount rate: {rate:.2%}.", "",
             "| Fit | Quotes inside spread | Largest breach (SPX points) | Grid violations |",
             "| --- | ---: | ---: | ---: |"]
    for item in fits:
        inside = np.count_nonzero(item["outside"] <= 1e-5)
        violations = sum(int(mask.sum()) for mask in item["checks"].values())
        lines.append(f"| {item['label']} | {inside:,}/{len(quotes):,} ({inside/len(quotes):.2%}) | "
                     f"{item['outside'].max():.4f} | {violations:,} |")
    lines += ["", f"Dupire local volatility comparable at {paired.sum():,}/{core.sum():,} interior points."]
    if delta.size:
        lines.append(f"Median difference: {np.median(delta):.2f} volatility points. "
                     f"95th percentile difference: {np.quantile(delta,.95):.2f} points.")
    lines += ["", "Both fits use cubic B-splines on normalised call prices, with constraints on "
              "price bounds, strike slopes, strike convexity and the maturity derivative. "
              "The baseline uses 12 strike segments and one maturity segment. "
              "The alternative uses 20 strike segments and two maturity segments.",
              "", "Dupire variance uses twice the call maturity derivative divided by squared "
              "normalised strike times call strike curvature, under the proportional-carry convention. "
              "The maturity derivative is per year. Points with curvature at or below 1e-6 "
              "or a materially negative maturity derivative are omitted.",
              "", "Knot sensitivity is a one-snapshot diagnostic. Project 3 also needs validation "
              "across dates and a treatment of maturities and strikes outside this fitted domain."]
    (output/"report.md").write_text("\n".join(lines)+"\n", encoding="utf-8")
    print("\n".join(lines[5:12]))
    print(f"Report: {output / 'report.md'}")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--date",type=date.fromisoformat,default=DEFAULT_DATE)
    parser.add_argument("--rate",type=float,default=.04)
    args=parser.parse_args()
    if not np.isfinite(args.rate):
        parser.error("The discount rate must be finite.")
    try:
        run(args.date,args.rate,_ROOT / "project_2_volatility_surface_validation" / "results" / "project2_smiles"/str(args.date)/"implied_volatility.csv",
            _ROOT / "project_2_volatility_surface_validation" / "results" / "project2_smooth"/str(args.date))
    except (OSError,ValueError,ArithmeticError,KeyError) as error:
        parser.exit(1,f"Smooth fit stopped: {error}\n")


if __name__ == "__main__":
    main()
