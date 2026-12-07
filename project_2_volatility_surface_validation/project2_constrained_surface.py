"""Fit a convex, calendar-ordered SPX call-price surface on a bounded domain."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
from datetime import date
from math import exp
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, csr_matrix, vstack

from shared.pricing import black_scholes
from project_2_volatility_surface_validation.project2_implied_volatility import DEFAULT_DATE, rows, write
from project_2_volatility_surface_validation.project2_surface import check_grid, draw, load_smiles, surface, violation_locations


HERE = Path(__file__).resolve().parent
PRICE_SCALE = 10000
SPREAD_TOL_POINTS = 1e-5


def observations(path, smiles, strike_grid, rate):
    positions = {(s[0]["root"], s[0]["expiry"].isoformat()): i for i, s in enumerate(smiles)}
    observations = []
    for row in rows(path):
        key = (row["root"], row["expiry"])
        if key not in positions:
            continue
        strike, forward, bid, ask = (float(row[key]) for key in ("strike", "forward", "bid", "ask"))
        ratio = strike / forward
        if ratio < strike_grid[0] - 1e-12 or ratio > strike_grid[-1] + 1e-12:
            continue
        ratio = np.clip(ratio, strike_grid[0], strike_grid[-1])
        discount = exp(-rate * int(row["days_to_expiry"]) / 365)
        discount_forward = discount * forward
        put_adjustment = discount * (forward - strike) if row["right"] == "PUT" else 0.
        observations.append(dict(
            expiry=row["expiry"], root=row["root"], maturity_index=positions[key],
            strike=strike, strike_over_forward=ratio, right=row["right"],
            quoted_bid=bid, quoted_ask=ask, discount_forward=discount_forward,
            put_adjustment=put_adjustment))
    if {row["maturity_index"] for row in observations} != set(range(len(smiles))):
        raise ValueError("Every selected expiry needs quotes inside the common strike range.")
    return observations


def fit_calls(strike, count, quotes):
    """Lexicographic LP: minimise spread breaches, then distance to midpoints."""
    width = len(strike)
    nodes = count * width
    size = nodes + 2 * len(quotes)
    row_ids, column_ids, coefficients, rhs = [], [], [], []
    spreads = np.zeros(size)
    midpoint = np.zeros(size)

    def constrain(terms, limit):
        for column, value in terms.items():
            row_ids.append(len(rhs))
            column_ids.append(column)
            coefficients.append(value)
        rhs.append(limit)

    dx = np.diff(strike)
    for expiry in range(count):
        offset = expiry * width
        for j, step in enumerate(dx):
            a, b = offset + j, offset + j + 1
            constrain({a: -1, b: 1}, 0)
            constrain({a: 1, b: -1}, PRICE_SCALE * step)
        for j, (left, right) in enumerate(zip(dx[:-1], dx[1:])):
            a = offset + j
            # Adjacent secant slopes must be nondecreasing.
            constrain({a: -right / (left + right), a + 1: 1,
                       a + 2: -left / (left + right)}, 0)
        if expiry:
            for j in range(width):
                constrain({offset + j - width: 1, offset + j: -1}, 0)

    for i, quote in enumerate(quotes):
        j = np.clip(np.searchsorted(strike, quote["strike_over_forward"]) - 1, 0, width - 2)
        weight = (quote["strike_over_forward"] - strike[j]) / dx[j]
        a = quote["maturity_index"] * width + j
        fit = {a: 1 - weight, a + 1: weight}
        complement = {key: -value for key, value in fit.items()}
        factor = PRICE_SCALE / quote["discount_forward"]
        bid = (quote["quoted_bid"] + quote["put_adjustment"]) * factor
        ask = (quote["quoted_ask"] + quote["put_adjustment"]) * factor
        mid = (bid + ask) / 2
        outside, absolute = nodes + i, nodes + len(quotes) + i
        weight = 1 / max((ask - bid) / 2, 0.05 * factor)
        spreads[outside] = midpoint[absolute] = weight
        constrain({**fit, outside: -1}, ask)
        constrain({**complement, outside: -1}, -bid)
        constrain({**fit, absolute: -1}, mid)
        constrain({**complement, absolute: -1}, -mid)

    matrix = coo_matrix((coefficients, (row_ids, column_ids)),
                        shape=(len(rhs), size)).tocsr()
    bounds = [(float(PRICE_SCALE * max(0, 1 - k)), PRICE_SCALE) for k in strike] * count
    bounds += [(0, None)] * (2 * len(quotes))
    settings = dict(bounds=bounds, method="highs",
                    options={"primal_feasibility_tolerance": 1e-9,
                             "dual_feasibility_tolerance": 1e-9})
    stage_one = linprog(spreads, A_ub=matrix, b_ub=rhs, **settings)
    if not stage_one.success:
        raise ValueError(f"Spread minimisation failed: {stage_one.message}")
    stage_two = linprog(midpoint, A_ub=vstack((matrix, csr_matrix(spreads)), format="csr"),
                        b_ub=[*rhs, max(0, stage_one.fun) + 1e-6], **settings)
    if not stage_two.success:
        raise ValueError(f"Midpoint fit failed: {stage_two.message}")
    return stage_two.x[:nodes].reshape(count, width) / PRICE_SCALE, stage_one.fun


def call_implied_variance(strike, days, calls):
    """Vectorised Black inversion in total variance, including intrinsic value."""
    strike = strike[None, :]
    intrinsic = np.maximum(1 - strike, 0)
    if np.any(calls < intrinsic - 1e-9) or np.any(calls >= 1 - 1e-10):
        raise ValueError("Fitted calls lie outside the finite-variance inversion domain.")
    dt = days[:, None] / 365
    lower = np.full(calls.shape, 1e-16)
    upper = np.full(calls.shape, 100.)
    for _ in range(48):
        mid = (lower + upper) / 2
        prices = black_scholes(1., strike, dt, False, 0., 0., np.sqrt(mid / dt))[0]
        lower, upper = np.where(prices < calls, mid, lower), np.where(prices < calls, upper, mid)
    return np.where(calls <= intrinsic + 1e-13, 0, (lower + upper) / 2)


def quote_errors(quotes, strike, fitted):
    for quote in quotes:
        value = np.interp(quote["strike_over_forward"], strike, fitted[quote["maturity_index"]])
        value = value * quote["discount_forward"] - quote["put_adjustment"]
        bid, ask = quote["quoted_bid"], quote["quoted_ask"]
        outside = max(0., bid - value, value - ask)
        yield dict(root=quote["root"], expiry=quote["expiry"], strike=quote["strike"],
                   right=quote["right"], bid=bid, ask=ask, fitted_price=value,
                   outside_spread_points=outside, inside_spread=outside <= SPREAD_TOL_POINTS)


def run(day, rate, source, output):
    smiles = load_smiles(source, day)
    maturities = np.array([smile[0]["days_to_expiry"] for smile in smiles])
    days = np.arange(maturities[0], maturities[-1] + 1)
    k, old_variance, _, old_calls = surface(smiles, 301, days)
    strike = np.exp(k)
    quotes = observations(source, smiles, strike, rate)
    fitted, minimum = fit_calls(strike, len(maturities), quotes)
    calls = np.column_stack([np.interp(days, maturities, column) for column in fitted.T])
    variance = call_implied_variance(strike, days, calls)
    iv = np.sqrt(variance / (days[:, None] / 365))
    checks = check_grid(k, days, variance, calls)
    baseline = check_grid(k, days, old_variance, old_calls)
    errors = list(quote_errors(quotes, strike, fitted))
    inside = sum(row["inside_spread"] for row in errors)
    max_outside = max(row["outside_spread_points"] for row in errors)
    output.mkdir(parents=True, exist_ok=True)
    write(output / "quote_fit.csv", errors)
    write(output / "grid_checks.csv", [
        dict(check=name, tested=mask.size, baseline_violations=int(baseline[name].sum()),
             constrained_violations=int(mask.sum())) for name, mask in checks.items()])
    write(output / "surface_grid.csv", [
        dict(days_to_expiry=day, log_moneyness=x, strike_over_forward=strike[j],
             total_variance=variance[i, j], implied_volatility=iv[i, j],
             normalised_call_price=calls[i, j])
        for i, day in enumerate(days) for j, x in enumerate(k)])
    violations = violation_locations(checks, k, days)
    if violations:
        write(output / "violations.csv", violations)
    else:
        (output / "violations.csv").write_text(
            "check,from_days,to_days,from_log_moneyness,to_log_moneyness\n", encoding="utf-8")
    draw(smiles, day, k, days, iv, checks, output)
    for suffix in ("png", "pdf"):
        (output / f"spx_volatility_surface.{suffix}").replace(
            output / f"spx_constrained_surface.{suffix}")
    lines = [
        "# Constrained SPX call-price surface", "",
        f"Snapshot {day}. Annual discount rate {rate:.2%}. "
        f"{len(errors):,} eligible quotes within the shared domain.",
        f"Inside spreads: {inside:,} / {len(errors):,} ({inside/len(errors):.2%}). "
        f"Largest outside-spread adjustment: {max_outside:.4f} SPX points.",
        f"Minimum total weighted spread breach: {minimum:.6g} "
        "(weights use half-spread, with a 0.05 SPX point floor).",
        "",
        "| Grid check | Original surface | Constrained surface |", "| --- | ---: | ---: |",
        *[f"| {name} | {int(baseline[name].sum()):,} | {int(mask.sum()):,} |"
          for name, mask in checks.items()],
        "",
        "A linear program fits normalised call prices on a shared strike grid. "
        "Puts are converted to calls via parity using the saved forward. "
        "It minimises outside-spread adjustments, then midpoint deviations. "
        "Strike bounds, slopes, convexity and calendar ordering are imposed at the knots. "
        "Piecewise linear interpolation preserves these properties on the fitted domain. "
        "The audit reports sampled-grid results and its original baseline for comparison.",
        "",
        "This price surface has slope changes at strike knots and is unsuitable for direct "
        "Dupire differentiation. Smooth, constrained repricing and derivative stability "
        "are later validation steps. The quote analysis uses the pilot's screened quotes "
        "within the shared domain.",
    ]
    (output / "report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines[2:12]))
    print(f"Report: {output / 'report.md'}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--date", type=date.fromisoformat, default=DEFAULT_DATE)
    parser.add_argument("--rate", type=float, default=.04,
                        help="Annual discount rate, matching the observed-smile run.")
    args = parser.parse_args()
    if not np.isfinite(args.rate):
        parser.error("The discount rate must be finite.")
    try:
        run(args.date, args.rate,
            _ROOT / "project_2_volatility_surface_validation" / "results" / "project2_smiles" / str(args.date) / "implied_volatility.csv",
            _ROOT / "project_2_volatility_surface_validation" / "results" / "project2_constrained" / str(args.date))
    except (OSError, ValueError, ArithmeticError, KeyError) as error:
        parser.exit(1, f"Constrained fit stopped: {error}\n")


if __name__ == "__main__":
    main()
