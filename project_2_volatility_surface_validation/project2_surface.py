"""Interpolate the observed SPX smiles and audit the implied call-price grid."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
from collections import defaultdict
from datetime import date
from math import exp, isclose, log
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
from scipy.interpolate import PchipInterpolator

from shared.pricing import black_scholes
from project_2_volatility_surface_validation.project2_implied_volatility import DEFAULT_DATE, choose_smiles, rows, write


HERE = Path(__file__).resolve().parent
PRICE_TOL = 1e-9
SLOPE_TOL = 1e-7
VARIANCE_TOL = 1e-10


def load_smiles(path, day):
    groups = defaultdict(list)
    for row in rows(path):
        expiry = date.fromisoformat(row["expiry"])
        days = int(row["days_to_expiry"])
        iv, k, strike, forward = (float(row[name]) for name in
                                  ("iv_mid", "log_moneyness", "strike", "forward"))
        if (date.fromisoformat(row["date"]) != day or days != (expiry - day).days
                or days <= 0 or not np.isfinite([iv, k, strike, forward]).all()
                or min(iv, strike, forward) <= 0 or not isclose(k, log(strike / forward), abs_tol=1e-10)):
            raise ValueError(f"Invalid saved smile row for expiry {expiry}.")
        groups[row["root"], expiry].append(dict(root=row["root"], expiry=expiry,
                                               days_to_expiry=days, k=k, iv=iv))
    selected = choose_smiles(groups)
    if len(selected) < 2:
        raise ValueError("At least two usable expiry slices are needed.")
    if len({s[0]["expiry"] for s in selected}) != len(selected):
        raise ValueError("The selected set contains different roots for the same expiry.")
    for smile in selected:
        smile.sort(key=lambda row: row["k"])
        if np.any(np.diff([row["k"] for row in smile]) <= 0):
            raise ValueError(f"Duplicate log-moneyness for {smile[0]['expiry']}.")
    return selected


def surface(smiles, strike_points, days):
    lower = max(smile[0]["k"] for smile in smiles)
    upper = min(smile[-1]["k"] for smile in smiles)
    if not lower < 0 < upper:
        raise ValueError("The common strike range must extend to both sides of the forward.")
    k = np.linspace(lower, upper, strike_points)
    maturities = np.array([smile[0]["days_to_expiry"] for smile in smiles])
    expiry_variance = np.array([
        PchipInterpolator([row["k"] for row in smile],
                          np.square([row["iv"] for row in smile]) * dte / 365,
                          extrapolate=False)(k)
        for smile, dte in zip(smiles, maturities)
    ])
    variance = np.column_stack([
        np.interp(days, maturities, expiry_variance[:, column])
        for column in range(len(k))
    ])
    if not np.isfinite(variance).all() or np.any(variance <= 0):
        raise ValueError("The interpolated total variance contains invalid values.")
    iv = np.sqrt(variance / (days[:, None] / 365))
    # With forward and discount factor both normalised to one, price is C/(D F).
    calls, _ = black_scholes(1, np.exp(k)[None, :], days[:, None] / 365, False, 0, 0, iv)
    return k, variance, iv, calls


def check_grid(k, days, variance, calls):
    strike = np.exp(k)
    slopes = np.diff(calls, axis=1) / np.diff(strike)
    # Convexity is a statement about strike K/F rather than log strike.
    return {
        "Call bounds": (np.maximum(1 - strike, 0) - PRICE_TOL > calls)
                       | (calls > 1 + PRICE_TOL),
        "Strike monotonicity or slope bound": (slopes > SLOPE_TOL)
                                               | (slopes < -1 - SLOPE_TOL),
        "Strike convexity": np.diff(slopes, axis=1) < -SLOPE_TOL,
        "Calendar total variance": np.diff(variance, axis=0) < -VARIANCE_TOL,
    }


def violation_locations(checks, k, days):
    locations = []
    for name, failed in checks.items():
        for i, j in zip(*np.where(failed)):
            last_j = j + (2 if name == "Strike convexity"
                          else int(name == "Strike monotonicity or slope bound"))
            end_day = i + int(name == "Calendar total variance")
            locations.append(dict(check=name, from_days=days[i], to_days=days[end_day],
                                  from_log_moneyness=k[j], to_log_moneyness=k[last_j]))
    return locations


def draw(smiles, day, k, days, iv, checks, output):
    paper, ink, muted = "#F3F7FA", "#132742", "#475A70"
    fig = plt.figure(figsize=(12.5, 8), facecolor=paper)
    fig.text(.08, .93, "The SPX implied volatility surface", fontsize=28, color=ink, weight="bold")
    fig.text(.08, .88, f"{day:%d %B %Y}  •  {len(smiles)} observed expiries  •  "
             "Interpolation within shared strike coverage", fontsize=11, color=muted)
    ax = fig.add_axes([.09, .17, .53, .61], facecolor=paper)
    image = ax.contourf(k, days, iv, levels=18, cmap="viridis")
    for smile in smiles:
        dte = smile[0]["days_to_expiry"]
        ax.axhline(dte, color="white", lw=.75, alpha=.75, ls="--")
    ax.axvline(0, color="white", alpha=.85, ls=":")
    ax.set(xlabel="Log strike relative to the forward", ylabel="Calendar days to expiry")
    cax = fig.add_axes([.635, .17, .015, .61])
    scale = fig.colorbar(image, cax=cax, format=PercentFormatter(1))
    scale.set_label("Annualised implied volatility")

    rail = fig.add_axes([.76, .17, .20, .61], facecolor=paper)
    rail.axis("off")
    rail.text(0, 1.00, "Grid checks", fontsize=15, weight="bold", color=ink, va="top")
    labels = ("Call price bounds", "Strike monotonicity and slope", "Calls convex in strike",
              "Calendar total variance")
    for i, (label, mask) in enumerate(zip(labels, checks.values())):
        failures = int(mask.sum())
        rail.text(0, .83 - i * .20, label, fontsize=10, color=muted)
        rail.text(0, .756 - i * .20, "PASS" if not failures else f"{failures:,} violations",
                  fontsize=15, weight="bold", color="#08715C" if not failures else "#A44812")
    fig.text(.08, .06, "Dashed lines show the observed expiries. Checks apply to the sampled grid.",
             fontsize=10, color=muted)
    for suffix in ("png", "pdf"):
        fig.savefig(output / f"spx_volatility_surface.{suffix}", dpi=210, facecolor=paper)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--date", type=date.fromisoformat, default=DEFAULT_DATE)
    args = parser.parse_args()
    base = _ROOT / "project_2_volatility_surface_validation" / "results" / "project2_smiles" / str(args.date)
    output = _ROOT / "project_2_volatility_surface_validation" / "results" / "project2_surface" / str(args.date)
    try:
        smiles = load_smiles(base / "implied_volatility.csv", args.date)
        dtes = [smile[0]["days_to_expiry"] for smile in smiles]
        days = np.arange(min(dtes), max(dtes) + 1)
        k, variance, iv, calls = surface(smiles, 301, days)
        checks = check_grid(k, days, variance, calls)
        violations = violation_locations(checks, k, days)
        output.mkdir(parents=True, exist_ok=True)
        write(output / "surface_grid.csv", [
            dict(days_to_expiry=day, log_moneyness=strike, strike_over_forward=exp(strike),
                 total_variance=variance[i, j], implied_volatility=iv[i, j],
                 normalised_call_price=calls[i, j])
            for i, day in enumerate(days) for j, strike in enumerate(k)])
        write(output / "grid_checks.csv", [
            dict(check=name, tested=mask.size, violations=int(mask.sum()))
            for name, mask in checks.items()])
        if violations:
            write(output / "violations.csv", violations)
        else:
            (output / "violations.csv").write_text(
                "check,from_days,to_days,from_log_moneyness,to_log_moneyness\n", encoding="utf-8")
        draw(smiles, args.date, k, days, iv, checks, output)
        lines = [
            "# SPX surface pilot", "",
            f"Snapshot: {args.date}. Expiries used: "
            + ", ".join(f"{smile[0]['expiry']} ({smile[0]['root']})" for smile in smiles) + ".",
            f"Domain: {days[0]}–{days[-1]} days and log-strike/forward {k[0]:.4f} to {k[-1]:.4f}.",
            "Total variance is fitted within each expiry using shape-preserving cubic interpolation "
            "and interpolated linearly across expiries at fixed log-moneyness. "
            "The domain is restricted to common observed strike coverage.",
            "", "| Check | Grid comparisons | Violations |", "| --- | ---: | ---: |",
            *[f"| {name} | {mask.size:,} | {int(mask.sum()):,} |" for name, mask in checks.items()],
            "", "Call-price checks use strike divided by forward and prices divided by discounted "
            "forward. Calendar checks use nondecreasing total variance at fixed log-moneyness "
            "under the proportional-carry convention. Tolerances are 1e-9 for prices, "
            "1e-7 for strike slopes and 1e-10 for total variance.",
            "", "These are sampled-grid diagnostics. They do not certify absence of arbitrage "
            "between grid points or outside the observed domain. This interpolation is a "
            "baseline for validation before differentiating the surface for local volatility.",
        ]
        (output / "report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
        print("\n".join(lines[6:12]))
        print(f"Open {output / 'spx_volatility_surface.png'}")
    except (OSError, ValueError, ArithmeticError, KeyError) as error:
        parser.exit(1, f"Surface pilot stopped: {error}\n")


if __name__ == "__main__":
    main()
