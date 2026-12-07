"""Separate strike and expiry resolution effects, with and without smoothing."""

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
import numpy as np

from project_2_volatility_surface_validation.project2_constrained_surface import observations
from project_2_volatility_surface_validation.project2_implied_volatility import DEFAULT_DATE, write
from project_2_volatility_surface_validation.project2_regularised_fit import fit
from project_2_volatility_surface_validation.project2_surface import load_smiles


HERE = Path(__file__).resolve().parent
SETTINGS = {"baseline": (12, 1), "strike finer": (20, 1),
            "expiry finer": (12, 2), "both finer": (20, 2)}
COMPARISONS = [("Strike only", "baseline", "strike finer"),
               ("Expiry only", "baseline", "expiry finer"),
               ("Both coordinates", "baseline", "both finer"),
               ("Strike at finer expiry resolution", "expiry finer", "both finer"),
               ("Expiry at finer strike resolution", "strike finer", "both finer")]


def price_metrics(quotes, item):
    bid = np.array([q["quoted_bid"] for q in quotes])
    ask = np.array([q["quoted_ask"] for q in quotes])
    error = np.abs(item["prices"] - (bid+ask)/2)
    return dict(inside=int(np.count_nonzero(item["outside"] <= 1e-5)),
                quotes=len(quotes), max_breach=float(item["outside"].max()),
                midpoint_mae=float(error.mean()),
                weighted_midpoint_error=float(np.sum(error/np.maximum((ask-bid)/2, .05))),
                violations=sum(int(mask.sum()) for mask in item["checks"].values()))


def comparison(left, right, mask):
    valid = mask & np.isfinite(left["local"]) & np.isfinite(right["local"])
    difference = np.where(valid, 100*np.abs(left["local"]-right["local"]), np.nan)
    values = difference[valid]
    return difference, dict(compared=int(valid.sum()), core=int(mask.sum()),
                            median=float(np.median(values)) if values.size else "",
                            p95=float(np.quantile(values, .95)) if values.size else "")


def figure(maps, metrics, output, day):
    labels = [name for name, _, _ in COMPARISONS[:3]]
    values = [entry["p95"] for entry in metrics if entry["comparison"] in labels]
    top = max([value for value in values if value != ""] or [1])
    fig, axes = plt.subplots(2, 3, figsize=(13.8, 7.5), sharex=True, sharey=True,
                             layout="constrained", facecolor="#F3F7FA")
    fig.suptitle(f"How sensitive is local volatility?   {day:%d %B %Y}",
                 fontsize=23, weight="bold", color="#132742")
    for i, mode in enumerate(("original objective", "regularised")):
        for j, label in enumerate(labels):
            strike, days, difference = maps[mode, label]
            ax = axes[i, j]
            ax.set_facecolor("#DAE3ED")
            heat = ax.pcolormesh(np.log(strike), days, np.ma.masked_invalid(difference),
                                 vmin=0, vmax=max(top, 1e-6), cmap="magma", shading="auto")
            ax.set_title(f"{mode.capitalize()} · {label.lower()}", fontsize=11, weight="bold")
            check = next(row for row in metrics if row["mode"] == mode and row["comparison"] == label)
            if check["p95"] != "":
                ax.text(.04, .92, f"95th percentile: {check['p95']:.2f} pts",
                        transform=ax.transAxes, fontsize=9, color="#132742",
                        bbox=dict(facecolor="white", alpha=.85, edgecolor="none", pad=3))
            if i:
                ax.set_xlabel("Log strike / forward")
        axes[i, 0].set_ylabel("Calendar days to expiry")
    bar = fig.colorbar(heat, ax=axes, shrink=.87, pad=.025, extend="max")
    bar.set_label("Absolute local-volatility change (volatility points)")
    for suffix in ("png", "pdf"):
        fig.savefig(output / f"spx_local_volatility_sensitivity.{suffix}", dpi=190)
    plt.close(fig)


def run(day, rate, budget, source, output):
    smiles = load_smiles(source, day)
    lower = max(smile[0]["k"] for smile in smiles)
    upper = min(smile[-1]["k"] for smile in smiles)
    if not lower < 0 < upper:
        raise ValueError("The shared strike range must extend to both sides of the forward.")
    dte = np.array([s[0]["days_to_expiry"] for s in smiles])
    days = np.arange(dte[0], dte[-1]+1)
    strike = np.linspace(np.exp(lower), np.exp(upper), 301)
    q = observations(source, smiles, strike, rate)
    xrank = np.linspace(0, 1, len(strike))[None, :]
    trank = np.linspace(0, 1, len(days))[:, None]
    core = (xrank >= .1) & (xrank <= .9) & (trank >= .1) & (trank <= .9)
    output.mkdir(parents=True, exist_ok=True)
    maps, fit_rows, comparison_rows = {}, [], []
    modes = {}
    for mode, limit in (("original objective", None), ("regularised", budget)):
        fitted = {label: fit(f"{mode}, {label}", segments, q, dte/365, strike, days,
                             midpoint_budget=limit) for label, segments in SETTINGS.items()}
        modes[mode] = fitted
        for label, item in fitted.items():
            fit_rows.append(dict(mode=mode, fit=label, strike_segments=SETTINGS[label][0],
                                 expiry_segments=SETTINGS[label][1], **price_metrics(q, item)))
    for label, left, right in COMPARISONS:
        common = core.copy()
        for fitted in modes.values():
            common &= np.isfinite(fitted[left]["local"]) & np.isfinite(fitted[right]["local"])
        for mode, fitted in modes.items():
            difference, metrics = comparison(fitted[left], fitted[right], common)
            metrics["core"] = int(core.sum())
            maps[mode, label] = (strike, days, difference)
            comparison_rows.append(dict(mode=mode, comparison=label, **metrics))

    write(output/"fit_quality.csv", fit_rows)
    write(output/"local_volatility_sensitivity.csv", comparison_rows)
    figure(maps, comparison_rows, output, day)
    lines = [
        "# SPX surface validation", "",
        f"{day}. {len(q):,} quotes. Annual discount rate {rate:.2%}.",
        f"Regularised fits preserve the minimum weighted bid–ask breach and allow "
        f"up to {budget:.0%} additional weighted absolute midpoint error versus the same "
        "knot setup. Roughness is measured by mean absolute spline coefficients of "
        "third strike and second maturity derivatives on unit-length coordinates.",
        "", "| Objective | Resolution change | Compared interior points | Median | 95th percentile |",
        "| --- | --- | ---: | ---: | ---: |"]
    for row in comparison_rows:
        median = f"{row['median']:.2f}" if row["median"] != "" else "unavailable"
        p95 = f"{row['p95']:.2f}" if row["p95"] != "" else "unavailable"
        lines.append(f"| {row['mode']} | {row['comparison']} | {row['compared']:,}/{row['core']:,} | "
                     f"{median} | {p95} |")
    lines += ["", "Changes are absolute differences in annualised local volatility, "
              "in percentage points. Each original/regularised comparison uses the same valid points. The outer 10% of each coordinate is excluded. "
              "The maps share one colour scale, capped at the largest plotted 95th percentile.",
              "", "| Objective | Fit | Inside bid–ask | Largest breach (SPX points) | Grid violations |",
              "| --- | --- | ---: | ---: | ---: |"]
    for row in fit_rows:
        lines.append(f"| {row['mode']} | {row['fit']} | {row['inside']:,}/{row['quotes']:,} | "
                     f"{row['max_breach']:.4f} | {row['violations']:,} |")
    lines += ["", "The report measures sensitivity on one date over the bounded quote domain. "
              "It does not select a production local-volatility model or validate extrapolation."]
    (output/"report.md").write_text("\n".join(lines)+"\n", encoding="utf-8")
    print("\n".join(lines[5:]))
    print(f"Report: {output / 'report.md'}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--date", type=date.fromisoformat, default=DEFAULT_DATE)
    parser.add_argument("--rate", type=float, default=.04)
    parser.add_argument("--midpoint-budget", type=float, default=.10)
    args = parser.parse_args()
    if not np.isfinite(args.rate) or not np.isfinite(args.midpoint_budget) or args.midpoint_budget < 0:
        parser.error("Use a finite discount rate and a finite, nonnegative midpoint budget.")
    try:
        run(args.date, args.rate, args.midpoint_budget,
            _ROOT / "project_2_volatility_surface_validation" / "results" / "project2_smiles"/str(args.date)/"implied_volatility.csv",
            _ROOT / "project_2_volatility_surface_validation" / "results" / "project2_validation"/str(args.date))
    except (OSError, ValueError, ArithmeticError, KeyError) as error:
        parser.exit(1, f"Validation stopped: {error}\n")


if __name__ == "__main__":
    main()
