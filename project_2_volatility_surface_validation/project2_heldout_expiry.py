"""Validate the SPX surface by predicting one withheld expiry per saved date."""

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

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import PchipInterpolator

from shared.pricing import black_scholes
from project_2_volatility_surface_validation.project2_constrained_surface import observations
from project_2_volatility_surface_validation.project2_implied_volatility import analyse, load_chain, rows, write
from project_2_volatility_surface_validation.project2_multidate_validation import BUDGET, RATE, bounds, sample_dates, select_smiles
from project_2_volatility_surface_validation.project2_regularised_fit import basis, evaluate, solve
from project_2_volatility_surface_validation.project2_surface import check_grid
from project_2_volatility_surface_validation.project2_constrained_surface import call_implied_variance


HERE = Path(__file__).resolve().parent
MODELS = ("Constrained spline", "Linear total variance")


def observed_forward(smile):
    forwards = {row["forward"] for row in smile}
    if len(forwards) != 1:
        raise ValueError("A training expiry has inconsistent forward values.")
    return forwards.pop()


def score(forecast, bid, ask):
    mid = (bid + ask)/2
    outside = np.maximum.reduce([bid-forecast, forecast-ask, np.zeros_like(forecast)])
    return dict(quote_count=len(mid), inside=int(np.count_nonzero(outside <= 1e-5)),
                mae=float(np.mean(np.abs(forecast-mid))),
                rmse=float(np.sqrt(np.mean((forecast-mid)**2))),
                mean_outside=float(np.mean(outside)), max_outside=float(np.max(outside)))


def test_quotes(panel, forward, lo, hi):
    records = []
    for (strike, right), quote in sorted(panel.items()):
        put = right == "PUT"
        ratio = strike/forward
        if quote is None or not lo <= ratio <= hi or put != (strike < forward):
            continue
        bid, ask = quote
        records.append((strike, put, ratio, bid, ask))
    if not records:
        raise ValueError("The omitted expiry has no eligible quotes inside the training domain.")
    strike, put, ratio, bid, ask = np.array(records).T
    return strike, put.astype(bool), ratio, bid, ask


def baseline_call(training, t, k):
    maturities = np.array([s[0]["days_to_expiry"]/365 for s in training])
    right = int(np.searchsorted(maturities, t))
    slices = []
    for idx in (right-1, right):
        smile = sorted(training[idx], key=lambda row: row["log_moneyness"])
        variance = np.square([row["iv_mid"] for row in smile])*maturities[idx]
        slices.append(PchipInterpolator([row["log_moneyness"] for row in smile],
                                        variance, extrapolate=False)(k))
    weight = (t-maturities[right-1])/(maturities[right]-maturities[right-1])
    variance = (1-weight)*slices[0] + weight*slices[1]
    if not np.isfinite(variance).all() or np.any(variance <= 0):
        raise ValueError("The linear total-variance benchmark left its supported domain.")
    return black_scholes(1., np.exp(k), t, False, 0., 0., np.sqrt(variance/t))[0]


def evaluate_day(raw, day, folder):
    smiles, _, _ = analyse(raw, day, RATE)
    _, panel, _ = select_smiles(smiles)
    # Date rule only: nearest interior date to the middle of the maturity window.
    midpoint = (panel[0][0]["days_to_expiry"] + panel[-1][0]["days_to_expiry"])/2
    held = min(panel[1:-1], key=lambda s: (abs(s[0]["days_to_expiry"]-midpoint),
                                           s[0]["days_to_expiry"]))
    training = [smile for smile in panel if smile is not held]
    expiry, dte = held[0]["expiry"], held[0]["days_to_expiry"]
    t = dte/365
    maturities = np.array([s[0]["days_to_expiry"]/365 for s in training])
    forward = exp(np.interp(t, maturities, np.log([observed_forward(s) for s in training])))
    discount = exp(-RATE*t)
    lo, hi = bounds(training)
    grid = np.linspace(np.exp(lo), np.exp(hi), 301)
    folder.mkdir(parents=True, exist_ok=True)
    fit_path = folder/"training_quotes.csv"
    write(fit_path, [quote for smile in training for quote in smile])
    train_quotes = observations(fit_path, training, grid, RATE)
    xb, tb = basis(grid[0], grid[-1], 12), basis(maturities[0], maturities[-1], 2)
    coeff, _, outside = solve(train_quotes, maturities, xb, tb, midpoint_budget=BUDGET)

    days = np.arange(training[0][0]["days_to_expiry"], training[-1][0]["days_to_expiry"]+1)
    calls, _, _, _ = evaluate(xb, tb, coeff, grid, days/365)
    variance = call_implied_variance(grid, days, calls)
    checks = check_grid(np.log(grid), days, variance, calls)
    grid_violations = sum(int(mask.sum()) for mask in checks.values())

    chains, _ = load_chain(raw, day)
    strike, put, ratio, bid, ask = test_quotes(chains[held[0]["root"], expiry],
                                               forward, grid[0], grid[-1])
    # Clip only roundoff at the training-domain endpoints.
    k = np.clip(np.log(ratio), lo, hi)
    spline = xb(ratio) @ coeff.T @ tb(t)
    benchmark = baseline_call(training, t, k)
    detail, summary = [], []
    for model, normal_call in zip(MODELS, (spline, benchmark)):
        prices = discount*(normal_call*forward + np.where(put, strike-forward, 0))
        for K, is_put, b, a, p in zip(strike, put, bid, ask, prices):
            detail.append(dict(date=str(day), expiry=str(expiry), model=model, strike=K,
                               right="PUT" if is_put else "CALL", bid=b, ask=a, prediction=p))
        summary.append(dict(date=str(day), expiry=str(expiry), days_to_expiry=dte, model=model,
                            training_expiries=len(training), estimated_forward=forward,
                            training_quotes=len(train_quotes),
                            training_inside=int(np.count_nonzero(outside <= 1e-5)),
                            spline_grid_violations=grid_violations, **score(prices, bid, ask)))
    write(folder/"heldout_predictions.csv", detail)
    temporary = folder/"result.partial"
    write(temporary, summary)
    temporary.replace(folder/"result.csv")
    return summary


def draw(results, output):
    by_day = {}
    for row in results:
        by_day.setdefault(row["date"], {})[row["model"]] = row
    days = sorted(by_day)
    x = np.arange(len(days))
    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(10.6, 7.4), layout="constrained",
                             facecolor="#F3F7FA")
    fig.suptitle("Can the SPX surface price an unseen expiry?", fontsize=22,
                 weight="bold", color="#132742")
    for offset, color, model in ((-.17,"#075C9F",MODELS[0]),(.17,"#A44812",MODELS[1])):
        values = [by_day[day][model] for day in days]
        axes[0].bar(x+offset, [float(row["rmse"]) for row in values], .32,
                    color=color, label=model)
        axes[1].bar(x+offset, [100*int(row["inside"])/int(row["quote_count"])
                             for row in values], .32, color=color)
    axes[0].set_ylabel("Midpoint RMSE (SPX points)")
    axes[0].legend(frameon=False)
    axes[1].set_ylabel("Predictions within spread (%)")
    axes[1].set_ylim(0, 105)
    axes[1].set_xticks(x, [f"{day}\n{by_day[day][MODELS[0]]['days_to_expiry']} days to expiry"
                          for day in days])
    for ax in axes:
        ax.set_facecolor("#F3F7FA")
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#DCE5ED")
        ax.spines[["top","right","left"]].set_visible(False)
    for suffix in ("png","pdf"):
        fig.savefig(output/f"spx_heldout_expiry.{suffix}", dpi=190)
    plt.close(fig)


def report(output, results, status):
    write(output/"date_status.csv", status)
    completed = sum(row["status"] == "completed" for row in status)
    lines = ["# SPX held-out expiry validation", "",
             f"Completed {completed} of {len(status)} dates.", "",
             "| Snapshot | Omitted expiry | Model | Inside spread | RMSE | Mean outside spread |",
             "| --- | --- | --- | ---: | ---: | ---: |"]
    for row in results:
        lines.append(f"| {row['date']} | {row['expiry']} | {row['model']} | "
                     f"{row['inside']}/{row['quote_count']} | {float(row['rmse']):.2f} | "
                     f"{float(row['mean_outside']):.2f} |")
    if results:
        write(output/"heldout_summary.csv", results)
        draw(results, output)
        lines += ["", "| Model | Pooled inside spread | Pooled RMSE |",
                  "| --- | ---: | ---: |"]
        for model in MODELS:
            subset = [row for row in results if row["model"] == model]
            count = sum(int(row["quote_count"]) for row in subset)
            pooled = np.sqrt(sum(int(row["quote_count"])*float(row["rmse"])**2
                                 for row in subset)/count)
            lines.append(f"| {model} | {sum(int(row['inside']) for row in subset):,}/{count:,} | "
                         f"{pooled:.2f} |")
    lines += ["", "One interior expiry per date is omitted, nearest the midpoint of the "
              "original maturity window. Panel availability and eligibility are screened "
              "as in the multi-date validation. Neither omitted option prices nor the omitted "
              "expiry's observed parity forward enter the forecasts. Both models use the same "
              "log-linearly interpolated forward from adjacent training expiries.",
              "", "The spline uses 12 strike segments, two expiry segments, and the prior "
              "10% weighted midpoint-error budget. The benchmark interpolates total "
              "variance linearly between adjacent expiry smiles. The comparisons use "
              "screened out-of-the-money quotes inside the training strike domain. "
              "Errors are in SPX points. This is validation across expiry on the same snapshot."]
    (output/"report.md").write_text("\n".join(lines)+"\n", encoding="utf-8")
    print("\n".join(lines[:6+len(results)]))
    print(f"Report: {output / 'report.md'}")


def run(data, output, dates=None):
    dates = sample_dates(data/"download_status.csv") if dates is None else dates
    output.mkdir(parents=True, exist_ok=True)
    results, status = [], []
    try:
        for day in dates:
            print(f"Holding out an expiry on {day}...", flush=True)
            folder = output/str(day)
            cached = folder/"result.csv"
            try:
                items = list(rows(cached)) if cached.exists() else evaluate_day(data/"raw", day, folder)
                if len(items) != 2 or {row["model"] for row in items} != set(MODELS):
                    raise ValueError("The saved result has incomplete model coverage.")
                results.extend(items)
                status.append(dict(date=day, status="completed", detail=""))
            except (OSError, ValueError, ArithmeticError, KeyError) as error:
                status.append(dict(date=day, status="failed", detail=str(error)))
                print(f"  {error}", flush=True)
    except KeyboardInterrupt:
        status.extend(dict(date=day, status="pending", detail="Interrupted")
                      for day in dates[len(status):])
    report(output, results, status)
    return 0 if all(row["status"] == "completed" for row in status) else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--date", action="append", type=date.fromisoformat)
    args = parser.parse_args()
    try:
        return run(_ROOT / "data" / "theta_year", _ROOT / "project_2_volatility_surface_validation" / "results" / "project2_heldout",
                   sorted(set(args.date)) if args.date else None)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"Held-out expiry validation stopped: {error}\n")


if __name__ == "__main__":
    raise SystemExit(main())
