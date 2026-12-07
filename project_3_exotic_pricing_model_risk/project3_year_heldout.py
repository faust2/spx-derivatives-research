"""Project 3: compare withheld SPX expiry prices across the saved ThetaData year."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
import json
from datetime import date
from math import exp, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

from project_2_volatility_surface_validation.project2_constrained_surface import call_implied_variance, observations
from project_2_volatility_surface_validation.project2_heldout_expiry import MODELS, baseline_call, observed_forward, score, test_quotes
from project_2_volatility_surface_validation.project2_implied_volatility import analyse, load_chain, rows, write
from project_2_volatility_surface_validation.project2_multidate_validation import RATE, BUDGET, bounds, select_smiles
from project_2_volatility_surface_validation.project2_regularised_fit import basis, evaluate, solve
from project_2_volatility_surface_validation.project2_surface import check_grid


HERE = Path(__file__).resolve().parent
BANDS = {"Short": (30, 59, 45), "Medium": (60, 119, 90), "Long": (120, 190, 150)}
COLORS = ("#075C9F", "#A44812")


def session_dates(path):
    manifest = list(rows(path))
    dates = [date.fromisoformat(row["date"]) for row in manifest if row["status"] == "saved"]
    if not dates or len(dates) != len(set(dates)):
        raise ValueError("The download manifest needs unique saved session dates.")
    return sorted(dates)


def choose_expiry(candidates, first, last, band):
    low, high, target = band
    eligible = [smile for smile in candidates
                if low <= smile[0]["days_to_expiry"] <= high
                and first < smile[0]["days_to_expiry"] < last]
    return min(eligible, key=lambda s: (abs(s[0]["days_to_expiry"]-target),
                                        s[0]["days_to_expiry"])) if eligible else None


def train_surface(training, workspace):
    lo, hi = bounds(training)
    if not lo < 0 < hi:
        raise ValueError("Training expiries have no shared range around the forward.")
    strikes = np.linspace(np.exp(lo), np.exp(hi), 301)
    times = np.array([s[0]["days_to_expiry"]/365 for s in training])
    quote_path = workspace/"training.csv"
    write(quote_path, [q for s in training for q in s])
    quotes = observations(quote_path, training, strikes, RATE)
    xb, tb = basis(strikes[0], strikes[-1], 12), basis(times[0], times[-1], 2)
    coeff, _, outside = solve(quotes, times, xb, tb, midpoint_budget=BUDGET)
    days = np.arange(training[0][0]["days_to_expiry"], training[-1][0]["days_to_expiry"]+1)
    calls, _, _, _ = evaluate(xb, tb, coeff, strikes, days/365)
    variance = call_implied_variance(strikes, days, calls)
    checks = check_grid(np.log(strikes), days, variance, calls)
    return dict(xbasis=xb, tbasis=tb, coeff=coeff, times=times, grid=strikes,
                quotes=len(quotes), inside=int(np.count_nonzero(outside <= 1e-5)),
                violations=sum(int(mask.sum()) for mask in checks.values()))


def predict(day, band, held, training, fitted, chain):
    expiry = held[0]["expiry"]
    dte = held[0]["days_to_expiry"]
    time = dte/365
    forward = exp(np.interp(time, fitted["times"],
                            np.log([observed_forward(s) for s in training])))
    discount = exp(-RATE*time)
    lo, hi = fitted["grid"][[0,-1]]
    strike, put, ratio, bid, ask = test_quotes(chain, forward, lo, hi)
    k = np.clip(np.log(ratio), np.log(lo), np.log(hi))
    prices = (
        fitted["xbasis"](ratio) @ fitted["coeff"].T @ fitted["tbasis"](time),
        baseline_call(training, time, k),
    )
    for model, normal_call in zip(MODELS, prices):
        forecast = discount*(normal_call*forward + np.where(put, strike-forward, 0))
        yield dict(date=str(day), band=band, expiry=str(expiry), days_to_expiry=dte, model=model,
                   training_expiries=len(training), training_quotes=fitted["quotes"],
                   training_inside=fitted["inside"], spline_grid_violations=fitted["violations"],
                   estimated_forward=forward, **score(forecast, bid, ask))


def evaluate_day(raw, day):
    smiles, _, _ = analyse(raw, day, RATE)
    _, dense, _ = select_smiles(smiles)
    chains, _ = load_chain(raw, day)
    lo, hi = bounds(dense)
    candidates = [smile for (root, _), smile in smiles.items()
                  if root == "SPX" and bounds([smile])[0] <= lo+.1*(hi-lo)
                  and bounds([smile])[1] >= hi-.1*(hi-lo)]
    first, last = dense[0][0]["days_to_expiry"], dense[-1][0]["days_to_expiry"]
    results, status, cached = [], [], {}
    with TemporaryDirectory() as temporary:
        for label, spec in BANDS.items():
            held = choose_expiry(candidates, first, last, spec)
            state = dict(date=str(day), band=label, expiry="", status="", detail="")
            if held is None:
                state.update(status="skipped", detail="No eligible interior expiry in this band.")
            else:
                expiry = held[0]["expiry"]
                state["expiry"] = str(expiry)
                training = [s for s in dense if s[0]["expiry"] != expiry]
                key = tuple(s[0]["expiry"] for s in training)
                try:
                    if key not in cached:
                        cached[key] = train_surface(training, Path(temporary))
                    fold = list(predict(day, label, held, training, cached[key], chains["SPX", expiry]))
                    if len(fold) != 2 or fold[0]["quote_count"] != fold[1]["quote_count"]:
                        raise ValueError("The two models were not scored on the same quotes.")
                    results.extend(fold)
                    state["status"] = "completed"
                except (OSError, ValueError, ArithmeticError, KeyError) as error:
                    state.update(status="failed", detail=str(error))
            status.append(state)
    return results, status


def pooled(results):
    output = []
    for band in (*BANDS, "All"):
        pair = {}
        for row in results:
            if band == "All" or row["band"] == band:
                pair.setdefault((row["date"], row["band"]), {})[row["model"]] = row
        if not pair:
            continue
        if any(set(models) != set(MODELS) for models in pair.values()):
            raise ValueError("Unpaired model results.")
        for model in MODELS:
            other = MODELS[1] if model == MODELS[0] else MODELS[0]
            subset = [models[model] for models in pair.values()]
            count = sum(r["quote_count"] for r in subset)
            wins = sum(models[model]["rmse"] < models[other]["rmse"]-1e-9 for models in pair.values())
            output.append(dict(band=band, model=model, folds=len(subset), quotes=count,
                               inside=sum(r["inside"] for r in subset),
                               rmse=sqrt(sum(r["quote_count"]*r["rmse"]**2 for r in subset)/count),
                               mean_outside=sum(r["quote_count"]*r["mean_outside"] for r in subset)/count,
                               lower_rmse_folds=wins))
    return output


def plot(summary, output):
    groups = [band for band in (*BANDS, "All") if any(r["band"] == band for r in summary)]
    if not groups:
        return
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.3), layout="constrained", facecolor="#F3F7FA")
    fig.suptitle("Project 3 · SPX held-out expiry pricing",
                 fontsize=20, fontweight="bold", color="#132742")
    lookup = {(row["band"], row["model"]): row for row in summary}
    x = np.arange(len(groups))
    for i, (model, color) in enumerate(zip(MODELS, COLORS)):
        dataset = [lookup[band, model] for band in groups]
        position = x+(.36*i-.18)
        axes[0].bar(position, [row["rmse"] for row in dataset], .33, color=color, label=model)
        axes[1].bar(position, [row["inside"]/row["quotes"] for row in dataset], .33, color=color)
    labels = [f"{band}\n{lookup[band, MODELS[0]]['folds']} tests" for band in groups]
    for ax in axes:
        ax.set_facecolor("#F3F7FA")
        ax.set_xticks(x, labels)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#DCE5ED")
        ax.spines[["top","right","left"]].set_visible(False)
    axes[0].set_ylabel("Pooled midpoint RMSE (SPX points)")
    axes[0].legend(frameon=False)
    axes[1].set_ylabel("Predictions inside bid–ask spread")
    axes[1].yaxis.set_major_formatter(PercentFormatter(1))
    axes[1].set_ylim(0, 1.05)
    for suffix in ("png","pdf"):
        fig.savefig(output/f"spx_year_heldout.{suffix}", dpi=200)
    plt.close(fig)


def report(output, results, status):
    summary = pooled(results)
    write(output/"fold_status.csv", status)
    cases = {name: sum(row["status"] == name for row in status)
             for name in ("completed","skipped","failed","pending")}
    lines = ["# Project 3 — Year-long SPX held-out expiry validation", "",
             f"Completed {cases['completed']} withheld-expiry tests. "
             f"Skipped {cases['skipped']}, failed {cases['failed']}, pending {cases['pending']}.",
             "", "| Maturity | Tested | Skipped | Failed | Pending |",
             "| --- | ---: | ---: | ---: | ---: |"]
    for label, (lo, hi, _) in BANDS.items():
        subset = [row for row in status if row["band"] == label]
        totals = [sum(r["status"] == s for r in subset)
                  for s in ("completed","skipped","failed","pending")]
        lines.append(f"| {label} ({lo}–{hi} days) | {' | '.join(map(str, totals))} |")
    lines += ["", "| Maturity | Model | Inside spread | Pooled RMSE | Mean outside spread | Lower RMSE tests |",
              "| --- | --- | ---: | ---: | ---: | ---: |"]
    for r in summary:
        lines.append(f"| {r['band']} | {r['model']} | {r['inside']:,}/{r['quotes']:,} "
                     f"({r['inside']/r['quotes']:.1%}) | {r['rmse']:.2f} | "
                     f"{r['mean_outside']:.2f} | {r['lower_rmse_folds']}/{r['folds']} |")
    if results:
        write(output/"heldout_by_fold.csv", results)
        write(output/"summary.csv", summary)
        plot(summary, output)
        failures = sum(row["spline_grid_violations"] > 0 for row in results if row["model"] == MODELS[0])
        lines += ["", f"Spline training grids with post-fit violations: {failures}."]
    lines += ["", "One eligible interior SPX expiry per band is selected nearest 45, 90 or 150 days. "
              "Candidates are screened for usable quote coverage before selection. "
              "The selected expiry's prices and observed parity forward are withheld from prediction. "
              "The dense panel is used for training with the selected expiry removed if present. "
              "Both methods forecast using the same forward interpolated from neighbouring training expiries.",
              "", "Scores use the same screened out-of-the-money quotes on training-supported strikes. "
              "Pooled metrics weight individual quotes equally. Errors are in SPX index points. "
              "Expiry hold-outs are within each day's chain. Counts describe the saved sample."]
    (output/"report.md").write_text("\n".join(lines)+"\n", encoding="utf-8")
    print("\n".join(lines[:11+len(summary)+2]))
    print(f"Report: {output / 'report.md'}")


def run(data, output, limit=None, *, previous_output=None):
    dates = session_dates(data/"download_status.csv")
    if limit is not None:
        dates = dates[:limit]
    output.mkdir(parents=True, exist_ok=True)
    results, status = [], []
    try:
        for i, day in enumerate(dates, 1):
            print(f"[{i}/{len(dates)}] {day}", end="", flush=True)
            checkpoint = output/f"{day}.json"
            prior = previous_output / checkpoint.name if previous_output is not None else checkpoint
            saved = checkpoint if checkpoint.is_file() else prior
            if saved.is_file():
                data_day = json.loads(saved.read_text(encoding="utf-8"))
                day_results, day_status = data_day["results"], data_day["status"]
            else:
                try:
                    day_results, day_status = evaluate_day(data/"raw", day)
                except (OSError, ValueError, ArithmeticError, KeyError) as error:
                    day_results = []
                    day_status = [dict(date=str(day), band=label, expiry="",
                                       status="failed", detail=str(error)) for label in BANDS]
                temporary = checkpoint.with_suffix(".partial")
                temporary.write_text(json.dumps(dict(results=day_results, status=day_status),
                                                 allow_nan=False), encoding="utf-8")
                temporary.replace(checkpoint)
            results.extend(day_results)
            status.extend(day_status)
            print(f" — {len(day_results)//2} tests completed", flush=True)
    except KeyboardInterrupt:
        print("\nInterrupted. Completed sessions can be reused.")
    finished = {row["date"] for row in status}
    status.extend(dict(date=str(day), band=band, expiry="", status="pending",
                       detail="Run interrupted.") for day in dates if str(day) not in finished
                  for band in BANDS)
    report(output, results, status)
    return 0 if results and not any(row["status"] in {"failed","pending"} for row in status) else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, help="Optional number of dates for a short trial.")
    args = parser.parse_args()
    if args.limit is not None and args.limit < 1:
        parser.error("--limit must be at least one.")
    try:
        return run(_ROOT / "data" / "theta_year", _ROOT / "project_3_exotic_pricing_model_risk" / "results" / "project3_year_heldout", args.limit,
                   previous_output=_ROOT / "project_2_volatility_surface_validation" / "results" / "project2_year_heldout")
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"Year hold-out stopped: {error}\n")


if __name__ == "__main__":
    raise SystemExit(main())
