"""Check whether more observed expiry slices stabilise Dupire across the year."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
import json
from datetime import date
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from project_2_volatility_surface_validation.project2_constrained_surface import observations
from project_2_volatility_surface_validation.project2_implied_volatility import DEFAULT_DATE, analyse, choose_smiles, rows, write
from project_2_volatility_surface_validation.project2_regularised_fit import fit
from project_2_volatility_surface_validation.project2_validate_surface import comparison, price_metrics


HERE = Path(__file__).resolve().parent
RATE = .04
BUDGET = .10
TARGET_EXPIRIES = 10


def sample_dates(manifest):
    days = sorted({date.fromisoformat(row["date"]) for row in rows(manifest)
                   if row["status"] == "saved"})
    if len(days) < 4:
        raise ValueError("The download manifest needs at least four saved dates.")
    selected = {days[round((len(days)-1)*fraction)] for fraction in (0, .25, .5, .75, 1)}
    if DEFAULT_DATE in days:
        selected.add(DEFAULT_DATE)
    return sorted(selected)


def bounds(smiles):
    return (max(min(row["log_moneyness"] for row in s) for s in smiles),
            min(max(row["log_moneyness"] for row in s) for s in smiles))


def select_smiles(smiles):
    standard = {key: smile for key, smile in smiles.items() if key[0] == "SPX"}
    sparse = choose_smiles(standard)
    if len(sparse) != 4:
        raise ValueError("Fewer than four usable SPX expiry anchors.")
    lo, hi = bounds(sparse)
    if not lo < 0 < hi:
        raise ValueError("The four anchors lack a shared range around the forward.")
    # Keep the inner 80% of the original overlap available after adding expiries.
    required_lo, required_hi = lo + .1*(hi-lo), hi - .1*(hi-lo)
    first, last = sparse[0][0]["days_to_expiry"], sparse[-1][0]["days_to_expiry"]
    dense = list(sparse)
    candidates = [s for s in standard.values() if s not in sparse
                  and first < s[0]["days_to_expiry"] < last
                  and bounds([s])[0] <= required_lo and bounds([s])[1] >= required_hi]
    # Fill the biggest maturity gaps first by adding the most isolated candidate.
    while candidates and len(dense) < TARGET_EXPIRIES:
        existing = [s[0]["days_to_expiry"] for s in dense]
        best = max(candidates, key=lambda s: (
            min(abs(s[0]["days_to_expiry"]-t) for t in existing),
            -s[0]["days_to_expiry"]))
        candidates.remove(best)
        dense.append(best)
    if len(dense) == len(sparse):
        raise ValueError("No extra SPX expiry covers the required common strike range.")
    dense.sort(key=lambda s: s[0]["days_to_expiry"])
    return sparse, dense, bounds(dense)


def check_day(raw, day, folder):
    smiles, _, _ = analyse(raw, day, RATE)
    sparse, dense, (lo, hi) = select_smiles(smiles)
    options = folder/"selected_quotes.csv"
    write(options, [quote for smile in dense for quote in smile])
    strike = np.linspace(np.exp(lo), np.exp(hi), 301)
    days = np.arange(sparse[0][0]["days_to_expiry"], sparse[-1][0]["days_to_expiry"]+1)
    x_rank = np.linspace(0, 1, len(strike))[None, :]
    t_rank = np.linspace(0, 1, len(days))[:, None]
    core = (x_rank >= .1) & (x_rank <= .9) & (t_rank >= .1) & (t_rank <= .9)
    results = {}
    quality = []
    for label, slices in (("four expiries", sparse), ("denser expiries", dense)):
        quotes = observations(options, slices, strike, RATE)
        mat = np.array([s[0]["days_to_expiry"]/365 for s in slices])
        results[label] = {}
        for name, segments in (("baseline", (12, 1)), ("expiry finer", (12, 2))):
            item = fit(f"{day} / {label} / {name}", segments, quotes, mat, strike, days,
                       midpoint_budget=BUDGET)
            results[label][name] = item
            quality.append(dict(date=str(day), panel=label, fit=name,
                                **price_metrics(quotes, item)))
    # Compare all four estimates on exactly the same identifiable interior locations.
    valid = core.copy()
    for group in results.values():
        for item in group.values():
            valid &= np.isfinite(item["local"])
    sensitivity = {}
    for label, group in results.items():
        _, stats = comparison(group["baseline"], group["expiry finer"], valid)
        sensitivity[label] = dict(stats, core=int(core.sum()))
    report = dict(date=str(day), four_dtes=[s[0]["days_to_expiry"] for s in sparse],
                  dense_dtes=[s[0]["days_to_expiry"] for s in dense],
                  lower_k=lo, upper_k=hi, sensitivity=sensitivity, fits=quality)
    pending = folder/"result.partial"
    pending.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    pending.replace(folder/"result.json")
    return report


def plot(entries, output):
    pairs = [entry for entry in entries if all(
        entry["sensitivity"][label]["p95"] != "" for label in ("four expiries", "denser expiries"))]
    if not pairs:
        return
    x = np.arange(len(pairs))
    fig, ax = plt.subplots(figsize=(11.4, 5.2), layout="constrained", facecolor="#F3F7FA")
    ax.set_facecolor("#F3F7FA")
    ax.set_title("Does including more expiry dates stabilise local volatility?",
                 loc="left", fontsize=17, fontweight="bold", pad=14, color="#132742")
    for offset, label, color in ((-.17,"four expiries","#A44812"),(.17,"denser expiries","#075C9F")):
        heights = [e["sensitivity"][label]["p95"] for e in pairs]
        bars = ax.bar(x+offset, heights, .30, label=label.capitalize(), color=color)
        ax.bar_label(bars, fmt="%.2f", fontsize=8, padding=3)
    ax.set_xticks(x, [f"{e['date']}\n(4 vs {len(e['dense_dtes'])} expiries)" for e in pairs])
    ax.set_ylabel("95th percentile change (volatility points)")
    ax.text(0, -.19, "Change from refining the maturity spline on the same interior grid.",
            transform=ax.transAxes, fontsize=9.5, color="#475A70")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#DCE5ED")
    ax.spines[["top","right","left"]].set_visible(False)
    ax.set_ylim(bottom=0, top=max(ax.get_ylim()[1]*1.12, .1))
    ax.legend(frameon=False)
    for suffix in ("png","pdf"):
        fig.savefig(output/f"spx_expiry_density.{suffix}", dpi=200)
    plt.close(fig)


def report(entries, status, output):
    write(output/"date_status.csv", status)
    lines = ["# Multi-date SPX expiry validation", "",
             f"Completed {len(entries)} of {len(status)} selected dates.",
             "", "| Date | Expiries | Shared interior points | Four-expiry P95 | Denser-expiry P95 |",
             "| --- | ---: | ---: | ---: | ---: |"]
    summary = []
    for e in entries:
        a, b = (e["sensitivity"][panel] for panel in ("four expiries","denser expiries"))
        format_value = lambda x: "unavailable" if x == "" else f"{x:.2f}"
        lines.append(f"| {e['date']} | 4 vs {len(e['dense_dtes'])} | {a['compared']:,}/{a['core']:,} | "
                     f"{format_value(a['p95'])} | {format_value(b['p95'])} |")
        summary.append(dict(date=e["date"], four_expiries=len(e["four_dtes"]),
                            dense_expiries=len(e["dense_dtes"]), lower_k=e["lower_k"],
                            upper_k=e["upper_k"], compared=a["compared"], interior=a["core"],
                            four_median=a["median"], dense_median=b["median"],
                            four_p95=a["p95"], dense_p95=b["p95"]))
    if summary:
        write(output/"expiry_sensitivity_by_date.csv", summary)
        write(output/"fit_quality.csv", [row for entry in entries for row in entry["fits"]])
        plot(entries, output)
    paired = [row for row in summary if row["four_p95"] != "" and row["dense_p95"] != ""]
    if paired:
        better = sum(row["dense_p95"] < row["four_p95"] for row in paired)
        lines += ["", f"Denser expiries reduced the 95th-percentile sensitivity on "
                  f"{better} of {len(paired)} comparable dates."]
    lines += ["", "Sensitivity is the absolute change in annualised local volatility from "
              "refining the maturity spline from one segment to two, in volatility percentage "
              "points. Both fits use the same strike resolution and smoothing budget.",
              "", "Dates are selected at five roughly equally spaced positions in the saved "
              "manifest, plus the original pilot when available. The denser panel retains all "
              "four anchors and fills maturity gaps with additional SPX expiries covering "
              "the inner 80% of the original shared strike range. Both panels use the same "
              "common domain and valid interior grid points. The outer 10% in each coordinate "
              "is excluded from the comparison.",
              "", "Fit quality is recorded per fit. Use these comparisons as a dated sensitivity "
              "study over the observed domain."]
    (output/"report.md").write_text("\n".join(lines)+"\n", encoding="utf-8")
    print("\n".join(lines[2:5+len(entries)+4]))
    print(f"Report: {output / 'report.md'}")


def run(data, output, dates=None):
    dates = sample_dates(data/"download_status.csv") if dates is None else dates
    output.mkdir(parents=True, exist_ok=True)
    experiments, status = [], []
    try:
        for day in dates:
            print(f"Validating {day}...", flush=True)
            folder = output/str(day)
            folder.mkdir(exist_ok=True)
            cached = folder/"result.json"
            try:
                item = (json.loads(cached.read_text(encoding="utf-8")) if cached.exists()
                        else check_day(data/"raw", day, folder))
                experiments.append(item)
                status.append(dict(date=day, status="completed", detail=""))
            except (OSError, ValueError, ArithmeticError, KeyError) as error:
                status.append(dict(date=day, status="failed", detail=str(error)))
                print(f"  {error}", flush=True)
    except KeyboardInterrupt:
        status.extend(dict(date=day, status="pending", detail="Interrupted")
                      for day in dates[len(status):])
    report(experiments, status, output)
    return 0 if len(experiments) == len(dates) else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--date", action="append", type=date.fromisoformat,
                        help="Override dates; specify once for each desired date.")
    args = parser.parse_args()
    try:
        return run(_ROOT / "data" / "theta_year", _ROOT / "project_2_volatility_surface_validation" / "results" / "project2_multidate",
                   sorted(set(args.date)) if args.date else None)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"Multi-date validation stopped: {error}\n")


if __name__ == "__main__":
    raise SystemExit(main())
