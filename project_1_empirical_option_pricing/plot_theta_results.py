"""Turn Project 1's saved daily pricing fits into a publication-ready figure."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
import csv
from datetime import date
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, PercentFormatter
import numpy as np

BS = "Black–Scholes"
HESTON = "Heston"
BLUE = "#075C9F"
AMBER = "#A44812"
INK = "#132742"
MUTED = "#475A70"
GRID = "#DFE7EE"
PAPER = "#F3F7FA"
WHITE = "#FFFFFF"


def read_results(directory):
    pairs = {}
    with (directory / "daily_calibration.csv").open(newline="", encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            day, model = date.fromisoformat(row["date"]), row["model"].replace("Black-Scholes", BS)
            values = (int(row["quotes"]), float(row["rmse_points"]),
                      float(row["inside_spread_fraction"]))
            if (model not in (BS, HESTON) or values[0] < 1 or not np.isfinite(values).all()
                    or values[1] < 0 or not 0 <= values[2] <= 1):
                raise ValueError(f"Invalid calibration row for {day}, {model}.")
            models = pairs.setdefault(day, {})
            if model in models:
                raise ValueError(f"Duplicate calibration for {day}, {model}.")
            models[model] = values
    days = sorted(pairs)
    if not days:
        raise ValueError("The calibration CSV contains no results.")
    for day in days:
        models = pairs[day]
        if set(models) != {BS, HESTON} or models[BS][0] != models[HESTON][0]:
            raise ValueError(f"{day}: the models must have matched quote counts.")

    status_path = directory / "session_status.csv"
    missing = []
    if status_path.exists():
        with status_path.open(newline="", encoding="utf-8-sig") as stream:
            status = {}
            for row in csv.DictReader(stream):
                day = date.fromisoformat(row["date"])
                if day in status:
                    raise ValueError(f"Duplicate session-status row for {day}.")
                status[day] = row["status"]
        if {day for day, state in status.items() if state == "completed"} != set(days):
            raise ValueError("Completed dates in the status and calibration files differ.")
        missing = sorted(set(status) - set(days))
    return days, np.array([pairs[day][BS] for day in days]), np.array(
        [pairs[day][HESTON] for day in days]), missing


def style_axis(ax, *, grid_axis="y"):
    ax.set_axisbelow(True)
    ax.grid(axis=grid_axis, color=GRID, linewidth=0.75)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(length=0, pad=7, labelcolor=MUTED, labelsize=10)


def heading(ax, title, subtitle):
    ax.text(0, 1.16, title, transform=ax.transAxes, color=INK,
            fontsize=17, fontweight="bold")
    ax.text(0, 1.05, subtitle, transform=ax.transAxes, color=MUTED, fontsize=10.5)


def draw(days, bs, heston, missing, destination):
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.labelcolor": MUTED,
                         "svg.fonttype": "none"})
    fig = plt.figure(figsize=(14, 10.4), facecolor=PAPER)
    fig.text(.063, .950, "How well did the models fit SPX option prices?",
             fontsize=29, weight="bold", color=INK)
    from_day, to_day = min(days + missing), max(days + missing)
    dates = f"{from_day:%d %b %Y} – {to_day:%d %b %Y}"
    totals = f"{len(days):,} of {len(days) + len(missing):,} sessions fitted" if missing else (
        f"{len(days):,} sessions fitted")
    fig.text(.065, .914, f"{dates}   •   {totals}   •   {int(bs[:, 0].sum()):,} eligible quote records",
             fontsize=12, color=MUTED)

    bs_rmse, h_rmse = bs[:, 1], heston[:, 1]
    bs_mean, h_mean = bs_rmse.mean(), h_rmse.mean()
    advantage = (1 - h_mean / bs_mean) * 100 if bs_mean else None
    if advantage is not None and abs(advantage) > 1e-9:
        change = f"{abs(advantage):.1f}% {'lower' if advantage > 0 else 'higher'}"
    else:
        change = "Equal" if bs_mean else "—"
    wins = np.count_nonzero(h_rmse < bs_rmse)
    cards = [(f"{bs_mean:.2f}", "Black–Scholes mean daily error", AMBER),
             (f"{h_mean:.2f}", "Heston mean daily error", BLUE),
             (change, "Heston’s mean error vs Black–Scholes", INK),
             (f"{wins:,} / {len(days):,}", "Days Heston had lower error", INK)]
    for position, (value, label, color) in enumerate(cards):
        card = fig.add_axes([.065 + position * .222, .799, .205, .086], facecolor=WHITE)
        card.set_xticks([])
        card.set_yticks([])
        for spine in card.spines.values():
            spine.set_color(GRID)
        card.text(.055, .47, value, fontsize=24, fontweight="bold", color=color)
        card.text(.055, .15, label, fontsize=9, color=MUTED)

    timeline = fig.add_axes([.080, .485, .855, .224], facecolor=PAPER)
    heading(timeline, "Daily pricing error", "Root mean square distance from quoted midpoints · SPX index points")
    all_days = sorted(days + missing)
    by_date = dict(zip(days, zip(bs_rmse, h_rmse)))
    series = np.array([by_date.get(day, (np.nan, np.nan)) for day in all_days])
    timeline.plot(all_days, series[:, 0], color=AMBER, lw=1.45, label=BS)
    timeline.plot(all_days, series[:, 1], color=BLUE, lw=1.45, label=HESTON)
    if len(days) < 15:
        timeline.scatter(days, bs_rmse, color=AMBER, s=15)
        timeline.scatter(days, h_rmse, color=BLUE, s=15)
    if missing:
        timeline.scatter(missing, [0] * len(missing), transform=timeline.get_xaxis_transform(),
                         color=MUTED, s=25, marker="x", clip_on=False,
                         label="Session without a fit (axis marker)", zorder=4)
    locator = mdates.AutoDateLocator(minticks=4, maxticks=8)
    timeline.xaxis.set_major_locator(locator)
    timeline.xaxis.set_major_formatter(mdates.ConciseDateFormatter(locator))
    timeline.set_ylim(bottom=0)
    timeline.yaxis.set_major_locator(MaxNLocator(5))
    style_axis(timeline)
    timeline.legend(loc="upper left", framealpha=.94, facecolor=PAPER,
                    edgecolor="none", ncol=3, fontsize=9.5)

    scatter = fig.add_axes([.080, .121, .373, .225], facecolor=PAPER)
    heading(scatter, "Head-to-head by session", "Each point below the diagonal favours Heston.")
    limit = max(bs_rmse.max(), h_rmse.max(), 1) * 1.07
    scatter.fill_between([0, limit], [0, limit], color="#E2EEF7", alpha=.8)
    scatter.plot([0, limit], [0, limit], linestyle="--", color=MUTED, lw=1)
    scatter.scatter(bs_rmse, h_rmse, color=BLUE, alpha=.66, s=20,
                    edgecolor="white", linewidth=.24)
    scatter.set(xlim=(0, limit), ylim=(0, limit), xlabel="Black–Scholes RMSE (points)",
                ylabel="Heston RMSE (points)")
    scatter.set_aspect("equal", adjustable="box", anchor="W")
    # Keep the heading above the full left panel while using equal x/y data scales.
    scatter.xaxis.set_major_locator(MaxNLocator(5))
    scatter.yaxis.set_major_locator(MaxNLocator(5))
    style_axis(scatter, grid_axis="both")

    spread = fig.add_axes([.543, .121, .392, .225], facecolor=PAPER)
    heading(spread, "Prices inside the bid–ask spread", "On each day, what share of model prices fell between the quotes?")
    for fractions, color in ((bs[:, 2], AMBER), (heston[:, 2], BLUE)):
        ordered = np.sort(fractions)
        x = np.r_[0, ordered]
        y = np.arange(len(x)) / len(ordered)
        spread.step(x, y, where="post", color=color, lw=2)
    xmax = min(1, max(bs[:, 2].max(), heston[:, 2].max(), .05) * 1.15)
    spread.set(xlim=(0, xmax), ylim=(0, 1.035), xlabel="Share of model prices inside the spread",
               ylabel="Share of sessions at or below")
    spread.xaxis.set_major_formatter(PercentFormatter(1))
    spread.yaxis.set_major_formatter(PercentFormatter(1))
    spread.xaxis.set_major_locator(MaxNLocator(5))
    spread.yaxis.set_major_locator(MaxNLocator(5))
    style_axis(spread)
    handles = [Line2D([0], [0], color=color, lw=2, label=f"{label} · mean {avg:.1%}")
               for color, label, avg in ((AMBER, BS, bs[:, 2].mean()),
                                         (BLUE, HESTON, heston[:, 2].mean()))]
    spread.legend(handles=handles, loc="lower right", framealpha=.95, facecolor=PAPER,
                  edgecolor="none", fontsize=9.5)

    fig.text(.065, .040, "Source: ThetaData end-of-day reports. Both models fitted each day’s quotes. "
             "The figures assess pricing fit only.", color=MUTED, fontsize=9.5)
    destination.mkdir(parents=True, exist_ok=True)
    for extension in ("png", "pdf", "svg"):
        filename = destination / f"spx_pricing_comparison.{extension}"
        fig.savefig(filename, dpi=220, facecolor=fig.get_facecolor())
        print(f"Saved {filename}")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = _ROOT / "project_1_empirical_option_pricing" / "results" / "theta_year_comparison"
    parser.add_argument("--results", type=Path, default=default)
    args = parser.parse_args()
    try:
        draw(*read_results(args.results), args.results / "figures")
    except (ValueError, OSError, KeyError, TypeError) as error:
        parser.exit(1, f"Could not draw the pricing figures: {error}\n")


if __name__ == "__main__":
    main()
