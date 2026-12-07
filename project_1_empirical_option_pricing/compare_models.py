"""Calibrate and compare Black–Scholes and Heston using local quote CSVs."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
from collections import defaultdict
from datetime import date
from decimal import Decimal, InvalidOperation
import json
from math import isfinite
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from project_1_empirical_option_pricing.backtest import simulate
from shared.calibration import fit_panel
from project_1_empirical_option_pricing.heston_pde import benchmark, solve
from project_1_empirical_option_pricing.historical_pilot import write_csv
from project_1_empirical_option_pricing.prepare_quotes import instant, number, prepare_quotes, quotes_by_time, read_csv
from shared.pricing import black_scholes, heston
from project_1_empirical_option_pricing.reconcile_ledger import reconcile


def read_chains(path):
    panels = defaultdict(dict)
    for row in read_csv(path, ("timestamp", "root", "expiry", "strike", "right", "bid", "ask")):
        stamp = instant(row["timestamp"])
        right = {"c": "call", "p": "put", "call": "call", "put": "put"}.get(row["right"].lower())
        if right is None:
            raise ValueError(f"Unrecognised option right {row['right']}.")
        contract = (row["root"].upper(), date.fromisoformat(row["expiry"]),
                    Decimal(row["strike"]), right)
        if contract in panels[stamp]:
            raise ValueError(f"Duplicate option {contract} at {stamp.isoformat()}.")
        panels[stamp][contract] = (number(row["bid"]), number(row["ask"]))
    return panels


def calibration_data(panel, day, spot):
    selected = []
    for (root, expiry, strike, right), (bid, ask) in panel.items():
        strike = float(strike)
        days = (expiry - day).days
        if not (14 <= days <= 365 and 0.80 <= strike / spot <= 1.20):
            continue
        if not (0 < bid <= ask and (ask - bid) <= 0.4 * (ask + bid) / 2):
            continue
        selected.append((strike, days / 365, right == "put", bid, ask))
    if (len({row[1] for row in selected}) < 2 or len(selected) < 10
            or len({row[0] for row in selected}) < 5):
        raise ValueError(f"{day}: calibration needs at least 10 eligible quotes, "
                         "five strikes and two maturities.")
    strike, years, put, bid, ask = (np.array(col) for col in zip(*selected))
    return strike, years, put, bid, ask


def evaluate(quotes, expiry, strike, right, volatility, rate, yield_rate, multiplier,
             deltas, spread_factor, interval):
    adjusted = []
    for row in quotes:
        midpoint = (row["spy_bid"] + row["spy_ask"]) / 2
        half_spread = (row["spy_ask"] - row["spy_bid"]) * spread_factor / 2
        adjusted.append(dict(row, spy_bid=midpoint - half_spread, spy_ask=midpoint + half_spread))
    ledger = simulate(adjusted, expiry, strike, right, volatility, rate, yield_rate,
                      multiplier, deltas=deltas, rebalance_every=interval)
    result = reconcile(adjusted, ledger, rate, multiplier, rebalance_every=interval)
    result["turnover_shares"] = sum(abs(row["spy_trade_shares"]) for row in ledger)
    return result, ledger


def summary_metrics(outcomes):
    groups = defaultdict(list)
    for row in outcomes:
        groups[row["scenario"], row["model"]].append(row)
    output = []
    for (scenario, model), group in groups.items():
        pnl = np.array([row["closing_pnl"] for row in group])
        output.append({
            "scenario": scenario, "model": model, "episodes": len(group),
            "mean_pnl_usd": float(pnl.mean()), "rmse_from_zero_usd": float(np.sqrt(np.mean(pnl**2))),
            "pnl_std_usd": float(pnl.std(ddof=1)) if len(pnl) > 1 else None,
            "pnl_10th_percentile_usd": float(np.quantile(pnl, 0.1)),
            "mean_turnover_shares": float(np.mean([row["turnover_shares"] for row in group])),
            "mean_spy_spread_cost_usd": float(np.mean([row["spy_spread_cost"] for row in group])),
        })
    return output


def paired_results(outcomes):
    by_key = {(row["episode"], row["scenario"], row["model"]): row for row in outcomes}
    rows = []
    for row in outcomes:
        if row["model"] != "Heston":
            continue
        key = (row["episode"], row["scenario"])
        bs = by_key[key + ("Black–Scholes",)]["closing_pnl"]
        heston_pnl = row["closing_pnl"]
        pde = by_key.get(key + ("Heston PDE",))
        rows.append({
            "episode": key[0], "scenario": key[1], "black_scholes_pnl_usd": bs,
            "heston_pnl_usd": heston_pnl, "heston_minus_bs_pnl_usd": heston_pnl - bs,
            "heston_minus_bs_abs_error_usd": abs(heston_pnl) - abs(bs),
            "pde_minus_fourier_pnl_usd": pde["closing_pnl"] - heston_pnl if pde else "",
        })
    return rows


def write_report(path, report, fits, grids):
    kind = report["data_kind"].capitalize()
    lines = [f"# {kind} SPX delta-hedging comparison", "",
             f"Evaluation starts {report['holdout_start']}. Cash ledgers reconciled.", "",
             "## Contemporaneous pricing fit on evaluation dates", "",
             "| Model | Dates | Mean daily RMSE (index points) | Mean inside-spread fraction |",
             "| --- | ---: | ---: | ---: |"]
    for model in ("Black–Scholes", "Heston"):
        rows = [row for row in fits if row["split"] == "holdout" and row["model"] == model]
        rmse = np.mean([row["rmse_points"] for row in rows])
        inside = np.mean([row["inside_spread_fraction"] for row in rows])
        lines.append(f"| {model} | {len(rows)} | {rmse:.4f} | {inside:.2%} |")
    lines.extend(["", "## Hedge performance after simulated costs", "",
                  "| Scenario | Model | Episodes | Mean P&L (USD) | RMS P&L (USD) | "
                  "10th percentile (USD) | Mean turnover (shares) |",
                  "| --- | --- | ---: | ---: | ---: | ---: | ---: |"])
    for row in report["metrics"]:
        lines.append(f"| {row['scenario']} | {row['model']} | {row['episodes']} | "
                     f"{row['mean_pnl_usd']:.2f} | {row['rmse_from_zero_usd']:.2f} | "
                     f"{row['pnl_10th_percentile_usd']:.2f} | {row['mean_turnover_shares']:.2f} |")
    lines.extend(["", "## PDE benchmark", "",
                  "| Option | Spot intervals | Variance intervals | Price error | Delta error |",
                  "| --- | ---: | ---: | ---: | ---: |"])
    for row in grids:
        lines.append(f"| {row['right']} | {row['nx']} | {row['nv']} | "
                     f"{row['price_error']:.6f} | {row['delta_error']:.6f} |")
    lines.extend(["", "## Interpretation", "",
                  "Pricing errors measure fit to each day's own calibration quotes. "
                  "Hedge P&L is evaluated on later price movements under the documented "
                  "same-snapshot execution assumption. Episode statistics are descriptive."])
    if kind == "Synthetic":
        lines.append("The quote fixture is generated with Heston and illustrates the software only.")
    with path.open("x", encoding="utf-8") as stream:
        stream.write("\n".join(lines) + "\n")


def fit_daily(sessions, panels, index_path, rate, yield_rate, holdout_start=None):
    # Calibration is chronological. It uses only the snapshot being fitted and
    # the prior fit as an optional optimiser starting point.
    index = quotes_by_time(read_csv(index_path, ("timestamp", "level")), "SPX")
    fits, fit_rows = {}, []
    previous = None
    for session in sessions:
        day = date.fromisoformat(session["date"])
        stamp = instant(session["timestamp"])
        if stamp not in index or stamp not in panels:
            raise ValueError(f"{day}: missing index or option panel at the scheduled instant.")
        spot = number(index[stamp]["level"])
        if spot <= 0:
            raise ValueError(f"{day}: SPX level must be positive.")
        chain = calibration_data(panels[stamp], day, spot)
        bs_vol, parameters, bs_prices, h_prices = fit_panel(
            spot, *chain, rate, yield_rate, previous)
        previous = parameters
        fits[day] = (bs_vol, parameters)
        bid, ask = chain[-2:]
        midpoint = (bid + ask) / 2
        split = "snapshot" if holdout_start is None else (
            "holdout" if day >= holdout_start else "development")
        for model, prices in (("Black–Scholes", bs_prices), ("Heston", h_prices)):
            fit_rows.append({
                "date": day.isoformat(), "split": split,
                "model": model, "quotes": len(bid),
                "rmse_points": float(np.sqrt(np.mean((prices - midpoint)**2))),
                "inside_spread_fraction": float(np.mean((prices >= bid) & (prices <= ask))),
                "volatility": float(bs_vol) if model == "Black–Scholes" else "",
                **dict(zip(("v0", "kappa", "theta", "xi", "rho"),
                           map(float, parameters) if model == "Heston" else [""] * 5)),
            })

    return fits, fit_rows


def run(args):
    if not all(isfinite(value) for value in (args.rate, args.dividend_yield, args.multiplier)):
        raise ValueError("Model settings must be finite.")
    if args.multiplier <= 0:
        raise ValueError("The contract multiplier must be positive.")
    panels = read_chains(args.options)
    all_sessions = list(read_csv(args.sessions, ("date", "timestamp", "spy_dividend")))
    days = [date.fromisoformat(row["date"]) for row in all_sessions]
    if days != sorted(set(days)):
        raise ValueError("Session dates must be unique and increasing.")
    episodes = list(read_csv(args.episodes, ("episode", "entry", "exit", "root", "expiry", "strike", "right")))
    if not episodes or len({row["episode"] for row in episodes}) != len(episodes):
        raise ValueError("Supply at least one episode with unique identifiers.")
    if not days or not days[0] < args.holdout_start <= days[-1]:
        raise ValueError("Provide at least one pre-holdout session and one holdout session.")

    fits, fit_rows = fit_daily(all_sessions, panels, args.index, args.rate,
                               args.dividend_yield, args.holdout_start)

    # Reuse the pilot's quote alignment on each specified episode.
    outcomes, ledgers = [], []
    with TemporaryDirectory() as temporary:
        for episode in episodes:
            entry, exit_day, expiry = (date.fromisoformat(episode[key])
                                       for key in ("entry", "exit", "expiry"))
            right, strike = episode["right"].lower(), Decimal(episode["strike"])
            if (entry not in fits or exit_day not in fits or
                    not args.holdout_start <= entry < exit_day < expiry or
                    right not in ("call", "put") or not strike.is_finite() or strike <= 0):
                raise ValueError(f"Invalid holdout episode {episode['episode']}.")
            schedule = Path(temporary) / "sessions.csv"
            if schedule.exists():
                schedule.unlink()
            write_csv(schedule, [row for row, day in zip(all_sessions, days) if entry <= day <= exit_day])
            quotes = prepare_quotes(schedule, args.options, args.index, args.spy,
                                    episode["root"], expiry, strike, right)
            deltas = {"Black–Scholes": [], "Heston": []}
            if args.pde_episode == episode["episode"]:
                deltas["Heston PDE"] = []
            for row in quotes:
                day = date.fromisoformat(row["date"])
                vol, parameters = fits[day]
                tau = (expiry - day).days / 365
                contract = (row["spx"], float(strike), tau, right == "put",
                            args.rate, args.dividend_yield)
                if not 14 <= tau * 365 + 1e-9 <= 365 + 1e-9:
                    raise ValueError("Held contracts must stay within the 14–365 day pricing window.")
                deltas["Black–Scholes"].append(black_scholes(*contract, vol)[1])
                price, delta = heston(*contract, parameters, nodes=384, cutoff=400)
                fine_price, fine_delta = heston(*contract, parameters, nodes=576, cutoff=600)
                if abs(fine_price - price) > 0.05 or abs(fine_delta - delta) > 0.002:
                    raise ValueError(f"{day}: held-contract Fourier refinement failed.")
                deltas["Heston"].append(fine_delta)
                if "Heston PDE" in deltas:
                    deltas["Heston PDE"].append(solve(
                        *contract, parameters, nx=160, nv=64, steps=120,
                        vmax=max(0.6, 2 * parameters[0], 2 * parameters[2]))[1])
            for model, series in deltas.items():
                for scenario, spread, interval in (("base", 1, 1), ("double_spy_spread", 2, 1),
                                                    ("every_other_session", 1, 2)):
                    if model == "Heston PDE" and scenario != "base":
                        continue
                    result, ledger = evaluate(
                        quotes, expiry, float(strike), right, fits[entry][0], args.rate,
                        args.dividend_yield, args.multiplier, series, spread, interval)
                    labels = dict(episode=episode["episode"], model=model, scenario=scenario)
                    outcomes.append(dict(labels, entry=entry.isoformat(), exit=exit_day.isoformat(), **result))
                    ledgers.extend(dict(labels, timestamp_utc=quote["timestamp_utc"], **row)
                                   for quote, row in zip(quotes, ledger))
    if args.pde_episode and args.pde_episode not in {row["episode"] for row in episodes}:
        raise ValueError("The requested PDE episode is absent from the manifest.")
    return fit_rows, outcomes, ledgers


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("sessions", "options", "index", "spy", "episodes", "output-dir"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    for name in ("rate", "dividend-yield", "multiplier"):
        parser.add_argument(f"--{name}", type=float, required=True)
    parser.add_argument("--holdout-start", type=date.fromisoformat, required=True)
    parser.add_argument("--data-kind", choices=("synthetic", "historical"), required=True)
    parser.add_argument("--pde-episode", help="Also simulate this episode using PDE deltas.")
    args = parser.parse_args()
    try:
        fits, outcomes, ledgers = run(args)
        grids = benchmark()
        pairs = paired_results(outcomes)
        metrics = summary_metrics(outcomes)
        report = {
            "data_kind": args.data_kind, "holdout_start": args.holdout_start.isoformat(),
            "rate": args.rate, "dividend_yield": args.dividend_yield, "multiplier": args.multiplier,
            "metrics": metrics,
            "note": "Descriptive paired results. Daily pricing errors measure fit to contemporaneous quotes.",
        }
        args.output_dir.mkdir()
        for filename, rows in (("daily_calibration", fits), ("episodes", outcomes),
                               ("hedge_ledgers", ledgers), ("pde_convergence", grids),
                               ("metrics", metrics), ("paired_results", pairs)):
            write_csv(args.output_dir / f"{filename}.csv", rows)
        write_report(args.output_dir / "report.md", report, fits, grids)
        with (args.output_dir / "report.json").open("x", encoding="utf-8") as stream:
            json.dump(report, stream, indent=2, allow_nan=False)
            stream.write("\n")
    except (ValueError, OSError, ArithmeticError, InvalidOperation, KeyError) as error:
        parser.error(str(error))
    print(f"{args.data_kind.capitalize()} comparison complete. Results in {args.output_dir}.")


if __name__ == "__main__":
    main()
