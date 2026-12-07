"""Project 2 pilot: turn one ThetaData SPX chain into observed volatility smiles."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
from collections import Counter, defaultdict
import csv
from datetime import date, datetime
from math import exp, isfinite, log
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from scipy.optimize import brentq

from shared.pricing import black_scholes


HERE = Path(__file__).resolve().parent
DEFAULT_DATE = date(2026, 11, 16)


def rows(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        yield from csv.DictReader(stream)


def write(path, records):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)


def implied_vol(price, forward, strike, dt, discount, put):
    lower = discount * max(strike - forward if put else forward - strike, 0)
    upper = discount * (strike if put else forward)
    if not lower < price < upper:
        raise ValueError("Premium outside the finite positive volatility bounds.")

    def residual(vol):
        # With r=q=0 the existing pricer returns the undiscounted Black price.
        return discount * black_scholes(forward, strike, dt, put, 0, 0, vol)[0] - price

    return brentq(residual, 1e-8, 10, xtol=1e-10)


def load_chain(raw, day):
    by_expiry = defaultdict(dict)
    counts = Counter()
    for row in rows(raw / f"spx_options_{day}.csv"):
        if datetime.fromisoformat(row["created"]).date() != day:
            raise ValueError("The option file contains a different report date.")
        expiry = date.fromisoformat(row["expiration"])
        dte = (expiry - day).days
        bid, ask, strike = (float(row[key]) for key in ("bid", "ask", "strike"))
        right = {"C": "CALL", "P": "PUT"}.get(row["right"].upper(), row["right"].upper())
        root = row["symbol"].upper()
        if not (14 <= dte <= 365 and right in ("CALL", "PUT")
                and all(isfinite(x) for x in (bid, ask, strike)) and strike > 0
                and 0 < bid <= ask and ask - bid <= 0.4 * (ask + bid) / 2):
            counts["quote filter"] += 1
            continue
        record = by_expiry[root, expiry]
        key = (strike, right)
        quote = (bid, ask)
        if key in record and record[key] != quote:
            # Keep ambiguous duplicate contracts out of parity and IV inversion.
            record[key] = None
            counts["conflicting duplicate"] += 1
        else:
            record[key] = quote
    return by_expiry, counts


def parity_forward(panel, spot, discount):
    intervals = []
    for (strike, right), call in panel.items():
        put = panel.get((strike, "PUT"))
        if (right != "CALL" or not call or not put or abs(log(strike / spot)) > 0.05):
            continue
        low = strike + (call[0] - put[1]) / discount
        high = strike + (call[1] - put[0]) / discount
        if low > 0:
            intervals.append((abs(log(strike / spot)), high - low, low, high))
    nearest = sorted(intervals)[:12]
    if len(nearest) < 3:
        raise ValueError("Fewer than three near-spot call–put pairs.")
    forward = median((low + high) / 2 for _, _, low, high in nearest)
    inside = sum(low <= forward <= high for _, _, low, high in nearest)
    return forward, len(nearest), inside


def analyse(raw, day, rate):
    marks = [float(row["close"]) for file in raw.glob("spx_index_*.csv")
             for row in rows(file) if datetime.fromisoformat(row["created"]).date() == day]
    if len(marks) != 1 or not isfinite(marks[0]) or marks[0] <= 0:
        raise ValueError(f"Expected one positive SPX index close on {day}.")
    panels, counts = load_chain(raw, day)
    smiles, diagnostics = {}, []
    for (root, expiry), panel in sorted(panels.items()):
        dte = (expiry - day).days
        dt = dte / 365
        discount = exp(-rate * dt)
        diag = dict(root=root, expiry=expiry, days_to_expiry=dte, forward="",
                    parity_pairs="", parity_inside="", plotted_quotes=0, status="")
        diagnostics.append(diag)
        try:
            forward, pairs, inside = parity_forward(panel, marks[0], discount)
        except ValueError as error:
            diag["status"] = str(error)
            continue
        diag.update(forward=forward, parity_pairs=pairs, parity_inside=inside)
        wing = []
        for (strike, right), quote in sorted(panel.items()):
            put = right == "PUT"
            moneyness = log(strike / forward)
            if quote is None or abs(moneyness) > 0.18 or put != (strike < forward):
                continue
            bid, ask = quote
            try:
                low, mid, high = [implied_vol(p, forward, strike, dt, discount, put)
                                  for p in (bid, (bid + ask) / 2, ask)]
            except ValueError:
                counts["IV bounds or bracket"] += 1
                continue
            wing.append(dict(date=day, root=root, expiry=expiry, days_to_expiry=dte,
                             strike=strike, right=right, forward=forward, log_moneyness=moneyness,
                             bid=bid, ask=ask, iv_bid=low, iv_mid=mid, iv_ask=high))
        diag["plotted_quotes"] = len(wing)
        puts = sum(row["right"] == "PUT" for row in wing)
        if min(puts, len(wing) - puts) >= 3:
            smiles[root, expiry] = wing
            diag["status"] = "usable smile"
        else:
            diag["status"] = "fewer than three usable quotes on one wing"
    return smiles, diagnostics, counts


def choose_smiles(smiles):
    remaining = list(smiles.values())
    selected = []
    for target in (30, 60, 90, 180):
        if not remaining:
            break
        best = min(remaining, key=lambda smile: (
            abs(smile[0]["days_to_expiry"] - target), -len(smile), smile[0]["root"]))
        selected.append(best)
        remaining.remove(best)
    return sorted(selected, key=lambda smile: smile[0]["days_to_expiry"])


def plot(selected, day, output):
    paper, ink, blue = "#F3F7FA", "#132742", "#075C9F"
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True, sharey=True,
                             facecolor=paper)
    fig.subplots_adjust(left=.09, right=.95, top=.80, bottom=.15, hspace=.43, wspace=.21)
    fig.text(.09, .93, "The SPX volatility smile across expiries",
             fontsize=25, fontweight="bold", color=ink)
    fig.text(.09, .875, f"{day:%d %B %Y}  •  Dots show quote-implied volatilities. "
             "Vertical bars show the bid–ask range.", fontsize=11, color=ink)
    for ax, smile in zip(axes.flat, selected):
        info = smile[0]
        x, low, mid, high = ([row[field] for row in smile] for field in
                             ("log_moneyness", "iv_bid", "iv_mid", "iv_ask"))
        ax.vlines(x, low, high, color=blue, alpha=.40, lw=1)
        ax.scatter(x, mid, s=15, color=blue, edgecolor="white", linewidth=.25, zorder=3)
        ax.axvline(0, color="#6E8196", lw=1, ls="--")
        ax.set_title(f"{info['expiry']:%d %b %Y} · {info['days_to_expiry']} days · {info['root']}",
                     loc="left", fontsize=12, fontweight="bold", color=ink)
        ax.grid(color="#DFE7EE")
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.yaxis.set_major_formatter(PercentFormatter(1))
    for ax in list(axes.flat)[len(selected):]:
        ax.set_visible(False)
    fig.supxlabel("Log strike / forward  •  zero marks the forward level", y=.084, fontsize=11)
    fig.supylabel("Annualised implied volatility", x=.027, fontsize=11)
    fig.text(.09, .032, "Source: ThetaData end-of-day reports. Forwards estimated from call–put pairs.",
             fontsize=9, color=ink)
    for suffix in ("png", "pdf"):
        fig.savefig(output / f"spx_implied_volatility_smiles.{suffix}", dpi=210, facecolor=paper)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--date", type=date.fromisoformat, default=DEFAULT_DATE)
    parser.add_argument("--rate", type=float, default=.04)
    args = parser.parse_args()
    if not isfinite(args.rate):
        parser.error("The rate must be finite.")
    output = _ROOT / "project_2_volatility_surface_validation" / "results" / "project2_smiles" / str(args.date)
    try:
        smiles, diagnostics, counts = analyse(_ROOT / "data" / "theta_year" / "raw", args.date, args.rate)
        if not diagnostics:
            raise ValueError("No expiry survived the initial quote filters.")
        output.mkdir(parents=True, exist_ok=True)
        write(output / "expiry_diagnostics.csv", diagnostics)
        if not smiles:
            raise ValueError(f"No usable smile. See {output / 'expiry_diagnostics.csv'}.")
        write(output / "implied_volatility.csv", [row for smile in smiles.values() for row in smile])
        selected = choose_smiles(smiles)
        plot(selected, args.date, output)
        summary = ["# SPX implied volatility pilot", "",
                   f"Date: {args.date}. Discount rate: {args.rate:.2%} constant. "
                   "Maturity uses calendar days divided by 365.", "",
                   "Forward estimates use the median midpoint of the parity intervals from "
                   "up to 12 nearest-spot call–put pairs, separately by expiry and root. "
                   "The diagnostics show how many of those intervals contain the estimated forward. "
                   "Zero coverage flags inconsistency in the input quotes or discount assumption.", "",
                   "The plotted points use puts below and calls at or above the forward. "
                   "Only quotes with finite implied volatilities at bid, midpoint and ask are shown. "
                   "The plots show individual expiry slices. Interpolation and static-arbitrage "
                   "validation are later milestones.", "",
                   f"Usable slices: {len(smiles)}. Plotted slices: {len(selected)}.",
                   *[f"{reason}: {count}" for reason, count in sorted(counts.items())]]
        (output / "report.md").write_text("\n".join(summary) + "\n", encoding="utf-8")
        print(f"Built {len(smiles)} usable expiry slices and plotted {len(selected)}.")
        print(f"Open {output / 'spx_implied_volatility_smiles.png'}")
    except (OSError, ValueError, ArithmeticError, KeyError) as error:
        parser.exit(1, f"Project 2 pilot stopped: {error}\n")


if __name__ == "__main__":
    main()
