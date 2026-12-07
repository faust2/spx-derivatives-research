"""Simulate a long SPX option delta-hedged with SPY shares."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))

import argparse
import csv
from datetime import date
from math import erf, exp, isfinite, log, sqrt
from pathlib import Path


def black_scholes_delta(spot, strike, years, volatility, rate, yield_rate, right):
    d1 = (log(spot / strike) + (rate - yield_rate + volatility**2 / 2) * years)
    d1 /= volatility * sqrt(years)
    call_delta = (1 + erf(d1 / sqrt(2))) / 2
    return exp(-yield_rate * years) * (call_delta - int(right == "put"))


def simulate(rows, expiry, strike, right, volatility, rate, yield_rate, multiplier,
             *, deltas=None, rebalance_every=1):
    if not all(isfinite(x) for x in (strike, volatility, rate, yield_rate, multiplier)):
        raise ValueError("Model inputs must be finite.")
    if min(strike, volatility, multiplier) <= 0 or right not in ("call", "put"):
        raise ValueError("Use positive strike, volatility and multiplier, and a call or put.")
    if len(rows) < 2:
        raise ValueError("Provide at least two snapshots.")

    if rebalance_every < 1 or (deltas is not None and len(deltas) != len(rows)):
        raise ValueError("Invalid rebalance interval or missing model deltas.")

    cash = shares = 0.0
    previous_date = None
    ledger = []
    for index, row in enumerate(rows):
        day = date.fromisoformat(row["date"])
        if day >= expiry or (previous_date is not None and day <= previous_date):
            raise ValueError("Quote dates must strictly increase and precede expiry.")
        numeric_fields = ("spx", "spy_bid", "spy_ask", "option_bid", "option_ask", "spy_dividend")
        spx, spy_bid, spy_ask, option_bid, option_ask, dividend = (
            float(row[key]) for key in numeric_fields
        )
        if not all(isfinite(x) for x in (spx, spy_bid, spy_ask, option_bid, option_ask, dividend)):
            raise ValueError(f"Non-finite market input on {day}.")
        if spx <= 0 or not 0 < spy_bid <= spy_ask or not 0 <= option_bid <= option_ask or dividend < 0:
            raise ValueError(f"Invalid market inputs on {day}.")

        years = (expiry - day).days / 365
        elapsed = (day - previous_date).days / 365 if previous_date else 0
        financing = cash * (exp(rate * elapsed) - 1)
        dividend_cash = shares * dividend
        option_cash = 0.0
        if index == 0:
            option_cash = -multiplier * option_ask
        closing = index == len(rows) - 1
        if closing:
            option_cash = multiplier * option_bid

        spy_mid = (spy_bid + spy_ask) / 2
        delta = (black_scholes_delta(spx, strike, years, volatility, rate, yield_rate, right)
                 if deltas is None else float(deltas[index]))
        if not isfinite(delta):
            raise ValueError(f"Non-finite option delta on {day}.")
        # Approximate local dSPX/dSPY by assuming equal percentage moves.
        target = shares
        if index % rebalance_every == 0:
            target = -multiplier * delta * spx / spy_mid
        if closing:
            target = 0.0
        trade = target - shares
        fill = spy_ask if trade > 0 else spy_bid if trade < 0 else spy_mid
        cash += financing + dividend_cash + option_cash - trade * fill
        shares = target
        option_mark = 0.0 if closing else multiplier * (option_bid + option_ask) / 2
        ledger.append({
            "date": day.isoformat(),
            "spx_delta": delta,
            "spy_trade_shares": trade,
            "spy_fill_price": fill if trade else "",
            "spy_spread_cost": trade * (fill - spy_mid),
            "spy_shares": shares,
            "dividend_cash": dividend_cash,
            "financing_cash": financing,
            "option_cash": option_cash,
            "cash": cash,
            "portfolio_value": cash + shares * spy_mid + option_mark,
        })
        previous_date = day
    return ledger


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("quotes", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--expiry", type=date.fromisoformat, required=True)
    parser.add_argument("--strike", type=float, required=True)
    parser.add_argument("--right", choices=("call", "put"), required=True)
    parser.add_argument("--volatility", type=float, required=True)
    parser.add_argument("--rate", type=float, required=True)
    parser.add_argument("--dividend-yield", type=float, required=True)
    parser.add_argument("--multiplier", type=float, required=True)
    args = parser.parse_args()
    try:
        if args.quotes.resolve() == args.output.resolve():
            raise ValueError("Use a separate file for the output ledger.")
        with args.quotes.open(newline="", encoding="utf-8-sig") as stream:
            ledger = simulate(list(csv.DictReader(stream)), args.expiry, args.strike,
                              args.right, args.volatility, args.rate,
                              args.dividend_yield, args.multiplier)
        with args.output.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=ledger[0].keys())
            writer.writeheader()
            writer.writerows(ledger)
    except (OSError, KeyError, ValueError, TypeError, OverflowError) as error:
        parser.error(str(error))
    print(f"Simulated closing P&L: ${ledger[-1]['cash']:,.2f}")


if __name__ == "__main__":
    main()
