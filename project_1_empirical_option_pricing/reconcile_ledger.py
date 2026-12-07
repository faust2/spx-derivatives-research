"""Check ledger identities and attribute closing P&L to cash movements."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


from datetime import date
from math import exp, isclose


def reconcile(quotes, ledger, rate, multiplier, *, rebalance_every=1):
    if len(quotes) != len(ledger) or len(ledger) < 2:
        raise ValueError("Reconciliation requires one ledger row per quote and at least two rows.")

    def check(actual, expected, day, field):
        if not isclose(float(actual), expected, rel_tol=1e-12, abs_tol=1e-7):
            raise ValueError(f"{day}: {field} is {actual}, expected {expected}")

    totals = dict(option_cash=0.0, spy_midpoint_cash=0.0, spy_spread_cost=0.0,
                  dividend_cash=0.0, financing_cash=0.0)
    previous_day = None
    cash = shares = 0.0
    for i, (quote, row) in enumerate(zip(quotes, ledger)):
        day = date.fromisoformat(quote["date"])
        if row["date"] != quote["date"]:
            raise ValueError(f"Ledger date does not match quote date {day}")
        bid, ask = float(quote["spy_bid"]), float(quote["spy_ask"])
        midpoint = (bid + ask) / 2
        trade = float(row["spy_trade_shares"])
        fill = ask if trade > 0 else bid if trade < 0 else midpoint
        if trade:
            check(row["spy_fill_price"], fill, day, "SPY fill")
        elif row["spy_fill_price"] != "":
            raise ValueError(f"{day}: SPY fill price present without a trade")
        option = 0.0
        if i == 0:
            option = -multiplier * float(quote["option_ask"])
        closing = i == len(ledger) - 1
        if closing:
            option = multiplier * float(quote["option_bid"])

        dividend = shares * float(quote["spy_dividend"])
        growth = exp(rate * (day - previous_day).days / 365) if previous_day else 1.0
        financing = cash * (growth - 1)
        spread = abs(trade) * (ask - bid) / 2
        next_shares = shares + trade
        target = shares
        if i % rebalance_every == 0:
            target = -multiplier * float(row["spx_delta"]) * float(quote["spx"]) / midpoint
        if closing:
            target = 0.0
        check(next_shares, target, day, "SPY hedge target")
        cash = cash * growth + dividend + option - trade * fill
        option_value = 0.0 if closing else multiplier * (
            float(quote["option_bid"]) + float(quote["option_ask"])) / 2
        for field, expected in {
            "option_cash": option, "dividend_cash": dividend,
            "financing_cash": financing, "spy_spread_cost": spread,
            "spy_shares": next_shares, "cash": cash,
            "portfolio_value": cash + next_shares * midpoint + option_value,
        }.items():
            check(row[field], expected, day, field)

        totals["option_cash"] += option
        totals["spy_midpoint_cash"] -= trade * midpoint
        totals["spy_spread_cost"] += spread
        totals["dividend_cash"] += dividend
        totals["financing_cash"] += financing
        previous_day, shares = day, next_shares

    check(shares, 0.0, previous_day, "closing shares")
    explained = (totals["option_cash"] + totals["spy_midpoint_cash"] - totals["spy_spread_cost"]
                 + totals["dividend_cash"] + totals["financing_cash"])
    check(cash, explained, previous_day, "closing P&L")
    return dict(totals, closing_pnl=float(ledger[-1]["cash"]))
