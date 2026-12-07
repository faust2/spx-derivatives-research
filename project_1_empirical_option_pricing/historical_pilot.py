"""Run and reconcile the single-contract historical hedge offline."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
import csv
from datetime import date
from decimal import Decimal, InvalidOperation
import json
from pathlib import Path

from project_1_empirical_option_pricing.backtest import simulate
from project_1_empirical_option_pricing.prepare_quotes import prepare_quotes
from project_1_empirical_option_pricing.reconcile_ledger import reconcile


def write_csv(path, rows):
    with path.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("sessions", "options", "index", "spy", "output-dir"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--root", required=True)
    parser.add_argument("--expiry", type=date.fromisoformat, required=True)
    parser.add_argument("--strike", type=Decimal, required=True)
    parser.add_argument("--right", choices=("call", "put"), required=True)
    for name in ("volatility", "rate", "dividend-yield", "multiplier"):
        parser.add_argument(f"--{name}", type=float, required=True)
    parser.add_argument("--data-kind", choices=("synthetic", "historical"), required=True)
    args = parser.parse_args()
    try:
        quotes = prepare_quotes(args.sessions, args.options, args.index, args.spy,
                                args.root, args.expiry, args.strike, args.right)
        ledger = simulate(quotes, args.expiry, float(args.strike), args.right,
                          args.volatility, args.rate, args.dividend_yield, args.multiplier)
        attribution = reconcile(quotes, ledger, args.rate, args.multiplier)
        report = {
            "data_kind": args.data_kind,
            "sessions": len(quotes),
            "first_date": quotes[0]["date"],
            "last_date": quotes[-1]["date"],
            "contract": {"root": args.root, "expiry": args.expiry.isoformat(),
                         "strike": str(args.strike), "right": args.right,
                         "multiplier": args.multiplier},
            "model_inputs": {"volatility": args.volatility, "rate": args.rate,
                             "dividend_yield": args.dividend_yield},
            "reconciliation": "passed",
            "cash_attribution_usd": attribution,
        }
        args.output_dir.mkdir()
        write_csv(args.output_dir / "aligned_quotes.csv", quotes)
        write_csv(args.output_dir / "ledger.csv", ledger)
        with (args.output_dir / "reconciliation.json").open("x", encoding="utf-8") as stream:
            json.dump(report, stream, indent=2, allow_nan=False)
            stream.write("\n")
    except (OSError, ValueError, TypeError, KeyError, InvalidOperation, OverflowError) as error:
        parser.error(str(error))
    print(f"{args.data_kind.capitalize()} pilot: {len(quotes)} snapshots, "
          f"closing P&L USD {attribution['closing_pnl']:,.2f}. Cash ledger reconciled.")


if __name__ == "__main__":
    main()
