"""Fit both models to one or more snapshots without simulating a hedge."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
from datetime import date
from decimal import InvalidOperation
from math import isfinite
from pathlib import Path

from project_1_empirical_option_pricing.compare_models import fit_daily, read_chains
from project_1_empirical_option_pricing.historical_pilot import write_csv
from project_1_empirical_option_pricing.prepare_quotes import read_csv


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("sessions", "options", "index", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    for name in ("rate", "dividend-yield"):
        parser.add_argument(f"--{name}", type=float, required=True)
    args = parser.parse_args()
    try:
        sessions = list(read_csv(args.sessions, ("date", "timestamp")))
        dates = [date.fromisoformat(row["date"]) for row in sessions]
        if not dates or dates != sorted(set(dates)):
            raise ValueError("Supply one or more session dates in increasing order.")
        if not all(isfinite(x) for x in (args.rate, args.dividend_yield)):
            raise ValueError("Rates must be finite.")
        _, results = fit_daily(sessions, read_chains(args.options), args.index,
                               args.rate, args.dividend_yield)
        write_csv(args.output, results)
    except (ValueError, OSError, InvalidOperation, ArithmeticError) as error:
        parser.error(str(error))
