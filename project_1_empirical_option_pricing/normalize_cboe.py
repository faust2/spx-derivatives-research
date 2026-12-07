"""Convert Cboe Option EOD Summary CSVs to the project's 15:45 inputs."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
from datetime import date, datetime, time, timedelta
from pathlib import Path

from project_1_empirical_option_pricing.historical_pilot import write_csv
from project_1_empirical_option_pricing.prepare_quotes import number, read_csv


def normalize(files, schedule, output):
    by_day = {}
    for row in read_csv(schedule, ("date", "timestamp", "spy_dividend")):
        day = date.fromisoformat(row["date"])
        stamp = datetime.fromisoformat(row["timestamp"])
        if (stamp.date() != day or stamp.time() != time(15, 45)
                or stamp.utcoffset() not in (timedelta(hours=-4), timedelta(hours=-5))):
            raise ValueError(f"{day}: supply the 15:45 New York timestamp with its UTC offset.")
        if day in by_day:
            raise ValueError(f"Duplicate schedule date {day}.")
        by_day[day] = row["timestamp"]
    if not by_day:
        raise ValueError("Supply at least one scheduled date.")

    options, spots, hedge_quotes = [], {}, {}
    fields = ("underlying_symbol", "quote_date", "root", "expiration", "strike",
              "option_type", "bid_1545", "ask_1545", "underlying_bid_1545", "underlying_ask_1545")
    for path in files:
        for row in read_csv(path, fields):
            day = date.fromisoformat(row["quote_date"])
            symbol = row["underlying_symbol"].upper()
            if day not in by_day or symbol not in ("^SPX", "SPX", "SPY"):
                continue
            stamp = by_day[day]
            bid = number(row["underlying_bid_1545"])
            ask = number(row["underlying_ask_1545"])
            if 0 < bid <= ask:
                market = hedge_quotes if symbol == "SPY" else spots
                quote = (bid, ask) if symbol == "SPY" else (bid + ask) / 2
                if market.setdefault(day, quote) != quote:
                    raise ValueError(f"{day}: conflicting underlying quotes for {symbol}.")
            if symbol != "SPY":
                options.append(dict(timestamp=stamp, root=row["root"], expiry=row["expiration"],
                                    strike=row["strike"], right=row["option_type"],
                                    bid=row["bid_1545"], ask=row["ask_1545"]))
    for day in by_day:
        if day not in spots or day not in hedge_quotes:
            raise ValueError(f"{day}: need positive 15:45 ^SPX and SPY underlying quotes.")
    if not options:
        raise ValueError("No SPX option quotes match the schedule.")
    output.mkdir()
    write_csv(output / "options.csv", options)
    write_csv(output / "index.csv", [
        dict(timestamp=stamp, level=spots[day]) for day, stamp in by_day.items()])
    write_csv(output / "spy.csv", [
        dict(timestamp=stamp, bid=hedge_quotes[day][0], ask=hedge_quotes[day][1])
        for day, stamp in by_day.items()])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sessions", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("files", type=Path, nargs="+")
    args = parser.parse_args()
    try:
        normalize(args.files, args.sessions, args.output_dir)
    except (OSError, ValueError) as error:
        parser.error(str(error))
