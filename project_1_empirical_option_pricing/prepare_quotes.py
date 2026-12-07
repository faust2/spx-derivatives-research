"""Align normalised market snapshots against an explicit session schedule."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import csv
from datetime import date, datetime, timezone
from decimal import Decimal
from math import isfinite


def read_csv(path, fields):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None or not set(fields).issubset(reader.fieldnames):
            raise ValueError(f"{path}: required columns are {', '.join(fields)}")
        for line, row in enumerate(reader, start=2):
            if None in row or any(not row[field] or not row[field].strip() for field in fields):
                raise ValueError(f"{path}, row {line}: incomplete or malformed row")
            yield {field: row[field].strip() for field in fields}


def instant(value):
    if value.endswith("Z"):
        value = value[:-1] + "+00:00"
    stamp = datetime.fromisoformat(value)
    if stamp.utcoffset() is None:
        raise ValueError(f"Timestamp requires a UTC offset: {value}")
    return stamp.astimezone(timezone.utc)


def number(value):
    result = float(value)
    if not isfinite(result):
        raise ValueError(f"Expected a finite number, got {value}")
    return result


def quotes_by_time(rows, label):
    indexed = {}
    for row in rows:
        stamp = instant(row["timestamp"])
        if stamp in indexed:
            raise ValueError(f"Duplicate {label} quote at {stamp.isoformat()}")
        indexed[stamp] = row
    return indexed


def prepare_quotes(sessions, options, index, spy, root, expiry, strike, right):
    schedule = list(read_csv(sessions, ("date", "timestamp", "spy_dividend")))
    if len(schedule) < 2:
        raise ValueError("The session schedule requires at least two dates.")
    expected = {}
    previous_date = None
    previous_stamp = None
    for row in schedule:
        day = date.fromisoformat(row["date"])
        stamp = instant(row["timestamp"])
        if day >= expiry or (previous_date is not None and day <= previous_date):
            raise ValueError("Session dates must strictly increase and precede expiry.")
        if previous_stamp is not None and stamp <= previous_stamp:
            raise ValueError("Session snapshot times must strictly increase.")
        # A US session can cross midnight UTC. The schedule supplies the exchange date.
        if abs((stamp.date() - day).days) > 1:
            raise ValueError(f"Snapshot timestamp conflicts with session date {day}.")
        dividend = number(row["spy_dividend"])
        if dividend < 0:
            raise ValueError(f"Negative SPY dividend on {day}.")
        expected[stamp] = (day, dividend)
        previous_date, previous_stamp = day, stamp

    option_rows = read_csv(options, ("timestamp", "root", "expiry", "strike", "right", "bid", "ask"))
    selected = (
        row for row in option_rows
        if row["root"].upper() == root.upper()
        and date.fromisoformat(row["expiry"]) == expiry
        and Decimal(row["strike"]) == strike
        and row["right"].lower() in {right, right[0]}
    )
    feeds = {
        "option": quotes_by_time(selected, "option"),
        "SPX": quotes_by_time(read_csv(index, ("timestamp", "level")), "SPX"),
        "SPY": quotes_by_time(read_csv(spy, ("timestamp", "bid", "ask")), "SPY"),
    }

    aligned = []
    for stamp, (day, dividend) in expected.items():
        missing = [label for label, feed in feeds.items() if stamp not in feed]
        if missing:
            raise ValueError(f"Missing {', '.join(missing)} at {stamp.isoformat()} ({day}).")
        option, spx, hedge = (feeds[label][stamp] for label in ("option", "SPX", "SPY"))
        if number(option["bid"]) <= 0 or number(hedge["bid"]) <= 0:
            raise ValueError(f"Selected contract and hedge require positive bids on {day}.")
        aligned.append({
            "date": day.isoformat(),
            "spx": number(spx["level"]),
            "spy_bid": number(hedge["bid"]),
            "spy_ask": number(hedge["ask"]),
            "option_bid": number(option["bid"]),
            "option_ask": number(option["ask"]),
            "spy_dividend": dividend,
            "timestamp_utc": stamp.isoformat(),
        })
    return aligned
