"""Create deterministic fictional quote files for the full offline experiment."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
from datetime import date, timedelta
from pathlib import Path

from project_1_empirical_option_pricing.historical_pilot import write_csv
from shared.pricing import heston


def generate(output):
    spots = [5500, 5460, 5530, 5575, 5490, 5435, 5485, 5510, 5450, 5470, 5535, 5505]
    days = [date(2025, 4, 1) + timedelta(days=i) for i in range(16)]
    days = [day for day in days if day.weekday() < 5]
    expiries = [date(2025, 5, 16), date(2025, 6, 20), date(2025, 9, 19)]
    sessions, indices, spy, options = [], [], [], []
    for i, (day, spot) in enumerate(zip(days, spots)):
        stamp = f"{day}T15:45:00-04:00"
        sessions.append(dict(date=day.isoformat(), timestamp=stamp, spy_dividend=0.65 if i == 7 else 0))
        indices.append(dict(timestamp=f"{day}T19:45:00Z", level=spot))
        midpoint = spot / 10 + 0.07 * ((i % 3) - 1)
        spy.append(dict(timestamp=stamp, bid=round(midpoint - .02, 2), ask=round(midpoint + .02, 2)))
        parameters = (0.04 + (i % 4) * .002, 1.6, .045, .35, -.65)
        for expiry in expiries:
            for strike in range(5000, 6100, 100):
                for right in ("call", "put"):
                    price, _ = heston(spot, strike, (expiry - day).days / 365, right == "put",
                                      .04, .015, parameters, nodes=384, cutoff=400)
                    mid = round(float(price), 2)
                    options.append(dict(timestamp=stamp, root="SPX", expiry=expiry.isoformat(),
                                        strike=strike, right=right, bid=max(0, round(mid - .6, 2)),
                                        ask=round(mid + .6, 2)))
    episodes = [
        dict(episode=f"example_{i+1}", entry=days[start].isoformat(),
             exit=days[start+2].isoformat(), root="SPX", expiry=expiries[i].isoformat(),
             strike=strike, right=right)
        for i, (start, strike, right) in enumerate(
            ((3, 5500, "call"), (6, 5400, "put"), (9, 5600, "call")))
    ]
    output.mkdir()
    for name, rows in (("sessions", sessions), ("index", indices), ("spy", spy),
                       ("options", options), ("episodes", episodes)):
        write_csv(output / f"{name}.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        generate(args.output)
    except OSError as error:
        parser.error(str(error))
