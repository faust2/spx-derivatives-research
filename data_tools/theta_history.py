"""Download ThetaData daily reports and optionally calibrate a five-day pilot."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
import csv
from datetime import date, datetime, timedelta
from getpass import getpass
import json
from pathlib import Path
from statistics import mean
import subprocess
import sys
from time import monotonic, sleep
from zoneinfo import ZoneInfo


HERE = Path(__file__).resolve().parent
PILOT = (date(2026, 11, 16), date(2026, 11, 20))
NY = ZoneInfo("America/New_York")


def write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def report_time(value):
    stamp = datetime.fromisoformat(value)
    if stamp.tzinfo is None:
        raise ValueError("ThetaData returned a report time without a UTC offset.")
    return stamp.astimezone(NY)


class Downloader:
    def __init__(self, client):
        self.client = client
        self.next_request = 0.0

    def fetch(self, endpoint, **arguments):
        sleep(max(0, self.next_request - monotonic()))
        self.next_request = monotonic() + 3.2
        return getattr(self.client, endpoint)(**arguments)

    def ranges(self, output, stem, endpoint, symbol, start, end):
        """Cache one request per 28-day block for the index and SPY."""
        records = {}
        cursor = start
        while cursor <= end:
            stop = min(cursor + timedelta(days=27), end)
            path = output / f"{stem}_{cursor}_{stop}.csv"
            if not path.exists():
                data = self.fetch(endpoint, symbol=symbol, start_date=cursor, end_date=stop)
                if data.is_empty():
                    raise ValueError(f"{stem}: no rows for {cursor} through {stop}.")
                save_response(data, path)
            for row in read_csv(path):
                day = report_time(row["created"]).date()
                if not cursor <= day <= stop or day in records:
                    raise ValueError(f"{stem}: unexpected or duplicate report date {day}.")
                records[day] = row
            cursor = stop + timedelta(days=1)
        return records

    def options(self, folder, day):
        path = folder / f"spx_options_{day}.csv"
        cached = path.exists()
        if not cached:
            data = self.fetch("option_history_eod", symbol="SPX", expiration="*",
                              start_date=day, end_date=day)
            if data.is_empty():
                raise ValueError(f"No SPX option rows returned for {day}.")
            save_response(data, path)
        return path, cached


def save_response(data, path):
    temporary = path.with_suffix(".partial")
    data.write_csv(temporary)
    temporary.replace(path)


def study_window(output, mode):
    path = output / "window.json"
    if path.exists():
        window = json.loads(path.read_text(encoding="utf-8"))
        if window["mode"] != mode:
            raise ValueError("The output folder belongs to a different download mode.")
        return date.fromisoformat(window["start"]), date.fromisoformat(window["end"])
    if mode == "pilot":
        start, end = PILOT
    else:
        # Exclude the current New York date and keep the lower endpoint inside
        # the advertised rolling free window.
        end = datetime.now(NY).date() - timedelta(days=1)
        start = end - timedelta(days=364)
    path.write_text(json.dumps({"mode": mode, "start": str(start), "end": str(end)},
                               indent=2) + "\n", encoding="utf-8")
    return start, end


def prepare_pilot(output, index, option_files):
    sessions, levels, contracts = [], [], []
    for day, path in sorted(option_files.items()):
        mark = index[day]
        stamp = report_time(mark["created"]).isoformat()
        sessions.append({"date": str(day), "timestamp": stamp})
        levels.append({"timestamp": stamp, "level": mark["close"]})
        for row in read_csv(path):
            if report_time(row["created"]).date() != day:
                raise ValueError(f"{path.name}: option report outside {day}.")
            contracts.append({"timestamp": stamp, "root": row["symbol"],
                              "expiry": row["expiration"], "strike": row["strike"],
                              "right": row["right"].lower(), "bid": row["bid"], "ask": row["ask"]})
    # Shared keys identify the report date for calibration only. They do not
    # synchronise the underlying market observations or imply executable quotes.
    write_csv(output / "sessions.csv", ("date", "timestamp"), sessions)
    write_csv(output / "index.csv", ("timestamp", "level"), levels)
    write_csv(output / "options.csv",
              ("timestamp", "root", "expiry", "strike", "right", "bid", "ask"), contracts)


def run_calibration(output):
    daily_file = output / "calibration.csv"
    if not daily_file.exists():
        work = output / "calibration_pending.csv"
        work.unlink(missing_ok=True)
        subprocess.run([
            sys.executable, str(_ROOT / "project_1_empirical_option_pricing" / "calibrate_snapshots.py"),
            "--sessions", str(output / "sessions.csv"),
            "--options", str(output / "options.csv"),
            "--index", str(output / "index.csv"),
            "--output", str(work), "--rate", "0.04", "--dividend-yield", "0.015",
        ], check=True)
        work.replace(daily_file)
    fits = {}
    for row in read_csv(daily_file):
        model = "Heston" if row["model"] == "Heston" else "Black-Scholes"
        fits.setdefault(row["date"], {})[model] = row
    heading = "| Session | Eligible quotes | Black–Scholes RMSE | Heston RMSE |"
    lines = ["# Five-day ThetaData calibration", "",
             "Daily same-snapshot pricing RMSE in SPX index points. "
             "Illustrative annual rate 4% and dividend yield 1.5%. "
             "This report contains pricing fits only.", "", heading,
             "| --- | ---: | ---: | ---: |"]
    bs_errors, h_errors = [], []
    for day, pair in sorted(fits.items()):
        bs, heston = pair["Black-Scholes"], pair["Heston"]
        if bs["quotes"] != heston["quotes"]:
            raise ValueError(f"{day}: the two pricing fits used different quote counts.")
        bs_errors.append(float(bs["rmse_points"]))
        h_errors.append(float(heston["rmse_points"]))
        lines.append(f"| {day} | {bs['quotes']} | {bs_errors[-1]:.2f} | {h_errors[-1]:.2f} |")
    if set(fits) != {row["date"] for row in read_csv(output / "sessions.csv")}:
        raise ValueError("Calibration output does not cover the requested pilot sessions.")
    lines.extend(["", f"Mean daily RMSE: Black–Scholes {mean(bs_errors):.2f}, "
                  f"Heston {mean(h_errors):.2f} index points."])
    (output / "comparison.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    for line in lines[4:]:
        print(line.replace("–", "-"))


def run(mode, output, downloader, start, end):
    raw = output / "raw"
    raw.mkdir(exist_ok=True)
    index = downloader.ranges(raw, "spx_index", "index_history_eod", "SPX", start, end)
    spy = downloader.ranges(raw, "spy_shares", "stock_history_eod", "SPY", start, end)
    days = sorted(set(index) | set(spy))
    if mode == "pilot":
        days = [start + timedelta(days=offset) for offset in range(5)]
    if not days:
        raise ValueError("No sessions returned by either underlying feed.")

    records, option_files = [], {}
    failed = 0
    for day in days:
        record = {"date": str(day), "spx_index": day in index, "spy_shares": day in spy,
                  "option_file": "", "status": ""}
        if day not in index or day not in spy:
            record["status"] = "missing underlying report"
            failed += 1
        else:
            try:
                path, cached = downloader.options(raw, day)
                option_files[day] = path
                record.update(option_file=path.name, status="saved")
                print(f"{day}: {'already saved' if cached else 'downloaded'}", flush=True)
            except Exception as error:
                record["status"] = f"option request failed ({type(error).__name__})"
                failed += 1
                print(f"{day}: {record['status']}", flush=True)
        records.append(record)
        write_csv(output / "download_status.csv", tuple(record), records)
        if failed >= 3:
            print("Stopped after three missing or failed requests. Resume using the same command.")
            break
    print(f"Saved {len(option_files)} of {len(days)} listed sessions. See {output / 'download_status.csv'}.")
    if failed or len(option_files) != len(days):
        return 1
    if mode == "pilot":
        prepare_pilot(output, index, option_files)
        print("Fitting both models. This can take a few minutes.", flush=True)
        run_calibration(output)
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("pilot", "year"))
    args = parser.parse_args()
    output = _ROOT / "data" / ("theta_five_day" if args.mode == "pilot" else "theta_year")
    try:
        from thetadata import ThetaClient
        output.mkdir(exist_ok=True)
        start, end = study_window(output, args.mode)
        print(f"Requested report dates: {start} through {end}.")
        client = ThetaClient(email=input("ThetaData email: ").strip(),
                             password=getpass("ThetaData password: "),
                             dataframe_type="polars")
        return run(args.mode, output, Downloader(client), start, end)
    except ModuleNotFoundError as error:
        print(f"Missing Python module: {error.name}.", file=sys.stderr)
    except subprocess.CalledProcessError:
        print("Calibration stopped. See the calibration error above. The downloads were saved.",
              file=sys.stderr)
    except Exception as error:
        # Provider exceptions may contain request/authentication details.
        message = str(error) if isinstance(error, (OSError, ValueError, KeyError)) else type(error).__name__
        print(f"ThetaData run stopped: {message}", file=sys.stderr)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
