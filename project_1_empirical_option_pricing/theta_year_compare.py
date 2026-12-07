"""Compare daily SPX pricing fits using the already downloaded ThetaData files."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


from datetime import date
from math import isfinite
from pathlib import Path
from statistics import mean, median
import subprocess
import sys
from tempfile import TemporaryDirectory

from data_tools.theta_history import prepare_pilot, read_csv, report_time, write_csv


HERE = Path(__file__).resolve().parent
BS = "Black–Scholes"
HESTON = "Heston"
RATE = 0.04
YIELD = 0.015


def inputs(directory):
    raw = directory / "raw"
    index = {}
    for file in sorted(raw.glob("spx_index_*.csv")):
        for row in read_csv(file):
            day = report_time(row["created"]).date()
            if day in index:
                raise ValueError(f"Duplicate SPX index report on {day}.")
            index[day] = row

    manifest = read_csv(directory / "download_status.csv")
    if not manifest:
        raise ValueError("The download manifest is empty.")
    dates = [date.fromisoformat(row["date"]) for row in manifest]
    if dates != sorted(set(dates)):
        raise ValueError("The download manifest contains duplicate or unordered dates.")
    return raw, index, list(zip(dates, manifest))


def audit_pair(file, day):
    rows = read_csv(file)
    if len(rows) != 2 or {row["model"] for row in rows} != {BS, HESTON}:
        raise ValueError("Expected one result for each model.")
    if any(row["date"] != str(day) for row in rows):
        raise ValueError("Saved calibration contains the wrong report date.")
    counts = [int(row["quotes"]) for row in rows]
    if counts[0] != counts[1] or counts[0] < 10:
        raise ValueError("Model quote counts differ or are too small.")
    for row in rows:
        error = float(row["rmse_points"])
        fraction = float(row["inside_spread_fraction"])
        if not isfinite(error) or error < 0 or not 0 <= fraction <= 1:
            raise ValueError("Invalid pricing diagnostics.")
    return rows


def process_day(day, index, options, completed, logs):
    final = completed / f"{day}.csv"
    if final.exists():
        return audit_pair(final, day)

    with TemporaryDirectory() as temporary:
        work = Path(temporary)
        prepare_pilot(work, index, {day: options})
        result = work / "calibration.csv"
        with (logs / f"{day}.txt").open("w", encoding="utf-8") as log:
            job = subprocess.run([
                sys.executable, str(_ROOT / "project_1_empirical_option_pricing" / "calibrate_snapshots.py"),
                "--sessions", str(work / "sessions.csv"),
                "--options", str(work / "options.csv"),
                "--index", str(work / "index.csv"),
                "--output", str(result), "--rate", str(RATE), "--dividend-yield", str(YIELD),
            ], stdout=log, stderr=subprocess.STDOUT, check=False)
        if job.returncode:
            raise ValueError(f"Calibration stopped. See logs/{day}.txt.")
        rows = audit_pair(result, day)
        pending = final.with_suffix(".partial")
        write_csv(pending, rows[0].keys(), rows)
        pending.replace(final)
    return rows


def report(output, pairs, status, expected):
    lines = ["# ThetaData year-long pricing comparison", "",
             f"Completed {len(pairs)} of {expected} listed sessions.",
             "", "Each session is calibrated independently using that day's eligible quotes. "
             "These are same-day pricing fits from end-of-day reports. "
             "The study assumes a constant annual rate of 4% and dividend yield of 1.5%. "
             "No historical hedge is simulated.", ""]
    if pairs:
        bs, h = ([float(pair[model]["rmse_points"]) for _, pair in pairs]
                 for model in (BS, HESTON))
        wins = sum(h_i < bs_i for bs_i, h_i in zip(bs, h))
        lines += [f"First and last successful sessions: {pairs[0][0]} to {pairs[-1][0]}.",
                  f"Heston had lower RMSE on {wins} of {len(pairs)} completed sessions.", "",
                  "| Model | Mean daily RMSE | Median daily RMSE | Mean inside-spread fraction |",
                  "| --- | ---: | ---: | ---: |"]
        for model, values in ((BS, bs), (HESTON, h)):
            inside = mean(float(pair[model]["inside_spread_fraction"]) for _, pair in pairs)
            lines.append(f"| {model} | {mean(values):.2f} | {median(values):.2f} | {inside:.2%} |")
    if len(pairs) != expected:
        lines += ["", "Coverage is incomplete. See session_status.csv for dates without results."]
    lines += ["", "RMSE is in index points. Each completed day carries equal weight."]
    (output / "report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    write_csv(output / "session_status.csv", ("date", "status", "detail"), status)
    if pairs:
        rows = [pair[model] for _, pair in pairs for model in (BS, HESTON)]
        write_csv(output / "daily_calibration.csv", rows[0].keys(), rows)
    print(f"Completed {len(pairs)} of {expected} listed sessions.")
    print(f"Report: {output / 'report.md'}")


def run(directory, output):
    raw, index, manifest = inputs(directory)
    completed, logs = output / "completed", output / "logs"
    completed.mkdir(parents=True, exist_ok=True)
    logs.mkdir(exist_ok=True)
    pairs, status = [], []
    interrupted = False
    try:
        for number, (day, row) in enumerate(manifest, start=1):
            print(f"[{number}/{len(manifest)}] {day}", flush=True)
            try:
                name = row["option_file"]
                if row["status"] != "saved" or name != f"spx_options_{day}.csv":
                    raise ValueError("Download manifest does not identify a saved daily option file.")
                if day not in index:
                    raise ValueError("Missing SPX index report.")
                rows = process_day(day, index, raw / name, completed, logs)
                pairs.append((day, {row["model"]: row for row in rows}))
                status.append({"date": day, "status": "completed", "detail": ""})
            except (OSError, ValueError, KeyError, TypeError) as error:
                status.append({"date": day, "status": "failed", "detail": str(error)})
                print(f"  {error}", flush=True)
    except KeyboardInterrupt:
        interrupted = True
    if interrupted:
        status.extend({"date": day, "status": "pending", "detail": "Run interrupted."}
                      for day, _ in manifest[len(status):])
    report(output, pairs, status, len(manifest))
    return 0 if len(pairs) == len(manifest) else 1


if __name__ == "__main__":
    try:
        raise SystemExit(run(_ROOT / "data" / "theta_year", _ROOT / "project_1_empirical_option_pricing" / "results" / "theta_year_comparison"))
    except (OSError, ValueError, KeyError) as error:
        raise SystemExit(f"Year comparison stopped: {error}")
