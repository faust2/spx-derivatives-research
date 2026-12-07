"""Run the Project 1 acceptance checks and write the evidence for the decision."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
from collections import defaultdict
import csv
from datetime import date
from decimal import Decimal
import hashlib
import json
from math import fsum, isclose, isfinite, sqrt
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from project_1_empirical_option_pricing.historical_pilot import write_csv
from project_1_empirical_option_pricing.prepare_quotes import prepare_quotes, read_csv
from project_1_empirical_option_pricing.reconcile_ledger import reconcile
from shared.pricing import black_scholes, heston


MODELS = ("Black–Scholes", "Heston")
SCENARIOS = {"base": (1, 1), "double_spy_spread": (2, 1), "every_other_session": (1, 2)}
INPUTS = ("sessions", "options", "index", "spy", "episodes")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(actual, expected, label):
    require(isclose(float(actual), float(expected), rel_tol=1e-11, abs_tol=1e-6),
            f"{label}: got {actual}, expected {expected}")


def csv_rows(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def sha256(path):
    checksum = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            checksum.update(chunk)
    return checksum.hexdigest()


def command(script_args, log):
    command_line = [sys.executable, "-B", *map(str, script_args)]
    with log.open("w", encoding="utf-8") as stream:
        stream.write(json.dumps([str(arg) for arg in command_line]) + "\n")
        stream.flush()
        result = subprocess.run(command_line, cwd=Path(__file__).resolve().parent,
                                stdout=stream, stderr=subprocess.STDOUT, check=False)
    require(result.returncode == 0, f"Command exited with status {result.returncode}. See {log.name}.")


def audit_run(paths, results, plan):
    episodes = csv_rows(paths["episodes"])
    schedule = list(read_csv(paths["sessions"], ("date", "timestamp", "spy_dividend")))
    daily = csv_rows(results / "daily_calibration.csv")
    fit_rows = {(row["date"], row["model"]): row for row in daily}
    outcomes = csv_rows(results / "episodes.csv")
    ledgers = defaultdict(list)
    for row in csv_rows(results / "hedge_ledgers.csv"):
        ledgers[row["episode"], row["model"], row["scenario"]].append(row)
    reported = {(row["episode"], row["model"], row["scenario"]): row for row in outcomes}
    expected = {(ep["episode"], model, scenario) for ep in episodes
                for model in MODELS for scenario in SCENARIOS}
    expected.add((plan["pde_episode"], "Heston PDE", "base"))
    require(len(outcomes) == len(expected) and set(reported) == set(ledgers) == expected,
            "Missing, unexpected or duplicate model/scenario outcomes.")

    covered = set()
    base_pnl = {model: [] for model in MODELS}
    details = []
    with TemporaryDirectory() as temporary:
        for ep in episodes:
            name = ep["episode"]
            selected = [row for row in schedule if ep["entry"] <= row["date"] <= ep["exit"]]
            covered.update(row["date"] for row in selected)
            path = Path(temporary) / "schedule.csv"
            path.unlink(missing_ok=True)
            write_csv(path, selected)
            quotes = prepare_quotes(path, paths["options"], paths["index"], paths["spy"],
                                    ep["root"], date.fromisoformat(ep["expiry"]),
                                    Decimal(ep["strike"]), ep["right"].lower())
            expiry = date.fromisoformat(ep["expiry"])
            expected_deltas = {model: [] for model in MODELS}
            for quote in quotes:
                day = quote["date"]
                inputs = (quote["spx"], float(ep["strike"]),
                          (expiry - date.fromisoformat(day)).days / 365, ep["right"].lower() == "put",
                          plan["rate"], plan["dividend_yield"])
                volatility = float(fit_rows[day, "Black–Scholes"]["volatility"])
                heston_fit = fit_rows[day, "Heston"]
                parameters = tuple(float(heston_fit[f]) for f in ("v0", "kappa", "theta", "xi", "rho"))
                expected_deltas["Black–Scholes"].append(black_scholes(*inputs, volatility)[1])
                expected_deltas["Heston"].append(heston(*inputs, parameters, nodes=576, cutoff=600)[1])
            option_cash = plan["multiplier"] * (quotes[-1]["option_bid"] - quotes[0]["option_ask"])
            for key in sorted(key for key in expected if key[0] == name):
                _, model, scenario = key
                spread, interval = SCENARIOS[scenario]
                ledger = ledgers[key]
                adjusted = []
                for quote in quotes:
                    mid = (quote["spy_bid"] + quote["spy_ask"]) / 2
                    half = spread * (quote["spy_ask"] - quote["spy_bid"]) / 2
                    adjusted.append(dict(quote, spy_bid=mid - half, spy_ask=mid + half))
                require([row["timestamp_utc"] for row in ledger] ==
                        [row["timestamp_utc"] for row in quotes], f"{key}: timestamp mismatch.")
                if model in expected_deltas:
                    for row, delta in zip(ledger, expected_deltas[model]):
                        close(row["spx_delta"], delta, f"{key} {row['date']} fitted model delta")
                cash = reconcile(adjusted, ledger, plan["rate"], plan["multiplier"],
                                 rebalance_every=interval)
                output = reported[key]
                require((output["entry"], output["exit"]) == (ep["entry"], ep["exit"]),
                        f"{key}: episode dates differ from the manifest.")
                for field, amount in cash.items():
                    close(output[field], amount, f"{key} {field}")
                close(output["option_cash"], option_cash, f"{key} option entry and exit")
                trades = [float(row["spy_trade_shares"]) for row in ledger]
                close(output["turnover_shares"], fsum(map(abs, trades)), f"{key} turnover")
                # Rebuild final cash by summing signed trade flows directly.
                spot_cash = fsum(-trade * float(row["spy_fill_price"]) for trade, row
                                 in zip(trades, ledger) if trade)
                separate_pnl = fsum([option_cash, spot_cash, cash["dividend_cash"],
                                     cash["financing_cash"]])
                close(output["closing_pnl"], separate_pnl, f"{key} independent cash-flow sum")
                if model in MODELS and scenario == "base":
                    base_pnl[model].append(separate_pnl)
                details.append({"episode": name, "model": model, "scenario": scenario,
                                "sessions": len(ledger), "closing_pnl_usd": separate_pnl})
            for model in MODELS:
                base = (name, model, "base")
                wider = (name, model, "double_spy_spread")
                for a, b in zip(ledgers[base], ledgers[wider]):
                    close(a["spy_trade_shares"], b["spy_trade_shares"], f"{base} doubled spread shares")
                close(reported[wider]["spy_spread_cost"],
                      2 * float(reported[base]["spy_spread_cost"]), f"{base} doubled spread cost")

    metrics = {(row["scenario"], row["model"]): row for row in csv_rows(results / "metrics.csv")}
    grouped = defaultdict(list)
    for item in details:
        grouped[item["scenario"], item["model"]].append(item["closing_pnl_usd"])
    require(set(metrics) == set(grouped), "Reported summary has missing or unexpected scenarios.")
    for key, values in grouped.items():
        close(metrics[key]["episodes"], len(values), f"{key} episode count")
        close(metrics[key]["mean_pnl_usd"], fsum(values) / len(values), f"{key} mean P&L")
        close(metrics[key]["rmse_from_zero_usd"],
              sqrt(fsum(value**2 for value in values) / len(values)), f"{key} RMS P&L")

    # Verify the paired comparison joins the very same contracts and cash outcomes.
    pairs = csv_rows(results / "paired_results.csv")
    pair_keys = {(row["episode"], row["scenario"]) for row in pairs}
    require(len(pairs) == len(pair_keys) and pair_keys ==
            {(ep["episode"], scenario) for ep in episodes for scenario in SCENARIOS},
            "Paired report has missing, unexpected or duplicate rows.")
    for row in pairs:
        ep, scenario = row["episode"], row["scenario"]
        bs = float(reported[ep, "Black–Scholes", scenario]["closing_pnl"])
        heston_pnl = float(reported[ep, "Heston", scenario]["closing_pnl"])
        close(row["black_scholes_pnl_usd"], bs, f"{ep} paired Black–Scholes P&L")
        close(row["heston_pnl_usd"], heston_pnl, f"{ep} paired Heston P&L")
        close(row["heston_minus_bs_abs_error_usd"], abs(heston_pnl) - abs(bs),
              f"{ep} paired absolute error")
        close(row["heston_minus_bs_pnl_usd"], heston_pnl - bs, f"{ep} paired P&L difference")
        pde = reported.get((ep, "Heston PDE", scenario))
        if pde:
            close(row["pde_minus_fourier_pnl_usd"], float(pde["closing_pnl"]) - heston_pnl,
                  f"{ep} PDE versus Fourier P&L")
        else:
            require(not row["pde_minus_fourier_pnl_usd"], f"{ep}: unexpected PDE comparison.")

    grids = csv_rows(results / "pde_convergence.csv")
    require(len(grids) == 6, "Expected six PDE benchmark rows.")
    for right in ("call", "put"):
        rows = sorted((row for row in grids if row["right"] == right), key=lambda row: int(row["nx"]))
        require(len(rows) == 3, f"Missing PDE {right} benchmark grids.")
        for field, limit in (("price", 0.01), ("delta", 0.003)):
            errors = []
            for row in rows:
                error = abs(float(row[field]) - float(row[f"reference_{field}"]))
                close(row[f"{field}_error"], error, f"{right} PDE {field} error")
                errors.append(error)
            require(errors[0] > errors[1] > errors[2] and errors[-1] < limit,
                    f"{right} PDE {field} benchmark failed its refinement or error criterion.")

    calibration_keys = set(fit_rows)
    require(len(daily) == len(calibration_keys) and calibration_keys ==
            {(row["date"], model) for row in schedule for model in MODELS},
            "Calibration output does not cover both models on every scheduled session.")
    for row in daily:
        expected_split = "holdout" if row["date"] >= plan["holdout_start"] else "development"
        require(row["split"] == expected_split and int(row["quotes"]) >= 10
                and 0 <= float(row["inside_spread_fraction"]) <= 1
                and isfinite(float(row["rmse_points"])) and float(row["rmse_points"]) >= 0,
                f"{row['date']}: invalid calibration diagnostics.")
    return {"episodes": len(episodes), "covered_holdout_sessions": len(covered),
            "holdout_episode_window": [min(covered), max(covered)],
            "audited_ledgers": details,
            "base_rms_pnl_usd": {name: sqrt(fsum(x*x for x in values) / len(values))
                                 for name, values in base_pnl.items()}}


def load_plan(path, data_dir):
    plan = json.loads(path.read_text(encoding="utf-8-sig"))
    require(isinstance(plan, dict), "The study plan must be a JSON object.")
    date.fromisoformat(plan["holdout_start"])
    for field in ("pde_episode", "data_source", "episode_selection", "coverage_rationale"):
        require(isinstance(plan[field], str) and plan[field].strip(),
                f"Document {field} in the study plan.")
    for field in ("rate", "dividend_yield", "multiplier"):
        require(isinstance(plan[field], (float, int)) and not isinstance(plan[field], bool)
                and isfinite(plan[field]), f"{field} must be a finite number.")
    require(plan["multiplier"] > 0, "Multiplier must be positive.")
    for field, minimum in (("min_holdout_sessions", 3), ("min_episodes", 2)):
        require(type(plan[field]) is int and plan[field] >= minimum,
                f"{field} must be an integer of at least {minimum}.")
    paths = {name: data_dir / f"{name}.csv" for name in INPUTS}
    absent = [str(path) for path in paths.values() if not path.is_file()]
    if absent:
        raise FileNotFoundError("Missing inputs: " + ", ".join(absent))
    return plan, paths


def comparison_args(paths, plan, destination, kind):
    args = ["compare_models.py"]
    for name, path in paths.items():
        args += [f"--{name}", path]
    for name in ("holdout_start", "rate", "dividend_yield", "multiplier", "pde_episode"):
        args += ["--" + name.replace("_", "-"), plan[name]]
    return args + ["--output-dir", destination, "--data-kind", kind]


def write_verdict(folder, report):
    (folder / "acceptance.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    lines = ["# Project 1 acceptance report", "", f"**{report['status']}**", "",
             f"Input type: {report['data_kind']}.", ""]
    for check in report["checks"]:
        lines.append(f"- {check['status']} — {check['name']}: {check['detail']}")
    if "audit" in report:
        audit = report["audit"]
        a, b = [audit["base_rms_pnl_usd"][model] for model in MODELS]
        winner = ("Both models had the same RMS P&L." if isclose(a, b, abs_tol=1e-6)
                  else f"{MODELS[int(b < a)]} had lower RMS P&L in this sample.")
        start, end = audit["holdout_episode_window"]
        lines += ["", "## Sample result", "",
                  f"{audit['episodes']} paired episodes across {audit['covered_holdout_sessions']} "
                  f"covered holdout sessions, {start} to {end}.",
                  f"Base-case RMS P&L: Black–Scholes USD {a:,.2f}. Heston USD {b:,.2f}.",
                  winner,
                  "This measures closeness to zero after simulated costs. "
                  "See [the comparison report](comparison/report.md) for the sensitivities."]
    lines += ["", "Historical provenance, exchange calendar coverage and the timing of "
              "episode selection rely on the supplied study documentation. The verifier checks "
              "the supplied files and execution assumptions. Synthetic data cannot close the project."]
    (folder / "acceptance.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def verify(args):
    folder = args.output_dir.resolve()
    folder.mkdir()
    kind = "synthetic" if args.demo else "historical"
    report = {"data_kind": kind, "checks": []}

    def record(name, status, detail):
        report["checks"].append({"name": name, "status": status, "detail": detail})

    def check(name, action, success):
        try:
            result = action()
        except (OSError, ValueError, ArithmeticError, KeyError, TypeError) as error:
            status = "BLOCKED" if isinstance(error, FileNotFoundError) else "FAIL"
            record(name, status, str(error))
            return False, None
        record(name, "PASS", success)
        return True, result

    check("Numerical regression tests",
          lambda: command(["-m", "unittest", "discover", "-s", "tests", "-v"],
                          folder / "numerical_tests.log"),
          "Pricing identities, spot delta and PDE refinement checks passed.")

    if args.demo:
        data_dir = folder / "demo_inputs"
        plan_path = Path(__file__).with_name("examples") / "acceptance_demo_plan.json"
        generated, _ = check("Synthetic fixture",
                             lambda: command(["synthetic_demo.py", data_dir], folder / "demo.log"),
                             "Bundled deterministic fixture generated.")
    else:
        data_dir = args.data_dir.resolve()
        plan_path = args.plan.resolve()
        generated = True

    if generated:
        ready, loaded = check("Input files and predeclared study plan",
                              lambda: load_plan(plan_path, data_dir),
                              "Required files and study settings are present.")
        if ready:
            plan, paths = loaded
            report["study_plan"] = plan
            inputs_ok, fingerprints = check(
                "Input fingerprints",
                lambda: {name: sha256(path) for name, path in paths.items()},
                "SHA-256 fingerprints recorded for the input CSVs.")
            if inputs_ok:
                report["input_sha256"] = fingerprints
                shutil.copyfile(plan_path, folder / "study_plan.json")
                destination = folder / "comparison"
                ran, _ = check("Full comparison run",
                               lambda: command(comparison_args(paths, plan, destination, kind),
                                               folder / "comparison.log"),
                               "Both models, both sensitivity scenarios and the selected PDE episode ran.")
                if ran:
                    def audit():
                        require(all(sha256(path) == fingerprints[name] for name, path in paths.items()),
                                "An input changed during verification.")
                        return audit_run(paths, destination, plan)

                    passed, results = check("Output reconciliation and benchmark audit", audit,
                                            "Ledgers, paired outcomes and numerical diagnostics passed.")
                    if passed:
                        report["audit"] = results
                        sufficient = (results["episodes"] >= plan["min_episodes"]
                                      and results["covered_holdout_sessions"] >= plan["min_holdout_sessions"])
                        record("Study coverage", "PASS" if sufficient else "FAIL",
                               f"{results['episodes']} episodes and {results['covered_holdout_sessions']} "
                               f"covered holdout sessions. Plan requires {plan['min_episodes']} episodes "
                               f"and {plan['min_holdout_sessions']} sessions.")

    states = {item["status"] for item in report["checks"]}
    if "FAIL" in states:
        report["status"] = "FAIL — acceptance checks did not pass"
        code = 1
    elif "BLOCKED" in states:
        report["status"] = "BLOCKED — evidence is missing"
        code = 2
    elif args.demo:
        report["status"] = "DEMO PASS — historical acceptance is still open"
        code = 2
    else:
        report["status"] = "PASS — historical checks passed under the documented study plan"
        code = 0
    write_verdict(folder, report)
    print(report["status"])
    print(f"Evidence: {folder / 'acceptance.md'}")
    return code


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--demo", action="store_true")
    mode.add_argument("--data-dir", type=Path)
    parser.add_argument("--plan", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    if (args.plan is None) == (args.data_dir is not None):
        parser.error("Supply --plan with --data-dir only.")
    try:
        return verify(args)
    except OSError as error:
        parser.error(str(error))


if __name__ == "__main__":
    raise SystemExit(main())
