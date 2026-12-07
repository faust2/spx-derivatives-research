"""Year-long sensitivity study of hypothetical 95-day SPX down-and-out calls."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
from datetime import date
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from shared.calibration import fit_panel
from shared.pricing import heston
from project_2_volatility_surface_validation.project2_implied_volatility import analyse, rows, write
from project_3_exotic_pricing_model_risk.project3_barrier_benchmark import numerical, solve_barrier
from project_3_exotic_pricing_model_risk.project3_calibrated_barriers import BARRIERS, MODELS, run_grids
from project_3_exotic_pricing_model_risk.project3_model_comparison import RATE, common_panel, fit_metrics, local_fit
from project_3_exotic_pricing_model_risk.project3_sequential_calibration import LAST_DAYS, calibrate_intervals, calibrated_callback


HERE = Path(__file__).resolve().parent
VERSION = 1


class InsufficientCoverage(ValueError):
    """The day's quote coverage cannot support the fixed-maturity comparison."""


def session_dates(path):
    dates = [date.fromisoformat(row["date"]) for row in rows(path) if row["status"]=="saved"]
    if not dates or len(dates)!=len(set(dates)):
        raise ValueError("Expected a nonempty manifest with unique saved dates.")
    return sorted(dates)


def selected_panel(smiles):
    available = {smile[0]["days_to_expiry"]:smile for (root,_),smile in smiles.items()
                 if root=="SPX"}
    lower = sorted(d for d in available if d<LAST_DAYS)
    upper = sorted(d for d in available if d>=LAST_DAYS)
    if not lower or not upper:
        raise InsufficientCoverage("No usable SPX expiry set brackets day 95.")
    chosen = []
    for target in (30,60,90):
        if lower:
            nearest = min(lower,key=lambda d:(abs(d-target),d))
            chosen.append(nearest)
            lower.remove(nearest)
    return [available[d] for d in sorted(chosen)+[upper[0]]]


def vanilla_checks(quotes,dte,spot,q,vol):
    # Sample three strikes closest to 90%, 100%, 105% of the forward
    # at the expiries bracketing day 95 (at the exact expiry if present).
    right = int(np.searchsorted(dte,LAST_DAYS))
    expiries = [right] if dte[right]==LAST_DAYS else [right-1,right]
    checks = []
    for i in expiries:
        chain = [quote for quote in quotes if quote["maturity_index"]==i]
        picks = [min(chain,key=lambda row: abs(row["strike_over_forward"]-k))
                 for k in (.90,1.,1.05)]
        seen = set()
        for item in picks:
            k = item["strike"]
            if k in seen:
                continue
            seen.add(k)
            t = dte[i]/365
            lower = .05*spot
            spline = solve_barrier(k,lower,t,RATE,q,vol,spot_steps=1600,
                                   time_steps=4*int(dte[i]),upper_spot=4*spot)
            price,_ = numerical(spline,spot,lower)
            if item["right"]=="PUT":
                price += k*np.exp(-RATE*t)-spot*np.exp(-q*t)
            checks.append(dict(days_to_expiry=int(dte[i]),strike=k,right=item["right"],
                               price=float(price),bid=item["quoted_bid"],ask=item["quoted_ask"]))
    return checks


def comparison(records,vanillas):
    output = []
    for ratio in BARRIERS:
        index = {(row["model"],row["grid"]):row for row in records if row["barrier_ratio"]==ratio}
        entry = {"barrier_ratio":ratio}
        for i,field in enumerate(("price","delta")):
            hv,lv = [vanillas[model][i] for model in MODELS]
            hp,lp = [index[model,"fine"][field] for model in MODELS]
            swing = [
                max(abs(index[model,"fine"][field]-index[model,"middle"][field]),
                    abs(index[model,"fine"][field]-index[model,"wider"][field]))
                for model in MODELS
            ]
            gap = hp-lp
            prefix = f"{field}_"
            entry.update({prefix+"heston":float(hp),prefix+"local":float(lp),
                          prefix+"gap":float(gap),prefix+"vanilla_gap":float(hv-lv),
                          prefix+"knockout_contribution":float(gap-(hv-lv)),
                          prefix+"numerical_budget":float(sum(swing)),
                          prefix+"exceeds_observed_moves":bool(abs(gap)>sum(swing))})
        entry["bounds_ok"] = bool(all(0<=index[model,"fine"]["price"]<=vanillas[model][0]+.01
                                      for model in MODELS))
        output.append(entry)
    return output


def evaluate_day(raw,day):
    smiles,_,_ = analyse(raw,day,RATE)
    anchors = selected_panel(smiles)
    with TemporaryDirectory() as temporary:
        path = Path(temporary)
        source = path/"smiles.csv"
        write(source,[quote for smile in anchors for quote in smile])
        spot,q,dte,strike,quotes = common_panel(source,raw,day,path)
        if dte[-1]<LAST_DAYS:
            raise InsufficientCoverage("The common strike/carry panel does not span day 95.")
        strikes = np.array([quote["strike"] for quote in quotes])
        times = np.array([dte[quote["maturity_index"]]/365 for quote in quotes])
        puts = np.array([quote["right"]=="PUT" for quote in quotes])
        bid,ask = (np.array([quote[key] for quote in quotes]) for key in ("quoted_bid","quoted_ask"))
        _,params,_,prices = fit_panel(spot,strikes,times,puts,bid,ask,RATE,q)
        h_fit = fit_metrics(prices,bid,ask)
        _,target,_,diag = local_fit(strike,dte,quotes)
        knots,log_vols,intervals = calibrate_intervals(quotes,target,dte)
        model = dict(snapshot=str(day),reference_spot=spot,rate=RATE,dividend_yield=q,
                     interval_end_days=dte.tolist(),log_spot_over_forward_knots=knots,
                     interval_log_volatilities=log_vols)
        vol = calibrated_callback(model)
        time = LAST_DAYS/365
        hp,hd = heston(spot,spot,time,False,RATE,q,params,nodes=576,cutoff=600)
        lp,ld = numerical(solve_barrier(spot,.05*spot,time,RATE,q,vol,spot_steps=2400,
                                       time_steps=8*LAST_DAYS,upper_spot=4*spot),spot,.05*spot)
        vanilla = {MODELS[0]:[float(hp),float(hd)],MODELS[1]:[float(lp),float(ld)]}
        if not np.isfinite(list(vanilla.values())).all():
            raise ValueError("A vanilla solver returned a nonfinite price or delta.")
        checks = vanilla_checks(quotes,dte,spot,q,vol)
        lv_fit = fit_metrics(np.array([r["price"] for r in checks]),
                             np.array([r["bid"] for r in checks]),np.array([r["ask"] for r in checks]))
        if not np.isfinite([h_fit["rmse"],lv_fit["rmse"]]).all():
            raise ValueError("A calibration or repricing diagnostic is nonfinite.")
        barriers = comparison(run_grids(spot,q,params,vol,time),vanilla)
    return dict(version=VERSION,date=str(day),status="completed",reason="",spot=spot,
                fitted_yield=q,anchor_days=dte.tolist(),quotes=len(quotes),heston_fit=h_fit,
                local_backward_fit=lv_fit,local_backward_quotes=len(checks),local_input_violations=diag["violations"],
                local_forward=intervals,barriers=barriers)


def summarise(records):
    metrics = []
    for ratio in BARRIERS:
        total = [r for r in records if r["barrier_ratio"]==ratio]
        # Invalid price bounds exclude the date/barrier from the headline stats.
        usable = [r for r in total if r["bounds_ok"]]
        if not usable:
            continue
        price = np.array([r["price_gap"] for r in usable])
        delta = np.array([r["delta_gap"] for r in usable])
        reversed_price = sum(r["price_gap"]*r["price_vanilla_gap"]<0
                             and r["price_exceeds_observed_moves"] for r in usable)
        narrowed = sum(abs(r["delta_gap"])<abs(r["delta_vanilla_gap"]) for r in usable)
        metrics.append(dict(barrier_ratio=ratio,usable=len(usable),excluded=len(total)-len(usable),
                            price_median=float(np.median(price)),price_p05=float(np.quantile(price,.05)),
                            price_p95=float(np.quantile(price,.95)),price_heston_higher=int((price>0).sum()),
                            delta_median=float(np.median(delta)),delta_p05=float(np.quantile(delta,.05)),
                            delta_p95=float(np.quantile(delta,.95)),delta_heston_higher=int((delta>0).sum()),
                            price_above_numerical=sum(r["price_exceeds_observed_moves"] for r in usable),
                            price_reversals_above_numerical=reversed_price,delta_narrowed=narrowed,
                            delta_above_numerical=sum(r["delta_exceeds_observed_moves"] for r in usable)))
    return metrics


def plot(metrics,output):
    fig,axes = plt.subplots(1,2,figsize=(11,4.8),layout="constrained",facecolor="#F3F7FA")
    fig.suptitle("SPX barrier model disagreement across the year",
                 fontsize=21,weight="bold",color="#132742")
    for ax,kind,color,title in zip(axes,("price","delta"),("#075C9F","#A44812"),
                                  ("Price gap (SPX points)","Spot delta gap")):
        x = np.arange(len(metrics))
        middle = np.array([row[f"{kind}_median"] for row in metrics])
        low = np.array([row[f"{kind}_p05"] for row in metrics])
        high = np.array([row[f"{kind}_p95"] for row in metrics])
        ax.errorbar(x,middle,yerr=[middle-low,high-middle],fmt="o",color=color,capsize=6,
                    lw=2,label="Median and 5th–95th percentiles")
        ax.axhline(0,color="#65798D",ls=":",lw=1)
        ax.set(xticks=x,xticklabels=[f"{row['barrier_ratio']:.0%}\n{row['usable']} sessions" for row in metrics],
               xlabel="Lower barrier (% of valuation spot)",ylabel=title)
        ax.set_facecolor("#F3F7FA")
        ax.grid(axis="y",alpha=.23)
        ax.legend(frameon=False,fontsize=8)
        ax.spines[["top","right"]].set_visible(False)
    fig.supxlabel("Heston minus sequential local volatility · Constant 95-day maturity",fontsize=10)
    for suffix in ("png","pdf"):
        fig.savefig(output/f"spx_year_barriers.{suffix}",dpi=200)
    plt.close(fig)


def report(output,dates,entries):
    completed = [row for row in entries if row["status"]=="completed"]
    write(output/"session_status.csv",[dict(date=row["date"],status=row["status"],reason=row["reason"])
                                       for row in entries])
    records = [dict(date=row["date"],spot=row["spot"],**result)
               for row in completed for result in row["barriers"]]
    metrics = summarise(records)
    if records:
        write(output/"barrier_results.csv",records)
        write(output/"vanilla_diagnostics.csv",[
            dict(date=r["date"],quotes=r["quotes"],anchor_days="/".join(map(str,r["anchor_days"])),
                 fitted_yield=r["fitted_yield"],heston_midpoint_rmse=r["heston_fit"]["rmse"],
                 heston_inside=r["heston_fit"]["inside"],local_sample=r["local_backward_quotes"],
                 local_midpoint_rmse=r["local_backward_fit"]["rmse"],
                 local_inside=r["local_backward_fit"]["inside"],
                 input_surface_grid_violations=r["local_input_violations"],
                 max_refined_forward_rmse=max(d["refined_forward_rmse"] for d in r["local_forward"]))
            for r in completed])
    if metrics:
        write(output/"summary.csv",metrics)
        plot(metrics,output)
    skipped = sum(r["status"]=="skipped" for r in entries)
    failed = sum(r["status"]=="failed" for r in entries)
    lines = ["# Project 3 — Year-long SPX barrier model risk","",
             f"{len(completed)} of {len(dates)} sessions produced paired model prices. "
             f"Skipped {skipped}; failed {failed}; pending {len(dates)-len(entries)}.",
             "", "| Barrier | Usable dates | Median price gap | Median delta gap | "
             "Heston delta higher | Delta gap above tested moves | Knock-out narrows delta gap | Price reversals above tested moves* |",
             "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in metrics:
        lines.append(f"| {r['barrier_ratio']:.0%} | {r['usable']} | {r['price_median']:+.3f} | "
                     f"{r['delta_median']:+.4f} | {r['delta_heston_higher']}/{r['usable']} | "
                     f"{r['delta_above_numerical']}/{r['usable']} | "
                     f"{r['delta_narrowed']}/{r['usable']} | "
                     f"{r['price_reversals_above_numerical']}/{r['usable']} |")
    lines += ["", "*A reversal is a price gap with the opposite sign to the vanilla gap. "
              "It is counted here only when the absolute barrier gap exceeds the sum of the "
              "models’ largest observed grid or boundary moves. This is a numerical screen, "
              "not a confidence interval or a proof of convergence.",
              "", "The hypothetical contracts are continuously monitored 95-day zero-rebate "
              "down-and-out calls struck at the valuation spot. Each date uses a common vanilla "
              "panel with up to three expiries below day 95 and the nearest available expiry on or after day 95, plus common fitted carry. "
              "The spline provides targets for the sequential local-volatility calibration. "
              "The local model uses a flat wing extension. Dates or cases that fail the stated "
              "coverage and vanilla-bound checks are recorded in the CSV outputs.",
              "", "All gaps are Heston minus local volatility. Delta holds the model parameters, "
              "reference forward and contract terms fixed. The results describe model disagreement "
              "on the saved market snapshots. They do not establish traded barrier prices or hedge P&L."]
    (output/"report.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    print("\n".join(lines[:6+len(metrics)]))
    print(f"Report: {output / 'report.md'}")


def run(data,output,limit=None,retry_failed=False):
    dates = session_dates(data/"download_status.csv")
    if limit is not None:
        dates = dates[:limit]
    checkpoints = output/"checkpoints"
    checkpoints.mkdir(parents=True,exist_ok=True)
    entries = []
    try:
        for n,day in enumerate(dates,1):
            print(f"[{n}/{len(dates)}] {day}",flush=True)
            path = checkpoints/f"{day}.json"
            item = json.loads(path.read_text(encoding="utf-8")) if path.exists() else None
            if (item is None or item["version"]!=VERSION or
                    (retry_failed and item["status"]=="failed")):
                try:
                    item = evaluate_day(data/"raw",day)
                except (OSError,ValueError,ArithmeticError,KeyError,RuntimeError) as error:
                    item = dict(version=VERSION,date=str(day),
                                status="skipped" if isinstance(error,InsufficientCoverage) else "failed",
                                reason=str(error))
                temporary = path.with_suffix(".partial")
                temporary.write_text(json.dumps(item,allow_nan=False)+"\n",encoding="utf-8")
                temporary.replace(path)
            entries.append(item)
            print(f"  {item['status']} {item['reason']}",flush=True)
    except KeyboardInterrupt:
        print("\nInterrupted. Rerun the same command to continue.",flush=True)
    if entries:
        report(output,dates,entries)
    return 0 if any(row["status"]=="completed" for row in entries) and len(entries)==len(dates) else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit",type=int,help="Optional short run on the first N sessions.")
    parser.add_argument("--retry-failed",action="store_true",help="Repeat failed dates, keeping completed dates.")
    args = parser.parse_args()
    if args.limit is not None and args.limit<1:
        parser.error("--limit must be at least one.")
    try:
        return run(_ROOT / "data" / "theta_year",_ROOT / "project_3_exotic_pricing_model_risk" / "results" / "project3_year_barriers",args.limit,args.retry_failed)
    except (OSError,ValueError,KeyError) as error:
        parser.exit(1,f"Year-long barrier study stopped: {error}\n")


if __name__=="__main__":
    raise SystemExit(main())
