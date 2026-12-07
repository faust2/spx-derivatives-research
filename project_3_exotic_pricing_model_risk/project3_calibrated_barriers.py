"""Compare Heston with the saved day-95 local-volatility model on matched quotes."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
from datetime import date
import json
from math import isclose
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from shared.calibration import fit_panel
from shared.pricing import heston
from project_2_volatility_surface_validation.project2_implied_volatility import DEFAULT_DATE, rows, write
from project_3_exotic_pricing_model_risk.project3_barrier_benchmark import numerical, solve_barrier
from project_3_exotic_pricing_model_risk.project3_heston_barrier import heston_barrier
from project_3_exotic_pricing_model_risk.project3_model_comparison import RATE, common_panel, fit_metrics
from project_3_exotic_pricing_model_risk.project3_sequential_calibration import LAST_DAYS, calibrated_callback
from project_3_exotic_pricing_model_risk.project3_vanilla_repricing import vanilla


HERE = Path(__file__).resolve().parent
BARRIERS = (.85,.90,.95)
MODELS = ("Heston","Sequential local volatility")


def market_panel(day,source,raw,saved,output):
    spot,q,dte,_,all_quotes = common_panel(source,raw,day,output)
    model = json.loads((saved/"sequential_local_vol_model.json").read_text(encoding="utf-8"))
    settings = (("reference_spot",spot),("rate",RATE),("dividend_yield",q))
    maturities = dte[dte<=LAST_DAYS]
    if (model["snapshot"]!=str(day) or model["interval_end_days"]!=maturities.tolist()
            or not len(maturities) or maturities[-1]!=LAST_DAYS
            or any(not isclose(model[key],value,rel_tol=1e-11,abs_tol=1e-12) for key,value in settings)):
        raise ValueError("The saved local-volatility model uses a different snapshot, carry or horizon.")
    # Re-create the common-carry quote panel and verify it against the
    # calibration's saved panel, irrespective of line-ending format.
    if list(rows(output/"shared_carry_quotes.csv")) != list(rows(saved/"shared_carry_quotes.csv")):
        raise ValueError("The current vanilla panel does not match the saved sequential calibration.")
    quotes = [item for item in all_quotes if item["maturity_index"]<len(maturities)]
    checks = list(rows(saved/"interval_summary.csv"))
    for i,maturity in enumerate(maturities):
        matched = [row for row in checks if int(row["days_to_expiry"])==maturity]
        expected = sum(quote["maturity_index"]==i for quote in quotes)
        if len(matched)!=1 or int(matched[0]["quotes"])!=expected:
            raise ValueError(f"Saved and current quote counts differ at {maturity} days.")
    return spot,q,maturities,quotes,checks,model


def run_grids(spot,q,params,volatility,years):
    vmax = max(.48,4*params[0],4*params[2])
    values = []
    for ratio in BARRIERS:
        args = (spot,spot*ratio,years,RATE,q)
        for label,nx,nv,steps,upper,varmax in (
            ("middle",192,48,2*LAST_DAYS,4*spot,vmax),
            ("fine",384,96,4*LAST_DAYS,4*spot,vmax),
            ("wider",480,144,4*LAST_DAYS,6*spot,1.5*vmax),
        ):
            print(f"Barrier {ratio:.0%} · {label} grids",flush=True)
            hedges = (
                heston_barrier(*args,params,nx=nx,nv=nv,steps=steps,upper_spot=upper,vmax=varmax),
                solve_barrier(*args,volatility,spot_steps=2*nx,time_steps=steps,upper_spot=upper),
            )
            for model,spline in zip(MODELS,hedges):
                price,delta = numerical(spline,spot,args[1])
                if not np.isfinite([price,delta]).all():
                    raise ValueError(f"{model} returned a nonfinite price or delta.")
                values.append(dict(barrier_ratio=ratio,barrier=args[1],grid=label,model=model,
                                   price=float(price),delta=float(delta)))
    return values


def summarise(records,vanillas):
    metrics = []
    for ratio in BARRIERS:
        pairs = {(row["model"],row["grid"]):row for row in records if row["barrier_ratio"]==ratio}
        data = dict(barrier_ratio=ratio)
        for field in ("price","delta"):
            current = [pairs[model,"fine"][field] for model in MODELS]
            data.update({f"heston_{field}":current[0],f"local_{field}":current[1],
                         f"difference_{field}":current[0]-current[1]})
            for other,label in (("middle","grid"),("wider","domain")):
                moves = [abs(value-pairs[model,other][field]) for model,value in zip(MODELS,current)]
                data[f"max_{label}_{field}_move"] = max(moves)
        data["vanilla_bounds_pass"] = all(
            0<=pairs[model,"fine"]["price"]<=vanillas[model]+.01 for model in MODELS)
        metrics.append(data)
    return metrics


def plot(metrics,day,output):
    fig,axes = plt.subplots(1,2,figsize=(11,4.8),layout="constrained",facecolor="#F3F7FA")
    fig.suptitle(f"Calibrated SPX down-and-out calls  ·  {day:%d %b %Y}",fontsize=19,
                 weight="bold",color="#132742")
    x = [r["barrier_ratio"]*100 for r in metrics]
    for field,ax in zip(("price","delta"),axes):
        for prefix,model,color in (("heston",MODELS[0],"#A44812"),("local",MODELS[1],"#075C9F")):
            ax.plot(x,[r[f"{prefix}_{field}"] for r in metrics],marker="o",color=color,label=model)
        ax.set(xlabel="Barrier (% of valuation spot)",xticks=x,
               ylabel="Price (SPX points)" if field=="price" else "Spot delta")
        ax.grid(alpha=.25)
        ax.set_facecolor("#F3F7FA")
        ax.spines[["top","right"]].set_visible(False)
    axes[0].legend(frameon=False,fontsize=9)
    for suffix in ("png","pdf"):
        fig.savefig(output/f"calibrated_barrier_comparison.{suffix}",dpi=200)
    plt.close(fig)


def run(day,source,raw,saved,output):
    output.mkdir(parents=True,exist_ok=True)
    spot,q,dte,quotes,checks,model = market_panel(day,source,raw,saved,output)
    strikes = np.array([item["strike"] for item in quotes])
    years = np.array([dte[item["maturity_index"]]/365 for item in quotes])
    puts = np.array([item["right"]=="PUT" for item in quotes])
    bid,ask = (np.array([item[key] for item in quotes]) for key in ("quoted_bid","quoted_ask"))
    print(f"Refitting Heston to {len(quotes):,} matched vanilla quotes through day 95...",flush=True)
    _,params,_,prices = fit_panel(spot,strikes,years,puts,bid,ask,RATE,q)
    write(output/"heston_vanilla_fit.csv",[
        dict(expiry=row["expiry"],strike=row["strike"],right=row["right"],bid=b,ask=a,heston_price=p)
        for row,b,a,p in zip(quotes,bid,ask,prices)])
    h_fit = fit_metrics(prices,bid,ask)
    volatility = calibrated_callback(model)
    time = LAST_DAYS/365
    bounds = {MODELS[0]:float(heston(spot,spot,time,False,RATE,q,params,nodes=576,cutoff=600)[0]),
              MODELS[1]:vanilla(spot,spot,time,q,volatility,nx=2400,steps=8*LAST_DAYS)}
    records = run_grids(spot,q,params,volatility,time)
    comparison = summarise(records,bounds)
    write(output/"barrier_prices.csv",records)
    write(output/"model_differences.csv",comparison)
    plot(comparison,day,output)

    lines = ["# Project 3 — Calibrated barrier comparison", "",
             f"Snapshot {day}. Down-and-out call, spot and strike {spot:.2f}, maturity "
             f"{LAST_DAYS} calendar days, continuous monitoring, zero rebate.",
             f"Both models use the same {len(quotes):,} screened vanilla quotes through day 95 and "
             f"the same carry. Rate {RATE:.2%}; dividend yield {q:.3%}.",
             f"Heston vanilla midpoint RMSE: {h_fit['rmse']:.4f}, "
             f"inside spread: {h_fit['inside']:,}/{len(quotes):,}.",
             "", "| Local-volatility backward checks | Market RMSE | Inside spread |",
             "| --- | ---: | ---: |"]
    for row in checks:
        lines.append(f"| {row['days_to_expiry']} days | {float(row['market_rmse']):.4f} | "
                     f"{row['inside']}/{row['tested']} |")
    lines += ["", "Heston fit statistics cover the full shared panel. Local-volatility statistics "
              "are the saved backward-pricer checks on a selected subset.", ""]
    for field,label in (("price","Price"),("delta","Delta")):
        lines += [f"## {label}", "",
                  "| Barrier | Heston | Sequential local vol | Heston minus local vol | "
                  "Max grid move | Max boundary move |",
                  "| --- | ---: | ---: | ---: | ---: | ---: |"]
        for row in comparison:
            lines.append(f"| {row['barrier_ratio']:.0%} | {row[f'heston_{field}']:.5f} | "
                         f"{row[f'local_{field}']:.5f} | {row[f'difference_{field}']:+.5f} | "
                         f"{row[f'max_grid_{field}_move']:.5f} | {row[f'max_domain_{field}_move']:.5f} |")
        lines.append("")
    h_params = ", ".join(f"{v:.6g}" for v in params)
    lines += [f"All fine-grid prices between zero and the corresponding vanilla call value: "
              f"{'yes' if all(r['vanilla_bounds_pass'] for r in comparison) else 'CHECK FAILED'}. "
              "The test allows 0.01 SPX points for numerical rounding.",
              "", f"Heston parameters (v0, mean reversion, long-run variance, vol-of-variance, correlation): {h_params}.",
              "", "Prices are in SPX points. Deltas hold the fitted models and the reference "
              "forward fixed. Grid moves are middle-to-fine differences. Boundary moves compare "
              "the fine grid with farther spot and variance cutoffs at approximately comparable "
              "spacing. Each column takes the larger move across the models. These are numerical "
              "diagnostics, not error bounds.",
              "", "The local-volatility model uses the calibrated three time intervals and "
              "flat strike-wing extension. Differences can still reflect calibration quality "
              "and model assumptions. Results concern these hypothetical contracts on this date."]
    (output/"report.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    print("\n".join(lines[2:32]))
    print(f"Report: {output / 'report.md'}")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--date",type=date.fromisoformat,default=DEFAULT_DATE)
    args=parser.parse_args()
    name=str(args.date)
    try:
        run(args.date,_ROOT / "project_2_volatility_surface_validation" / "results" / "project2_smiles"/name/"implied_volatility.csv",
            _ROOT / "data" / "theta_year"/"raw",_ROOT / "project_3_exotic_pricing_model_risk" / "results" / "project3_sequential"/name,
            _ROOT / "project_3_exotic_pricing_model_risk" / "results" / "project3_calibrated_barriers"/name)
    except (OSError,ValueError,ArithmeticError,KeyError) as error:
        parser.exit(1,f"Calibrated barrier comparison stopped: {error}\n")


if __name__=="__main__":
    main()
