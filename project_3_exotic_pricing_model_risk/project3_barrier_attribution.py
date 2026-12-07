"""Decompose calibrated SPX barrier price and delta gaps into vanilla and knock-out effects."""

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
from project_3_exotic_pricing_model_risk.project3_calibrated_barriers import BARRIERS, MODELS
from project_3_exotic_pricing_model_risk.project3_sequential_calibration import LAST_DAYS, calibrated_callback


HERE = Path(__file__).resolve().parent


def vanilla_values(day,model,comparison):
    spot,q,rate = (float(model[key]) for key in ("reference_spot","dividend_yield","rate"))
    if model["snapshot"] != str(day) or model["interval_end_days"][-1] != LAST_DAYS:
        raise ValueError("The saved model must match the valuation date and 95-day study horizon.")
    quotes = list(rows(comparison/"heston_vanilla_fit.csv"))
    strikes = np.array([float(row["strike"]) for row in quotes])
    times = np.array([(date.fromisoformat(row["expiry"])-day).days/365 for row in quotes])
    puts = np.array([row["right"]=="PUT" for row in quotes])
    arrays = [np.array([float(row[key]) for row in quotes]) for key in ("bid","ask","heston_price")]
    bid,ask,saved = arrays
    if not len(quotes) or np.min(times)<=0 or not isclose(np.max(times),LAST_DAYS/365):
        raise ValueError("Saved Heston quotes do not span the required maturity horizon.")
    print("Recovering the Heston fit from the saved vanilla panel...",flush=True)
    _,parameters,_,fitted = fit_panel(spot,strikes,times,puts,bid,ask,rate,q)
    repeat_difference = float(np.max(abs(fitted-saved)))
    if repeat_difference > .01:
        raise ValueError(f"Repeated Heston fit differs from the saved fit by {repeat_difference:.4f} points.")
    args = (spot,spot,LAST_DAYS/365,False,rate,q,parameters)
    exact = np.array(heston(*args,nodes=576,cutoff=600),dtype=float)
    finer = np.array(heston(*args,nodes=768,cutoff=800),dtype=float)
    vol = calibrated_callback(model)

    def local_value(nx,lower,upper):
        barrier = spot*lower
        fit = solve_barrier(spot,barrier,LAST_DAYS/365,rate,q,vol,
                            spot_steps=nx,time_steps=8*LAST_DAYS,upper_spot=upper*spot)
        return np.array(numerical(fit,spot,barrier),dtype=float)

    print("Pricing the matching vanilla under sequential local volatility...",flush=True)
    local = local_value(2400,.05,4)
    wide = local_value(3100,.02,6)
    return (spot,dict(zip(MODELS,(finer,local))),
            dict(zip(MODELS,(abs(finer-exact),abs(local-wide)))),repeat_difference)


def attribute(comparison,spot,vanillas):
    saved = list(rows(comparison/"barrier_prices.csv"))
    fine = [row for row in saved if row["grid"] == "fine"]
    by_key = {(float(row["barrier_ratio"]),row["model"]):row for row in fine}
    if len(fine)!=6 or set(by_key)!={(ratio,model) for ratio in BARRIERS for model in MODELS}:
        raise ValueError("Expected both models at each of the three fine-grid barriers.")
    if any(not isclose(float(row["barrier"]),ratio*spot,abs_tol=1e-7)
           for (ratio,_),row in by_key.items()):
        raise ValueError("A saved barrier level does not match the model reference spot.")
    moves = {float(row["barrier_ratio"]):row for row in rows(comparison/"model_differences.csv")}
    output = []
    for ratio in BARRIERS:
        for i,metric in enumerate(("price","delta")):
            heston_vanilla,local_vanilla = [float(vanillas[model][i]) for model in MODELS]
            heston_barrier,local_barrier = [float(by_key[ratio,model][metric]) for model in MODELS]
            heston_deduction = heston_vanilla-heston_barrier
            local_deduction = local_vanilla-local_barrier
            vanilla_gap = heston_vanilla-local_vanilla
            barrier_contribution = local_deduction-heston_deduction
            gap = heston_barrier-local_barrier
            if not np.isfinite([vanilla_gap,barrier_contribution,gap]).all() or not isclose(
                    gap,vanilla_gap+barrier_contribution,rel_tol=1e-10,abs_tol=1e-10):
                raise ValueError("The vanilla and knock-out contributions do not reconcile.")
            check = moves[ratio]
            reported = float(check[f"difference_{metric}"])
            if not isclose(reported,gap,rel_tol=1e-10,abs_tol=1e-10):
                raise ValueError("Fine-grid price or delta differs from the saved comparison summary.")
            output.append(dict(barrier_ratio=ratio,metric=metric,heston_vanilla=heston_vanilla,
                               local_vanilla=local_vanilla,heston_knockout_deduction=heston_deduction,
                               local_knockout_deduction=local_deduction,vanilla_gap=vanilla_gap,
                               barrier_contribution=barrier_contribution,net_gap=gap,
                               max_barrier_grid_move=float(check[f"max_grid_{metric}_move"]),
                               max_barrier_boundary_move=float(check[f"max_domain_{metric}_move"])))
    return output


def draw(data,day,output):
    fig,axes = plt.subplots(1,2,figsize=(12,5),layout="constrained",facecolor="#F3F7FA")
    fig.suptitle("Where does the barrier model gap come from?",fontsize=22,weight="bold",color="#132742")
    for ax,name,units in zip(axes,("price","delta"),("Price gap (SPX points)","Spot delta gap")):
        group = [r for r in data if r["metric"]==name]
        x = np.arange(len(group))
        ax.bar(x-.17,[r["vanilla_gap"] for r in group],.32,color="#075C9F",label="Vanilla gap")
        ax.bar(x+.17,[r["barrier_contribution"] for r in group],.32,color="#A44812",
               label="Knock-out contribution")
        ax.scatter(x,[r["net_gap"] for r in group],color="#172C48",marker="D",s=45,
                   zorder=4,label="Net barrier gap")
        ax.axhline(0,color="#92A3B5",lw=1)
        ax.set(xticks=x,xticklabels=[f"{r['barrier_ratio']:.0%}" for r in group],
               xlabel="Lower barrier (% of spot)",ylabel=units)
        ax.grid(axis="y",color="#DBE4EC")
        ax.set_axisbelow(True)
        ax.set_facecolor("#F3F7FA")
        ax.spines[["top","right","left"]].set_visible(False)
    axes[0].legend(frameon=False,fontsize=8,loc="best")
    fig.supxlabel(f"Heston minus sequential local volatility  ·  {day:%d %B %Y}  ·  95 days to expiry",
                  color="#475A70",fontsize=10)
    for suffix in ("png","pdf"):
        fig.savefig(output/f"barrier_model_attribution.{suffix}",dpi=200)
    plt.close(fig)


def run(day,model_path,comparison,output):
    model = json.loads(model_path.read_text(encoding="utf-8"))
    spot,vanillas,checks,repeat = vanilla_values(day,model,comparison)
    data = attribute(comparison,spot,vanillas)
    output.mkdir(parents=True,exist_ok=True)
    write(output/"attribution.csv",data)
    draw(data,day,output)
    lines = ["# Project 3 — Barrier price and delta attribution","",
             f"Snapshot {day}. Spot and strike {spot:.2f}. 95 calendar days to expiry.",
             "", "| Vanilla call | Price (SPX points) | Spot delta |",
             "| --- | ---: | ---: |"]
    for name in MODELS:
        price,delta = vanillas[name]
        lines.append(f"| {name} | {price:.5f} | {delta:.5f} |")
    for metric,heading in (("price","Price gap (SPX points)"),("delta","Spot delta gap")):
        lines += ["", f"## {heading}", "",
                  "| Barrier | Vanilla gap | Knock-out contribution | Net barrier gap | "
                  "Max barrier grid move | Max barrier boundary move |",
                  "| --- | ---: | ---: | ---: | ---: | ---: |"]
        for row in data:
            if row["metric"]==metric:
                lines.append(f"| {row['barrier_ratio']:.0%} | {row['vanilla_gap']:+.5f} | "
                             f"{row['barrier_contribution']:+.5f} | {row['net_gap']:+.5f} | "
                             f"{row['max_barrier_grid_move']:.5f} | "
                             f"{row['max_barrier_boundary_move']:.5f} |")
    lines += ["", "The knock-out deduction is the vanilla value minus the down-and-out value for "
              "each model. For delta it is the derivative of that deduction and may have either sign. "
              "The net barrier gap equals the vanilla gap plus the local model's deduction minus "
              "the Heston deduction. Positive gaps mean Heston is higher.",
              "", f"Largest difference between the repeated Heston calibration prices and saved "
              f"calibration prices: {repeat:.6g} SPX points. The Heston vanilla price and delta "
              f"moved {checks[MODELS[0]][0]:.6g} and {checks[MODELS[0]][1]:.6g} on Fourier refinement. "
              f"The local-volatility vanilla price and delta moved {checks[MODELS[1]][0]:.6g} "
              f"and {checks[MODELS[1]][1]:.6g} on widening the numerical domain.",
              "", "Deltas keep the calibrated models, reference forward and contract terms fixed. "
              "Numerical moves are diagnostics. This single-snapshot comparison concerns "
              "hypothetical contracts and does not establish their traded prices or real hedge P&L."]
    (output/"report.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    print("\n".join(lines[2:25]))
    print(f"Report: {output / 'report.md'}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--date",type=date.fromisoformat,default=DEFAULT_DATE)
    args = parser.parse_args()
    name = str(args.date)
    try:
        run(args.date,_ROOT / "project_3_exotic_pricing_model_risk" / "results" / "project3_sequential"/name/"sequential_local_vol_model.json",
            _ROOT / "project_3_exotic_pricing_model_risk" / "results" / "project3_calibrated_barriers"/name,_ROOT / "project_3_exotic_pricing_model_risk" / "results" / "project3_attribution"/name)
    except (OSError,ValueError,ArithmeticError,KeyError) as error:
        parser.exit(1,f"Barrier attribution stopped: {error}\n")


if __name__=="__main__":
    main()
