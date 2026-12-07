"""Reprice SPX vanillas through the extended Dupire dynamics used for barriers."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
from datetime import date
from math import exp
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from project_2_volatility_surface_validation.project2_implied_volatility import DEFAULT_DATE, write
from project_3_exotic_pricing_model_risk.project3_barrier_benchmark import numerical, solve_barrier
from project_3_exotic_pricing_model_risk.project3_model_comparison import RATE, SCENARIOS, common_panel, local_fit, volatility_callback


HERE = Path(__file__).resolve().parent


def select_contracts(quotes):
    """Pick up to seven quotes per expiry across its supported strike range."""
    selected = []
    for expiry in sorted({row["expiry"] for row in quotes}):
        indices = sorted((i for i, row in enumerate(quotes) if row["expiry"] == expiry),
                         key=lambda i: quotes[i]["strike_over_forward"])
        ranks = np.unique(np.rint(np.linspace(0, len(indices)-1, 7)).astype(int))
        selected.extend(indices[i] for i in ranks)
    return selected


def vanilla(spot, strike, time, q, volatility, *, put=False, nx=1600, steps=560,
            lower_ratio=.05, upper_ratio=4):
    # Use a remote zero boundary for the vanilla call, and check sensitivity
    # explicitly by pushing it farther out in both directions.
    lower = lower_ratio*spot
    spline = solve_barrier(strike, lower, time, RATE, q, volatility,
                           spot_steps=nx, time_steps=steps, upper_spot=upper_ratio*spot)
    call, _ = numerical(spline, spot, lower)
    return float(call + (strike*exp(-RATE*time)-spot*exp(-q*time) if put else 0))


def metrics(data, label):
    error = np.array([row["fine_price"]-row["surface_price"] for row in data])
    market = np.array([row["fine_price"]-(row["bid"]+row["ask"])/2 for row in data])
    return dict(scenario=label, quotes=len(data), mean_surface_bias=float(error.mean()),
                surface_rmse=float(np.sqrt(np.mean(error**2))),
                max_surface_error=float(np.max(np.abs(error))),
                market_rmse=float(np.sqrt(np.mean(market**2))),
                inside=sum(row["bid"]-1e-5 <= row["fine_price"] <= row["ask"]+1e-5 for row in data),
                max_grid_move=max(abs(row["fine_price"]-row["middle_price"]) for row in data),
                max_domain_move=max(abs(row["fine_price"]-row["wider_price"]) for row in data))


def plot(records,day,output):
    fig,axes = plt.subplots(2,2,figsize=(11,7),sharex=True,sharey=True,
                           layout="constrained",facecolor="#F3F7FA")
    fig.suptitle(f"Does extended Dupire reprice the vanilla surface?  ·  {day:%d %b %Y}",
                 fontsize=18,weight="bold",color="#132742")
    for ax,expiry in zip(axes.flat,sorted({row["expiry"] for row in records})):
        for scenario,color in zip(SCENARIOS,("#075C9F","#3B8077","#78529B")):
            group = sorted((row for row in records if row["expiry"]==expiry and
                            row["scenario"]==scenario),key=lambda row:row["strike_over_forward"])
            ax.plot([np.log(row["strike_over_forward"]) for row in group],
                    [row["fine_price"]-row["surface_price"] for row in group],
                    marker="o",markersize=3,color=color,label=scenario.replace("Dupire: ",""))
        ax.axhline(0,color="#475A70",lw=.9,ls=":")
        ax.set_title(f"{expiry} · {group[0]['days_to_expiry']} days",loc="left")
        ax.grid(alpha=.2)
        ax.set_facecolor("#F3F7FA")
    axes[0,0].legend(frameon=False,fontsize=8)
    fig.supxlabel("Log strike / forward")
    fig.supylabel("PDE minus input-surface price (SPX points)")
    for suffix in ("png","pdf"):
        fig.savefig(output/f"dupire_vanilla_repricing.{suffix}",dpi=200)
    plt.close(fig)


def run(day,source,raw,output):
    output.mkdir(parents=True,exist_ok=True)
    spot,q,dte,strike_grid,quotes = common_panel(source,raw,day,output)
    table,surface_prices,_,diag = local_fit(strike_grid,dte,quotes)
    selected = select_contracts(quotes)
    callbacks = {label:volatility_callback(table,spot,q,label) for label in SCENARIOS}
    records = []
    for n,i in enumerate(selected,1):
        row = quotes[i]
        maturity = int(dte[row["maturity_index"]])
        time = maturity/365
        put = row["right"]=="PUT"
        print(f"[{n}/{len(selected)}] {row['expiry']} {row['right']} {row['strike']:g}",flush=True)
        for label,callback in callbacks.items():
            args = (spot,row["strike"],time,q,callback)
            middle = vanilla(*args,put=put,nx=800,steps=280)
            fine = vanilla(*args,put=put)
            # Similar log-spot spacing on a wider numerical domain.
            wider = vanilla(*args,put=put,nx=2050,lower_ratio=.02,upper_ratio=6)
            records.append(dict(expiry=row["expiry"],days_to_expiry=maturity,
                                strike=row["strike"],right=row["right"],
                                strike_over_forward=row["strike_over_forward"],
                                scenario=label,bid=row["quoted_bid"],ask=row["quoted_ask"],
                                surface_price=surface_prices[i],middle_price=middle,
                                fine_price=fine,wider_price=wider))
    write(output/"vanilla_repricing.csv",records)
    summary = [metrics([row for row in records if row["scenario"]==label],label)
               for label in SCENARIOS]
    write(output/"repricing_summary.csv",summary)
    plot(records,day,output)
    lines = ["# Project 3 — Dupire vanilla repricing check","",
             f"Snapshot {day}. {len(selected)} contracts selected across {len(dte)} anchor expiries. "
             f"Rate {RATE:.2%}; common fitted dividend yield {q:.3%}.","",
             "| Local-volatility extension | RMSE vs input surface | Max error vs input surface | "
             "RMSE vs market mid | Inside bid–ask | Max grid move | Max wider-domain move |",
             "| --- | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for row in summary:
        lines.append(f"| {row['scenario']} | {row['surface_rmse']:.4f} | {row['max_surface_error']:.4f} | "
                     f"{row['market_rmse']:.4f} | {row['inside']}/{row['quotes']} | "
                     f"{row['max_grid_move']:.4f} | {row['max_domain_move']:.4f} |")
    lines += ["", "Price errors are in SPX index points. The grid comparison doubles intervals "
              "in time and log spot. The domain comparison pushes the remote boundaries outward "
              "at comparable log-spot spacing. Puts are repriced via put–call parity.",
              "", "The input spline and its Dupire derivatives are reconstructed from the same "
              "saved smile quotes, carry fit and settings used in the barrier comparison. "
              "This tests the extended PDE dynamics, which may reprice their inputs differently "
              "because the fitted surface starts after time zero and has a finite strike range.",
              "", f"Input surface grid violations: {diag['violations']}. "
              f"Local-volatility grid interventions: {diag['invalid']} filled nodes, "
              f"{diag['clipped']} clipped nodes out of {diag['points']}. "
              "The tested quotes span each fitted expiry's strike range. "
              "The check is descriptive for these selected contracts."]
    (output/"report.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    print("\n".join(lines[2:9]))
    print(f"Report: {output / 'report.md'}")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--date",type=date.fromisoformat,default=DEFAULT_DATE)
    args=parser.parse_args()
    try:
        run(args.date,_ROOT / "project_2_volatility_surface_validation" / "results" / "project2_smiles"/str(args.date)/"implied_volatility.csv",
            _ROOT / "data" / "theta_year"/"raw",_ROOT / "project_3_exotic_pricing_model_risk" / "results" / "project3_vanilla_repricing"/str(args.date))
    except (OSError,ValueError,ArithmeticError,KeyError) as error:
        parser.exit(1,f"Vanilla repricing stopped: {error}\n")


if __name__=="__main__":
    main()
