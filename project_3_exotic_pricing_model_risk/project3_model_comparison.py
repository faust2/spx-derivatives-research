"""Compare Heston and Dupire on the same SPX vanilla quotes and barrier calls."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
from datetime import date, datetime
from math import exp, log
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import distance_transform_edt
from scipy.interpolate import RegularGridInterpolator

from shared.calibration import fit_panel
from shared.pricing import heston
from project_2_volatility_surface_validation.project2_implied_volatility import DEFAULT_DATE, rows, write
from project_2_volatility_surface_validation.project2_surface import load_smiles, check_grid
from project_2_volatility_surface_validation.project2_constrained_surface import observations, call_implied_variance
from project_2_volatility_surface_validation.project2_regularised_fit import basis, evaluate, solve
from project_3_exotic_pricing_model_risk.project3_barrier_benchmark import numerical, solve_barrier
from project_3_exotic_pricing_model_risk.project3_heston_barrier import heston_barrier


HERE = Path(__file__).resolve().parent
RATE = .04
MIDPOINT_BUDGET = .10
LV_MIN, LV_MAX = .04, .90
SCENARIOS = ("Dupire: flat extension", "Dupire: short-time blend", "Dupire: wing blend")


def common_panel(source, raw, day, output):
    anchors = load_smiles(source, day)
    keys = {(s[0]["root"], str(s[0]["expiry"])) for s in anchors}
    data = [row for row in rows(source) if (row["root"], row["expiry"]) in keys]
    index = [float(row["close"]) for path in raw.glob("spx_index_*.csv")
             for row in rows(path) if datetime.fromisoformat(row["created"]).date() == day]
    if len(index) != 1 or not np.isfinite(index[0]) or index[0] <= 0:
        raise ValueError(f"Expected one positive SPX close on {day}.")
    spot = index[0]
    carry_inputs = {(int(row["days_to_expiry"]), float(row["forward"])) for row in data}
    if len(carry_inputs) != len(anchors):
        raise ValueError("Expected one observed forward per selected expiry.")
    dte, original_forward = np.array(sorted(carry_inputs)).T
    times = dte/365
    carry = float(np.dot(times, np.log(original_forward/spot))/np.dot(times,times))
    q = RATE-carry
    forward = dict(zip(dte,spot*np.exp(carry*times)))
    rekeyed = [dict(row, forward=forward[int(row["days_to_expiry"])],
                    log_moneyness=log(float(row["strike"])/forward[int(row["days_to_expiry"])]))
               for row in data]
    path = output/"shared_carry_quotes.csv"
    write(path,rekeyed)
    groups = [[row for row in rekeyed if int(row["days_to_expiry"]) == maturity] for maturity in dte]
    lo = max(min(row["log_moneyness"] for row in group) for group in groups)
    hi = min(max(row["log_moneyness"] for row in group) for group in groups)
    if not lo < 0 < hi:
        raise ValueError("The common-carry quotes do not cover both sides of the forward.")
    normalised_strike = np.linspace(exp(lo),exp(hi),301)
    quotes = observations(path,anchors,normalised_strike,RATE)
    write(output/"forward_fit.csv",[
        dict(days_to_expiry=int(t),quote_implied_forward=old,common_carry_forward=new,
             difference_points=new-old)
        for t,old,new in zip(dte,original_forward,forward.values())])
    return spot,q,dte.astype(int),normalised_strike,quotes


def local_fit(strike,dte,quotes):
    times = dte/365
    xb,tb = basis(strike[0],strike[-1],12),basis(times[0],times[-1],2)
    coeff,prices,breach = solve(quotes,times,xb,tb,midpoint_budget=MIDPOINT_BUDGET)
    days = np.arange(dte[0],dte[-1]+1)
    calls,_,_,local_vol = evaluate(xb,tb,coeff,strike,days/365)
    variance = call_implied_variance(strike,days,calls)
    checks = check_grid(np.log(strike),days,variance,calls)
    invalid = ~np.isfinite(local_vol)
    if invalid.all():
        raise ValueError("Dupire variance is unavailable throughout the fitted grid.")
    # Fill unavailable nodes from the nearest valid grid node, then apply
    # volatility safeguards. Count both interventions for the report.
    nearest = distance_transform_edt(invalid,return_distances=False,return_indices=True)
    filled = local_vol[tuple(nearest)]
    clipped = (filled<LV_MIN)|(filled>LV_MAX)
    vol = np.clip(filled,LV_MIN,LV_MAX)
    table = RegularGridInterpolator((days/365,strike),vol,bounds_error=True)
    diagnostics = dict(invalid=int(invalid.sum()),clipped=int(clipped.sum()),points=vol.size,
                       violations=sum(int(mask.sum()) for mask in checks.values()))
    return table,prices,breach,diagnostics


def volatility_callback(table,spot,q,scenario):
    times,strikes = table.grid
    first,last = times[[0,-1]]
    lower,upper = strikes[[0,-1]]
    atm_first = float(table([[first,1.]])[0])

    def volatility(t,level):
        ratio = np.asarray(level)/(spot*exp((RATE-q)*t))
        x = np.clip(ratio,lower,upper)
        clipped_time = np.clip(t,first,last)
        at_edge = table(np.column_stack((np.full_like(x,clipped_time),x)))
        if scenario == SCENARIOS[1] and t < first:
            # Blend in variance from first-expiry ATM to the whole first slice.
            weight = t/first
            return np.sqrt(weight*at_edge**2+(1-weight)*atm_first**2)
        if scenario == SCENARIOS[2]:
            # Blend to the contemporaneous ATM variance over 10% in log strike.
            weight = np.clip(np.abs(np.log(ratio/x))/.10,0,1)
            atm = float(table([[clipped_time,1.]])[0])
            return np.sqrt((1-weight)*at_edge**2+weight*atm**2)
        return at_edge

    return volatility


def fit_metrics(prices,bid,ask):
    return dict(rmse=float(np.sqrt(np.mean((prices-(bid+ask)/2)**2))),
                inside=int(np.sum((prices>=bid-1e-5)&(prices<=ask+1e-5))))


def compare_prices(spot,q,years,params,table):
    strike = spot
    vmax = max(.48, 4*params[0], 4*params[2])
    records = []
    for barrier_ratio in (.85,.90,.95):
        args = (strike,spot*barrier_ratio,years,RATE,q)
        for level,nx,nv,nt in (("middle",192,48,160),("fine",384,96,320)):
            print(f"Barrier {barrier_ratio:.0%} of spot · {level} grids",flush=True)
            heston_grid = heston_barrier(*args,params,nx=nx,nv=nv,steps=nt,vmax=vmax)
            price,delta = numerical(heston_grid,spot,args[1])
            records.append(dict(barrier_ratio=barrier_ratio,model="Heston",grid=level,
                                price=float(price),delta=float(delta)))
            for label in SCENARIOS:
                callback = volatility_callback(table,spot,q,label)
                grid = solve_barrier(*args,callback,spot_steps=2*nx,time_steps=nt)
                price,delta = numerical(grid,spot,args[1])
                records.append(dict(barrier_ratio=barrier_ratio,model=label,grid=level,
                                    price=float(price),delta=float(delta)))
    return records,vmax


def summarise(records):
    metrics = []
    for ratio in sorted({r["barrier_ratio"] for r in records}):
        values = {(r["model"],r["grid"]):r for r in records if r["barrier_ratio"] == ratio}
        reference = values[SCENARIOS[0],"fine"]
        h = values["Heston","fine"]

        def movement(model,metric):
            return abs(values[model,"fine"][metric]-values[model,"middle"][metric])

        metrics.append(dict(
            barrier_ratio=ratio,heston_price=h["price"],dupire_price=reference["price"],
            heston_minus_dupire_price=h["price"]-reference["price"],
            price_grid_move=max(movement(model,"price") for model in ("Heston",*SCENARIOS)),
            extension_price_move=max(abs(values[m,"fine"]["price"]-reference["price"])
                                     for m in SCENARIOS[1:]),
            heston_delta=h["delta"],dupire_delta=reference["delta"],
            heston_minus_dupire_delta=h["delta"]-reference["delta"],
            delta_grid_move=max(movement(model,"delta") for model in ("Heston",*SCENARIOS)),
            extension_delta_move=max(abs(values[m,"fine"]["delta"]-reference["delta"])
                                     for m in SCENARIOS[1:])))
    return metrics


def plot(records,day,output):
    fig,axes = plt.subplots(1,2,figsize=(11,4.7),layout="constrained",facecolor="#F3F7FA")
    colors = ("#A44812","#075C9F","#3B8077","#78529B")
    fig.suptitle(f"SPX down-and-out calls · {day:%d %B %Y}",fontsize=21,weight="bold")
    for ax,field,label in zip(axes,("price","delta"),("Price (SPX points)","Spot delta")):
        for model,color in zip(("Heston",*SCENARIOS),colors):
            rows_for_model = [r for r in records if r["grid"]=="fine" and r["model"]==model]
            ax.plot([100*r["barrier_ratio"] for r in rows_for_model],
                    [r[field] for r in rows_for_model],marker="o",color=color,label=model)
        ax.set(xlabel="Barrier (% of valuation spot)",ylabel=label)
        ax.set_facecolor("#F3F7FA")
        ax.grid(alpha=.23)
        ax.spines[["top","right"]].set_visible(False)
    axes[0].legend(frameon=False,fontsize=8)
    for suffix in ("png","pdf"):
        fig.savefig(output/f"spx_barrier_model_comparison.{suffix}",dpi=200)
    plt.close(fig)


def run(day,source,raw,output):
    output.mkdir(parents=True,exist_ok=True)
    spot,q,dte,strike_grid,quotes = common_panel(source,raw,day,output)
    strikes = np.array([item["strike"] for item in quotes])
    years = np.array([dte[item["maturity_index"]]/365 for item in quotes])
    puts = np.array([item["right"]=="PUT" for item in quotes])
    bid,ask = (np.array([item[key] for item in quotes]) for key in ("quoted_bid","quoted_ask"))
    print(f"{len(quotes):,} shared vanilla quotes. Calibrating Heston...",flush=True)
    _,params,_,h_price = fit_panel(spot,strikes,years,puts,bid,ask,RATE,q)
    print("Fitting the Dupire input surface...",flush=True)
    table,l_price,_,diag = local_fit(strike_grid,dte,quotes)
    h_metrics,l_metrics = fit_metrics(h_price,bid,ask),fit_metrics(l_price,bid,ask)
    write(output/"vanilla_fit.csv",[
        dict(expiry=item["expiry"],strike=item["strike"],right=item["right"],bid=b,ask=a,
             heston_price=h,dupire_surface_price=l)
        for item,b,a,h,l in zip(quotes,bid,ask,h_price,l_price)])
    maturity = int(dte[np.argmin(abs(dte-95))])
    records,vmax = compare_prices(spot,q,maturity/365,params,table)
    metrics = summarise(records)
    write(output/"barrier_prices.csv",records)
    write(output/"model_differences.csv",metrics)
    plot(records,day,output)
    lines = ["# Project 3 — Heston vs Dupire barrier comparison","",
             f"Market snapshot {day}. SPX close {spot:.2f}. European down-and-out call, "
             f"strike {spot:.2f}, maturity {maturity} calendar days, continuous monitoring, zero rebate.",
             f"Both models used {len(quotes):,} screened vanilla quotes and constant carry: "
             f"rate {RATE:.2%}, fitted common dividend yield {q:.3%}.",
             "", "| Vanilla fit | Midpoint RMSE | Quotes inside spread |",
             "| --- | ---: | ---: |",
             f"| Heston | {h_metrics['rmse']:.2f} | {h_metrics['inside']:,} |",
             f"| Dupire input surface | {l_metrics['rmse']:.2f} | {l_metrics['inside']:,} |",
             "", "| Barrier | Heston price | Dupire price | Heston minus Dupire | Max grid move | Max extension move |",
             "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for row in metrics:
        lines.append(f"| {row['barrier_ratio']:.0%} | {row['heston_price']:.4f} | "
                     f"{row['dupire_price']:.4f} | {row['heston_minus_dupire_price']:.4f} | "
                     f"{row['price_grid_move']:.4f} | {row['extension_price_move']:.4f} |")
    lines += ["", "| Barrier | Heston delta | Dupire delta | Heston minus Dupire | Max grid move | Max extension move |",
              "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for row in metrics:
        lines.append(f"| {row['barrier_ratio']:.0%} | {row['heston_delta']:.5f} | "
                     f"{row['dupire_delta']:.5f} | {row['heston_minus_dupire_delta']:.5f} | "
                     f"{row['delta_grid_move']:.5f} | {row['extension_delta_move']:.5f} |")
    lines += ["", "Prices in SPX points. Deltas hold each fitted model fixed, including the "
              "Dupire reference forward anchored to today's spot. Grid moves are the maximum "
              "middle-to-fine changes across both models and all extensions. Extension moves "
              "compare each alternative with the flat-edge Dupire case at the fine grid.",
              "", f"Heston parameters (v0, mean reversion, long-run variance, vol-of-variance, correlation): "
              f"{', '.join(f'{x:.6g}' for x in params)}. Upper variance boundary {vmax:.3f}.",
              f"Dupire grid: {diag['invalid']:,}/{diag['points']:,} nodes filled from nearby "
              f"nodes because Dupire was undefined there. {diag['clipped']:,} nodes were "
              f"clipped to the {LV_MIN:.0%}–{LV_MAX:.0%} volatility safeguards. "
              f"Input surface grid violations: {diag['violations']:,}.",
              "", "Flat extension clamps time and strike to the fitted domain. The short-time "
              "alternative blends the first usable time slice in variance from ATM at time zero. "
              "The wing alternative blends the strike-edge variance toward ATM over 0.10 log-moneyness. "
              "Forward carry is fitted to the observed forwards and shared by both models. "
              "The vanilla table compares the Heston pricer with the Dupire input spline. "
              "Repricing vanillas through the extended local-volatility dynamics is a separate validation.",
              "", "Barrier prices are hypothetical. Differences may reflect vanilla fit, dynamics "
              "and extension choices as well as numerical error. This is a single-date comparison."]
    (output/"report.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    print("\n".join(lines[2:21]))
    print(f"Report: {output / 'report.md'}")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--date",type=date.fromisoformat,default=DEFAULT_DATE)
    args=parser.parse_args()
    try:
        run(args.date,_ROOT / "project_2_volatility_surface_validation" / "results" / "project2_smiles"/str(args.date)/"implied_volatility.csv",
            _ROOT / "data" / "theta_year"/"raw",_ROOT / "project_3_exotic_pricing_model_risk" / "results" / "project3_comparison"/str(args.date))
    except (OSError,ValueError,ArithmeticError,KeyError) as error:
        parser.exit(1,f"Model comparison stopped: {error}\n")


if __name__=="__main__":
    main()
