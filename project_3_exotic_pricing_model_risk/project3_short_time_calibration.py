"""Calibrate the missing first Dupire interval and recheck vanilla prices."""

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
from matplotlib.ticker import PercentFormatter
import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.linalg import solve_banded
from scipy.optimize import least_squares

from project_2_volatility_surface_validation.project2_implied_volatility import DEFAULT_DATE, write
from project_3_exotic_pricing_model_risk.project3_model_comparison import (
    RATE, SCENARIOS, LV_MIN, LV_MAX, common_panel, local_fit, volatility_callback,
)
from project_3_exotic_pricing_model_risk.project3_vanilla_repricing import select_contracts, vanilla


HERE = Path(__file__).resolve().parent


def profile(knots, log_volatility, log_strike):
    """Smooth local volatility inside the fitted wings, held flat outside."""
    interpolator = PchipInterpolator(knots, log_volatility, extrapolate=False)
    return np.exp(interpolator(np.clip(log_strike, knots[0], knots[-1])))


def forward_prices(knots, log_volatility, target, maturity, *, intervals=1000, steps=100):
    """Solve the normalised forward call PDE in log-strike from intrinsic value."""
    x = np.linspace(-1.4, 1.4, intervals+1)
    if not (x[0] <= np.min(target) <= np.max(target) <= x[-1] and maturity > 0):
        raise ValueError("Calibration strikes or maturity outside the forward grid.")
    dx, dt = x[1]-x[0], maturity/steps
    values = np.maximum(1-np.exp(x),0)
    variance = profile(knots,log_volatility,x[1:-1])**2
    a = variance*(1/dx**2 + 1/(2*dx))/2
    c = variance*(1/dx**2 - 1/(2*dx))/2
    b = -a-c
    implicit = np.zeros((3,intervals-1))
    implicit[0,1:] = -dt*c[:-1]/2
    implicit[1] = 1-dt*b/2
    implicit[2,:-1] = -dt*a[1:]/2
    boundary = dt*a[0]*values[0]/2
    # Two implicit half-steps damp the initial payoff kink.
    for _ in range(2):
        rhs = values[1:-1].copy()
        rhs[0] += boundary
        values[1:-1] = solve_banded((1,1),implicit,rhs,check_finite=False)
    for _ in range(1,steps):
        rhs = values[1:-1]+dt*(a*values[:-2]+b*values[1:-1]+c*values[2:])/2
        rhs[0] += boundary
        values[1:-1] = solve_banded((1,1),implicit,rhs,check_finite=False)
    return CubicSpline(x,values,extrapolate=False)(target)


def calibrate(quotes, fitted_prices, maturity):
    first = [i for i,q in enumerate(quotes) if q["maturity_index"] == 0]
    if len(first) < 10:
        raise ValueError("Fewer than ten target quotes at the first fitted expiry.")
    panel = [quotes[i] for i in first]
    k = np.log([q["strike_over_forward"] for q in panel])
    factor = np.array([q["discount_forward"] for q in panel])
    parity = np.array([q["put_adjustment"] for q in panel])
    targets = (np.asarray(fitted_prices)[first]+parity)/factor
    widths = np.maximum([(q["quoted_ask"]-q["quoted_bid"])/2 for q in panel], .50)
    knots = np.linspace(k.min(),k.max(),9)
    if knots[0] >= knots[-1]:
        raise ValueError("The first expiry has no usable strike range.")

    def residual(log_volatility):
        error = (forward_prices(knots,log_volatility,k,maturity)-targets)*factor
        smoothness = np.diff(log_volatility,n=2)
        return np.r_[error/widths, 5*smoothness]

    fit = least_squares(residual,np.full(len(knots),np.log(.20)),
                        bounds=(np.log(LV_MIN),np.log(LV_MAX)),max_nfev=100)
    if not fit.success or not np.isfinite(fit.x).all():
        raise ValueError(f"The short-time calibration stopped: {fit.message}")
    fitted = forward_prices(knots,fit.x,k,maturity)
    refined = forward_prices(knots,fit.x,k,maturity,intervals=1600,steps=200)
    return knots,fit.x,rmse((fitted-targets)*factor),float(np.max(np.abs(refined-fitted)*factor))


def callback(knots, log_volatility, maturity, spot, q, later):
    interpolator = PchipInterpolator(knots,log_volatility,extrapolate=False)

    def volatility(t, level):
        if t < maturity:
            x = np.log(np.asarray(level)/(spot*exp((RATE-q)*t)))
            return np.exp(interpolator(np.clip(x,knots[0],knots[-1])))
        return later(t,level)

    return volatility


def rmse(error):
    return float(np.sqrt(np.mean(np.square(error))))


def run(day,source,raw,output):
    output.mkdir(parents=True,exist_ok=True)
    spot,q,dte,strike_grid,quotes = common_panel(source,raw,day,output)
    table,target,_,diag = local_fit(strike_grid,dte,quotes)
    first = dte[0]/365
    print(f"Calibrating the first {dte[0]} days to the fitted vanilla prices...",flush=True)
    knots,log_volatility,fit_error,forward_move = calibrate(quotes,target,first)
    original = volatility_callback(table,spot,q,SCENARIOS[0])
    joined = callback(knots,log_volatility,first,spot,q,original)
    selected = select_contracts(quotes)
    records = []
    for n,i in enumerate(selected,1):
        item = quotes[i]
        days = int(dte[item["maturity_index"]])
        put = item["right"]=="PUT"
        print(f"[{n}/{len(selected)}] {item['expiry']} {item['right']} {item['strike']:g}",flush=True)
        args = (spot,item["strike"],days/365,q)
        baseline = vanilla(*args,original,put=put)
        repaired = vanilla(*args,joined,put=put)
        refined = vanilla(*args,joined,put=put,nx=2400,steps=840)
        records.append(dict(expiry=item["expiry"],days_to_expiry=days,strike=item["strike"],
                            right=item["right"],bid=item["quoted_bid"],ask=item["quoted_ask"],
                            input_surface=target[i],original_price=baseline,
                            repaired_price=repaired,refined_price=refined))
    write(output/"vanilla_recheck.csv",records)
    write(output/"short_time_nodes.csv",
          [dict(log_strike_over_forward=k,local_volatility=v)
           for k,v in zip(knots,np.exp(log_volatility))])
    lines = ["# Project 3 — Short-time local-volatility calibration","",
             f"Snapshot {day}. {len(records)} contracts across {len(dte)} expiries. "
             f"The first fitted expiry is {dte[0]} calendar days from the snapshot.",
             f"Forward calibration RMSE against the first fitted slice: {fit_error:.4f} SPX points. "
             f"Largest forward-grid refinement change: {forward_move:.4f} points.","",
             "| Days to expiry | Original RMSE | Calibrated RMSE | Max calibrated grid move | "
             "Calibrated inside spread |","| ---: | ---: | ---: | ---: | ---: |"]
    aggregates = []
    for dt in [*dte,"All"]:
        group = [row for row in records if dt=="All" or row["days_to_expiry"]==dt]
        original_error = rmse([r["original_price"]-r["input_surface"] for r in group])
        joined_error = rmse([r["refined_price"]-r["input_surface"] for r in group])
        movement = max(abs(r["refined_price"]-r["repaired_price"]) for r in group)
        inside = sum(r["bid"]-1e-5 <= r["refined_price"] <= r["ask"]+1e-5 for r in group)
        lines.append(f"| {dt} | {original_error:.4f} | {joined_error:.4f} | {movement:.4f} | "
                     f"{inside}/{len(group)} |")
        if dt!="All":
            aggregates.append((original_error,joined_error))
    lines += ["", "RMSE and grid changes are in SPX index points. RMSE here is against the "
              "input spline. Bid–ask coverage uses the original market quotes.",
              "", "Before the first expiry the model uses a time-independent local volatility "
              "in forward-normalised coordinates. Nine log-volatility nodes are fitted to "
              "the first spline slice with a penalty on second differences. "
              "The normalised forward call PDE starts at intrinsic value. "
              "After the first expiry the original Dupire dynamics are used. "
              "The early-time volatility is held flat in the wings and the time join may have a jump.",
              "", f"Original Dupire grid interventions: {diag['invalid']} filled and "
              f"{diag['clipped']} clipped nodes. The first expiry supplies calibration targets. "
              "Repricing at later expiries tests how well that initial fit carries through "
              "the original dynamics. This check does not validate a barrier price."]
    (output/"report.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    print("\n".join(lines[2:8+len(dte)+1]))
    print(f"Report: {output / 'report.md'}")

    fig,axes = plt.subplots(1,2,figsize=(11,4.6),layout="constrained",facecolor="#F3F7FA")
    fig.suptitle(f"Can a calibrated short-time model recover vanilla prices?  ·  {day:%d %b %Y}",
                 fontsize=16,weight="bold",color="#132742")
    x = np.linspace(knots[0],knots[-1],200)
    axes[0].plot(x,profile(knots,log_volatility,x),color="#075C9F")
    axes[0].scatter(knots,np.exp(log_volatility),color="#075C9F",s=18)
    axes[0].set(xlabel="Log strike / forward",ylabel="Short-time annualised local volatility")
    axes[0].yaxis.set_major_formatter(PercentFormatter(1))
    a,b = np.array(aggregates).T
    locations = np.arange(len(dte))
    axes[1].bar(locations-.17,a,.32,color="#A44812",label="Original extension")
    axes[1].bar(locations+.17,b,.32,color="#075C9F",label="Calibrated extension")
    axes[1].set_xticks(locations,dte)
    axes[1].set(xlabel="Days to expiry",ylabel="RMSE vs input surface (SPX points)")
    axes[1].legend(frameon=False,fontsize=8)
    for ax in axes:
        ax.set_facecolor("#F3F7FA")
        ax.set_axisbelow(True)
        ax.grid(axis="y",alpha=.25)
        ax.spines[["top","right"]].set_visible(False)
    for suffix in ("png","pdf"):
        fig.savefig(output/f"short_time_repricing.{suffix}",dpi=200)
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--date",type=date.fromisoformat,default=DEFAULT_DATE)
    args=parser.parse_args()
    try:
        run(args.date,_ROOT / "project_2_volatility_surface_validation" / "results" / "project2_smiles"/str(args.date)/"implied_volatility.csv",
            _ROOT / "data" / "theta_year"/"raw",_ROOT / "project_3_exotic_pricing_model_risk" / "results" / "project3_short_time"/str(args.date))
    except (OSError,ValueError,ArithmeticError,KeyError) as error:
        parser.exit(1,f"Short-time calibration stopped: {error}\n")


if __name__=="__main__":
    main()
