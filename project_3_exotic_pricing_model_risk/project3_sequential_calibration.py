"""Calibrate successive local-volatility intervals and reprice the anchor vanillas."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import argparse
from datetime import date
import json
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
from project_3_exotic_pricing_model_risk.project3_model_comparison import RATE, LV_MIN, LV_MAX, common_panel, local_fit
from project_3_exotic_pricing_model_risk.project3_short_time_calibration import profile, rmse
from project_3_exotic_pricing_model_risk.project3_vanilla_repricing import select_contracts, vanilla


HERE = Path(__file__).resolve().parent
LAST_DAYS = 95


def evolve(x, initial, volatility, years, steps, *, damp):
    """Forward normalised call PDE in log strike with a supplied starting curve."""
    dx, dt = x[1]-x[0], years/steps
    values = np.array(initial, dtype=float, copy=True)
    variance = volatility**2
    left = variance*(1/dx**2 + 1/(2*dx))/2
    right = variance*(1/dx**2 - 1/(2*dx))/2
    centre = -left-right
    matrix = np.zeros((3,len(x)-2))
    matrix[0,1:] = -dt*right[:-1]/2
    matrix[1] = 1-dt*centre/2
    matrix[2,:-1] = -dt*left[1:]/2
    boundary = dt*np.array([left[0]*values[0],right[-1]*values[-1]])/2
    if damp:
        for _ in range(2):
            rhs = values[1:-1].copy()
            rhs[[0,-1]] += boundary
            values[1:-1] = solve_banded((1,1),matrix,rhs,check_finite=False)
    for _ in range(int(damp),steps):
        rhs = values[1:-1]+dt*(left*values[:-2]+centre*values[1:-1]+right*values[2:])/2
        rhs[[0,-1]] += boundary
        values[1:-1] = solve_banded((1,1),matrix,rhs,check_finite=False)
    return values


def initialise(intervals):
    x = np.linspace(-1.4,1.4,intervals+1)
    return x,np.maximum(1-np.exp(x),0)


def interpolated_prices(x,values,k):
    return CubicSpline(x,values,extrapolate=False)(k)


def calibrate_intervals(quotes,target,days):
    x,values = initialise(1200)
    refined_x,refined_values = initialise(1800)
    indices = [i for i,row in enumerate(quotes) if row["maturity_index"] < len(days)]
    location = np.log([quotes[i]["strike_over_forward"] for i in indices])
    if not x[0] < location.min() < location.max() < x[-1]:
        raise ValueError("The fitted strike domain lies outside the forward grid.")
    knots = np.linspace(location.min(),location.max(),9)
    parameters = np.full(len(knots),np.log(.20))
    previous = 0
    fitted, diagnostics = [], []
    for idx,maturity in enumerate(days):
        selected = [i for i in indices if quotes[i]["maturity_index"]==idx]
        panel = [quotes[i] for i in selected]
        if len(panel)<10:
            raise ValueError(f"Fewer than ten calibration quotes at {maturity} days.")
        k = np.log([row["strike_over_forward"] for row in panel])
        factor = np.array([row["discount_forward"] for row in panel])
        parity = np.array([row["put_adjustment"] for row in panel])
        targets = (np.asarray(target)[selected]+parity)/factor
        weights = np.maximum([(row["quoted_ask"]-row["quoted_bid"])/2 for row in panel],.50)
        duration = (maturity-previous)/365
        steps = 4*(maturity-previous)
        print(f"Calibrating days {previous}–{maturity} on {len(panel)} quotes...",flush=True)

        def terminal(log_vol):
            vol = profile(knots,log_vol,x[1:-1])
            return evolve(x,values,vol,duration,steps,damp=previous==0)

        def residual(log_vol):
            prices = interpolated_prices(x,terminal(log_vol),k)
            return np.r_[(prices-targets)*factor/weights,5*np.diff(log_vol,n=2)]

        optimizer = least_squares(residual,parameters,
                                  bounds=(np.log(LV_MIN),np.log(LV_MAX)),max_nfev=160)
        if not optimizer.success or not np.isfinite(optimizer.x).all():
            raise ValueError(f"Interval ending at {maturity} days: {optimizer.message}")
        parameters = optimizer.x
        values = terminal(parameters)
        refined_vol = profile(knots,parameters,refined_x[1:-1])
        refined_values = evolve(refined_x,refined_values,refined_vol,duration,2*steps,damp=previous==0)
        prices = interpolated_prices(x,values,k)
        refined = interpolated_prices(refined_x,refined_values,k)
        if not np.isfinite(refined).all():
            raise ValueError(f"Nonfinite calibrated prices at {maturity} days.")
        fitted.append(parameters.tolist())
        diagnostics.append(dict(days_to_expiry=int(maturity),quotes=len(panel),
                                forward_rmse=rmse((prices-targets)*factor),
                                refined_forward_rmse=rmse((refined-targets)*factor),
                                max_forward_grid_move=float(np.max(np.abs((prices-refined)*factor))),
                                nodes_at_limits=int(np.count_nonzero(
                                    np.isclose(parameters,np.log(LV_MIN),atol=1e-6)
                                    | np.isclose(parameters,np.log(LV_MAX),atol=1e-6)))))
        previous = maturity
    return knots.tolist(),fitted,diagnostics


def calibrated_callback(model):
    """Load the frozen risk-neutral volatility used in the repricing check."""
    days = np.asarray(model["interval_end_days"])/365
    knots = np.asarray(model["log_spot_over_forward_knots"])
    curves = [PchipInterpolator(knots,coeff,extrapolate=False)
              for coeff in model["interval_log_volatilities"]]
    spot,q,rate = (model[name] for name in ("reference_spot","dividend_yield","rate"))

    def volatility(t,level):
        if not -1e-12 <= t <= days[-1]+1e-12:
            raise ValueError("Time lies outside the sequentially calibrated horizon.")
        interval = min(int(np.searchsorted(days,t,side="right")),len(curves)-1)
        log_ratio = np.log(np.asarray(level)/(spot*exp((rate-q)*t)))
        return np.exp(curves[interval](np.clip(log_ratio,knots[0],knots[-1])))

    return volatility


def reprice(spot,q,days,quotes,target,model):
    indices = [i for i,row in enumerate(quotes) if row["maturity_index"] < len(days)]
    subset = [quotes[i] for i in indices]
    volatility = calibrated_callback(model)
    records = []
    for i in select_contracts(subset):
        row = subset[i]
        maturity = int(days[row["maturity_index"]])
        put = row["right"]=="PUT"
        print(f"Repricing {row['expiry']} {row['right']} {row['strike']:g}...",flush=True)
        args = (spot,row["strike"],maturity/365,q,volatility)
        coarse = vanilla(*args,put=put,nx=1600,steps=4*maturity)
        fine = vanilla(*args,put=put,nx=2400,steps=8*maturity)
        records.append(dict(days_to_expiry=maturity,expiry=row["expiry"],strike=row["strike"],
                            right=row["right"],bid=row["quoted_bid"],ask=row["quoted_ask"],
                            input_surface=target[indices[i]],standard_price=coarse,refined_price=fine))
    return records


def plot(model,summary,output):
    fig,axes = plt.subplots(1,2,figsize=(11,4.6),layout="constrained",facecolor="#F3F7FA")
    fig.suptitle("Sequential local volatility · SPX vanilla checks",fontsize=19,weight="bold",color="#132742")
    knots = np.asarray(model["log_spot_over_forward_knots"])
    x = np.linspace(knots[0],knots[-1],200)
    previous = 0
    for maturity,coeff in zip(model["interval_end_days"],model["interval_log_volatilities"]):
        axes[0].plot(x,profile(knots,coeff,x),label=f"Days {previous}–{maturity}")
        previous = maturity
    axes[0].set(xlabel="Log spot / reference forward",ylabel="Annualised local volatility")
    axes[0].yaxis.set_major_formatter(PercentFormatter(1))
    axes[0].legend(frameon=False)
    dates = [str(row["days_to_expiry"]) for row in summary]
    axes[1].bar(dates,[row["backward_rmse"] for row in summary],color="#075C9F")
    axes[1].set(xlabel="Days to expiry",ylabel="Backward-pricer RMSE vs input (SPX points)")
    for ax in axes:
        ax.set_facecolor("#F3F7FA")
        ax.grid(axis="y",alpha=.25)
        ax.set_axisbelow(True)
        ax.spines[["top","right"]].set_visible(False)
    for suffix in ("png","pdf"):
        fig.savefig(output/f"sequential_vanilla_repricing.{suffix}",dpi=200)
    plt.close(fig)


def run(day,source,raw,output):
    output.mkdir(parents=True,exist_ok=True)
    spot,q,dte,strike_grid,quotes = common_panel(source,raw,day,output)
    if LAST_DAYS not in dte:
        raise ValueError("The selected input must include the 95-day anchor used by the barrier study.")
    days = dte[dte<=LAST_DAYS]
    _,target,_,_ = local_fit(strike_grid,dte,quotes)
    knots,log_vols,summary = calibrate_intervals(quotes,target,days)
    model = dict(snapshot=str(day),reference_spot=spot,rate=RATE,dividend_yield=q,
                 interval_end_days=days.tolist(),log_spot_over_forward_knots=knots,
                 interval_log_volatilities=log_vols)
    records = reprice(spot,q,days,quotes,target,model)
    for row in summary:
        group = [r for r in records if r["days_to_expiry"]==row["days_to_expiry"]]
        if not group:
            raise ValueError(f"No repricing samples at {row['days_to_expiry']} days.")
        row.update(backward_rmse=rmse([r["refined_price"]-r["input_surface"] for r in group]),
                   market_rmse=rmse([r["refined_price"]-(r["bid"]+r["ask"])/2 for r in group]),
                   max_backward_grid_move=max(abs(r["refined_price"]-r["standard_price"]) for r in group),
                   inside=sum(r["bid"]-1e-5 <= r["refined_price"] <= r["ask"]+1e-5 for r in group),
                   tested=len(group))
    write(output/"repriced_vanillas.csv",records)
    write(output/"interval_summary.csv",summary)
    (output/"sequential_local_vol_model.json").write_text(json.dumps(model,indent=2,allow_nan=False)+"\n",
                                                        encoding="utf-8")
    plot(model,summary,output)
    lines = ["# Project 3 — Sequential vanilla calibration", "",
             f"Snapshot {day}. {len(records)} vanilla checks through day {LAST_DAYS}. "
             f"Rate {RATE:.2%}, common fitted dividend yield {q:.3%}.", "",
             "| Expiry days | Forward fit RMSE | Max forward grid move | Backward RMSE vs input | "
             "Backward RMSE vs market | Max backward grid move | Inside spread |",
             "| ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for row in summary:
        lines.append(f"| {row['days_to_expiry']} | {row['refined_forward_rmse']:.4f} | "
                     f"{row['max_forward_grid_move']:.4f} | {row['backward_rmse']:.4f} | "
                     f"{row['market_rmse']:.4f} | {row['max_backward_grid_move']:.4f} | "
                     f"{row['inside']}/{row['tested']} |")
    lines += ["", "Errors and grid moves are in SPX index points. Forward fitting uses all "
              "eligible quotes at each calibration expiry and carries the preceding model call curve "
              "into each new interval. Backward repricing uses up to seven contracts per expiry. "
              "These are independent solver checks of fitted maturities.", "",
              "Each interval has nine fitted log-volatility nodes and a second-difference smoothness "
              "penalty. Volatility is flattened outside the fitted strike knots and may jump in time "
              "between intervals. The exported model is defined only through day 95. "
              "This stage does not report a revised barrier comparison."]
    (output/"report.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    print("\n".join(lines[2:9]))
    print(f"Report: {output / 'report.md'}")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--date",type=date.fromisoformat,default=DEFAULT_DATE)
    args=parser.parse_args()
    try:
        run(args.date,_ROOT / "project_2_volatility_surface_validation" / "results" / "project2_smiles"/str(args.date)/"implied_volatility.csv",
            _ROOT / "data" / "theta_year"/"raw",_ROOT / "project_3_exotic_pricing_model_risk" / "results" / "project3_sequential"/str(args.date))
    except (OSError,ValueError,ArithmeticError,KeyError) as error:
        parser.exit(1,f"Sequential calibration stopped: {error}\n")


if __name__=="__main__":
    main()
