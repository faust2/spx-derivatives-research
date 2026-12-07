"""Benchmark a continuously monitored, zero-rebate down-and-out call solver."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import solve_banded
from scipy.special import ndtr

from shared.pricing import black_scholes


HERE = Path(__file__).resolve().parent


def validate(strike, barrier, years, rate, yield_rate):
    if (not np.isfinite([strike, barrier, years, rate, yield_rate]).all()
            or not 0 < barrier < strike or years <= 0):
        raise ValueError("Require finite inputs, positive maturity and 0 < barrier < strike.")


def barrier_reference(spot, strike, barrier, years, rate, yield_rate, volatility):
    """Price and spot delta from the absorbed log-price transition density."""
    validate(strike, barrier, years, rate, yield_rate)
    if not np.isfinite(volatility) or volatility <= 0:
        raise ValueError("Volatility must be positive and finite.")
    spots = np.asarray(spot, dtype=float)
    if not np.isfinite(spots).all() or (spots <= 0).any():
        raise ValueError("Spot must be positive and finite.")
    live = spots > barrier
    safe_spots = np.maximum(spots, barrier)
    x = np.log(safe_spots)
    b, k = np.log(barrier), np.log(strike)
    variance = volatility**2 * years
    deviation = np.sqrt(variance)
    drift = rate - yield_rate - volatility**2/2

    def payoff_moment(location):
        probability = ndtr((location-k)/deviation)
        stock_moment = np.exp(location+variance/2)*ndtr((location+variance-k)/deviation)
        return stock_moment-strike*probability, stock_moment

    direct, direct_slope = payoff_moment(x+drift*years)
    reflected, reflected_slope = payoff_moment(2*b-x+drift*years)
    tilt = 2*drift/volatility**2
    image_weight = np.exp(tilt*(b-x))
    discount = np.exp(-rate*years)
    price = discount*(direct-image_weight*reflected)
    delta = discount*(direct_slope+image_weight*(reflected_slope+tilt*reflected))/safe_spots
    # At the barrier the price is zero. The two-sided spot derivative is undefined.
    return np.where(live, price, 0.), np.where(spots == barrier, np.nan,
                                             np.where(live, delta, 0.))


def solve_barrier(strike, barrier, years, rate, yield_rate, volatility, *,
                  spot_steps=400, time_steps=200, upper_spot=None):
    """Return a log-spot spline, using implicit damping then Crank–Nicolson.

    Volatility can be constant or a function of elapsed calendar time and
    a vector of spot levels. The barrier is a grid boundary throughout.
    """
    validate(strike, barrier, years, rate, yield_rate)
    upper_spot = 4*strike if upper_spot is None else upper_spot
    if (not np.isfinite(upper_spot) or upper_spot <= strike or spot_steps < 4
            or time_steps < 2):
        raise ValueError("Require upper spot above strike and a positive, adequately sized grid.")
    x = np.linspace(np.log(barrier), np.log(upper_spot), spot_steps+1)
    spots = np.exp(x)
    spots[0], spots[-1] = barrier, upper_spot
    dx, dt = x[1]-x[0], years/time_steps
    value = np.maximum(spots-strike, 0)

    def upper(tau):
        return max(upper_spot*np.exp(-yield_rate*tau)-strike*np.exp(-rate*tau), 0)

    def advance(old, tau, step, weight):
        calendar_time = max(0., years-tau-weight*step)
        sigma = volatility(calendar_time, spots[1:-1]) if callable(volatility) else volatility
        sigma = np.broadcast_to(np.asarray(sigma, dtype=float), (spot_steps-1,))
        if not np.isfinite(sigma).all() or (sigma <= 0).any():
            raise ValueError("Volatility must be positive and finite throughout the grid.")
        diffusion = sigma**2/(2*dx**2)
        convection = (rate-yield_rate-sigma**2/2)/(2*dx)
        left, right = diffusion-convection, diffusion+convection
        if (left < 0).any() or (right < 0).any():
            raise ValueError("The drift-diffusion stencil is not monotone. Refine the spot grid.")
        centre = -2*diffusion-rate
        rhs = old[1:-1]+(1-weight)*step*(
            left*old[:-2]+centre*old[1:-1]+right*old[2:])
        high = upper(tau+step)
        rhs[-1] += weight*step*right[-1]*high
        bands = np.zeros((3, spot_steps-1))
        bands[0,1:] = -weight*step*right[:-1]
        bands[1] = 1-weight*step*centre
        bands[2,:-1] = -weight*step*left[1:]
        inside = solve_banded((1,1), bands, rhs)
        return np.r_[0.,inside,high]

    for step in range(2):
        value = advance(value, step*dt/2, dt/2, 1.)
    for step in range(1, time_steps):
        value = advance(value, step*dt, dt, .5)
    return CubicSpline(x,value,extrapolate=False)


def numerical(spline, spot, barrier):
    spot = np.asarray(spot)
    log_spot = np.log(np.maximum(spot, barrier))
    price = spline(log_spot)
    delta = spline(log_spot, 1)/np.maximum(spot, barrier)
    return (np.where(spot > barrier, price, 0.),
            np.where(spot == barrier, np.nan, np.where(spot > barrier, delta, 0.)))


def run(output):
    strike, barrier, years = 100., 85., .5
    rate, yield_rate, sigma = .04, .015, .20
    cases = np.array([86., 95., 100., 110.])
    args = (strike, barrier, years, rate, yield_rate)
    exact, exact_delta = barrier_reference(cases, *args, sigma)
    grids = [(160,80), (320,160), (640,320), (1280,640)]
    records = []
    for nx, nt in grids:
        spline = solve_barrier(*args, sigma, spot_steps=nx, time_steps=nt)
        price, delta = numerical(spline,cases,barrier)
        for s,p,d,ex,ed in zip(cases,price,delta,exact,exact_delta):
            records.append(dict(spot_steps=nx,time_steps=nt,spot=s,price=p,reference_price=ex,
                                abs_price_error=abs(p-ex),delta=d,reference_delta=ed,
                                abs_delta_error=abs(d-ed)))
    fine = [r for r in records if r["spot_steps"] == grids[-1][0]]
    price_error = max(r["abs_price_error"] for r in fine)
    delta_error = max(r["abs_delta_error"] for r in fine)
    # A wider upper boundary checks that the finest-grid comparison is not
    # dominated by its artificial upper spot cutoff.
    wider = solve_barrier(*args, sigma, spot_steps=1600, time_steps=640, upper_spot=600.)
    wider_price,wider_delta = numerical(wider,cases,barrier)
    upper_price = np.max(np.abs(wider_price-[r["price"] for r in fine]))
    upper_delta = np.max(np.abs(wider_delta-[r["delta"] for r in fine]))
    passed = price_error < .005 and delta_error < .001 and upper_price < .005 and upper_delta < .001
    output.mkdir(parents=True,exist_ok=True)
    with (output/"grid_refinement.csv").open("w",newline="",encoding="utf-8") as stream:
        writer = csv.DictWriter(stream,fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)
    maturity_spots = np.linspace(barrier+.001,125,260)
    curve, curve_delta = barrier_reference(maturity_spots,*args,sigma)
    vanilla, vanilla_delta = black_scholes(maturity_spots,strike,years,False,rate,yield_rate,sigma)
    fig, axes = plt.subplots(1,3,figsize=(14,4.8),layout="constrained",facecolor="#F3F7FA")
    fig.suptitle("Down-and-out call · constant-volatility benchmark",weight="bold",fontsize=21,
                 color="#132742")
    for ax, values, ordinary, field, title in zip(
            axes[:2],(curve,curve_delta),(vanilla,vanilla_delta),("price","delta"),
            ("Call value (index points)","Delta (per index point)")):
        ax.plot(maturity_spots,ordinary,color="#A44812",ls="--",label="Vanilla call")
        ax.plot(maturity_spots,values,color="#075C9F",label="Barrier formula")
        ax.scatter(cases,[r[field] for r in fine],facecolor="white",edgecolor="#075C9F",
                   zorder=4,label="Finest PDE grid")
        ax.axvline(barrier,color="#475A70",ls=":",label="Knock-out barrier")
        ax.set(xlabel="Index level",ylabel=title)
        ax.legend(frameon=False,fontsize=8)
    for field,color, label in (("abs_price_error","#075C9F","Price error"),
                              ("abs_delta_error","#A44812","Delta error")):
        errors = [max(r[field] for r in records if r["spot_steps"] == nx) for nx,_ in grids]
        axes[2].loglog([nx for nx,_ in grids],errors,marker="o",color=color,label=label)
    axes[2].set(xlabel="Log-spot grid intervals",ylabel="Maximum absolute error")
    axes[2].legend(frameon=False,fontsize=8)
    for ax in axes:
        ax.set_facecolor("#F3F7FA")
        ax.grid(alpha=.23)
        ax.spines[["top","right"]].set_visible(False)
    for suffix in ("png","pdf"):
        fig.savefig(output/f"barrier_benchmark.{suffix}",dpi=200)
    plt.close(fig)
    lines = [
        "# Project 3 — Down-and-out call numerical benchmark", "",
        f"Benchmark: {'PASS' if passed else 'CHECK FAILED'}.",
        "Hypothetical European call, strike 100, continuous lower barrier 85, "
        "zero rebate, maturity 0.5 years, volatility 20%, rate 4%, dividend yield 1.5%.",
        "", "| Spot intervals | Time intervals | Max price error | Max delta error |",
        "| ---: | ---: | ---: | ---: |",
    ]
    for nx,nt in grids:
        sample = [r for r in records if r["spot_steps"] == nx]
        lines.append(f"| {nx} | {nt} | {max(r['abs_price_error'] for r in sample):.6g} | "
                     f"{max(r['abs_delta_error'] for r in sample):.6g} |")
    lines.extend(["", f"Widening the upper boundary from 400 to 600 changed prices by at most "
                  f"{upper_price:.6g} points and deltas by {upper_delta:.6g}. This comparison uses "
                  "a slightly different spot spacing on the wider domain.",
                  "", "Errors are maxima over spots 86, 95, 100 and 110. Tolerances for the "
                  "finest grid and upper-boundary sensitivity are 0.005 points in price "
                  "and 0.001 in delta. The price at the barrier is zero. Delta at the barrier "
                  "is not reported because the two-sided derivative is not defined.",
                  "", "References use the method of images for the absorbed log-price density. "
                  "See [Howison, Barrier Options](https://people.maths.ox.ac.uk/howison/barriers.pdf)."])
    (output/"report.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    print("\n".join(lines[2:11]))
    print(f"Report: {output / 'report.md'}")
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(run(_ROOT / "project_3_exotic_pricing_model_risk" / "results" / "project3_barrier_benchmark"))
