"""Price a zero-rebate down-and-out call on a Heston log-spot/variance grid."""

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
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import splu

from shared.pricing import heston
from project_3_exotic_pricing_model_risk.project3_barrier_benchmark import barrier_reference, numerical, validate


HERE = Path(__file__).resolve().parent


def heston_barrier(strike, barrier, years, rate, yield_rate, parameters, *,
                   nx=192, nv=64, steps=160, upper_spot=None, vmax=.48):
    """Return the spot spline at initial variance for a continuously monitored call.

    Upper variance uses a frozen-variance barrier value as a truncation
    condition. The numerical benchmark varies that boundary explicitly.
    """
    validate(strike, barrier, years, rate, yield_rate)
    v0, kappa, theta, xi, rho = parameters
    upper = 4*strike if upper_spot is None else upper_spot
    if (not np.isfinite([v0, kappa, theta, xi, rho, upper, vmax]).all()
            or not (0 < v0 < vmax and 0 < theta < vmax and kappa > 0 and xi >= 0
                    and abs(rho) < 1 and upper > strike and min(nx, nv, steps) >= 4)):
        raise ValueError("Invalid Heston parameters or grid.")

    x = np.linspace(np.log(barrier), np.log(upper), nx+1)
    spot_grid = np.exp(x)
    spot_grid[0], spot_grid[-1] = barrier, upper
    variances = np.linspace(0, vmax, nv+1)
    dx, dv = x[1]-x[0], variances[1]
    stride = nx+1
    rows, columns, weights = [], [], []

    for j, variance in enumerate(variances[:-1]):
        drift_x = rate-yield_rate-variance/2
        drift_v = kappa*(theta-variance)
        diffusion_x = variance/(2*dx**2)
        diffusion_v = xi**2*variance/(2*dv**2)
        mixed = rho*xi*variance/(4*dx*dv)
        # Drift upwinding where a centred one-dimensional stencil loses monotonicity.
        left, right = diffusion_x-drift_x/(2*dx), diffusion_x+drift_x/(2*dx)
        if min(left,right) < 0:
            left, right = diffusion_x+max(-drift_x,0)/dx, diffusion_x+max(drift_x,0)/dx
        down, up = diffusion_v-drift_v/(2*dv), diffusion_v+drift_v/(2*dv)
        if j == 0:
            down, up = 0., drift_v/dv
        elif min(down,up) < 0:
            down = diffusion_v+max(-drift_v,0)/dv
            up = diffusion_v+max(drift_v,0)/dv
        stencil = {0: -rate-left-right-down-up, -1:left, 1:right, stride:up}
        if j:
            stencil.update({-stride:down, stride+1:mixed, -stride-1:mixed,
                            stride-1:-mixed, -stride+1:-mixed})
        for i in range(1,nx):
            index = j*stride+i
            for offset, value in stencil.items():
                if value:
                    rows.append(index)
                    columns.append(index+offset)
                    weights.append(value)

    size = stride*(nv+1)
    operator = coo_matrix((weights,(rows,columns)),shape=(size,size)).tocsc()
    dt = years/steps
    identity = eye(size,format="csc")
    implicit = splu(identity-dt/2*operator)
    explicit = identity+dt/2*operator
    values = np.tile(np.maximum(spot_grid-strike,0), nv+1)

    def boundaries(rhs, tau):
        grid = rhs.reshape(nv+1,stride)
        grid[-1,:], _ = barrier_reference(spot_grid,strike,barrier,tau,rate,yield_rate,np.sqrt(vmax))
        grid[:,0] = 0
        grid[:,-1] = max(upper*np.exp(-yield_rate*tau)-strike*np.exp(-rate*tau),0)

    for half in (1,2):
        boundaries(values,half*dt/2)
        values = implicit.solve(values)
    for n in range(2,steps+1):
        rhs = explicit @ values
        boundaries(rhs,n*dt)
        values = implicit.solve(rhs)
    grid = values.reshape(nv+1,stride)
    at_v0 = CubicSpline(variances,grid,axis=0)(v0)
    if not np.isfinite(at_v0).all():
        raise ValueError("The Heston solve returned nonfinite values.")
    return CubicSpline(x,at_v0,extrapolate=False)


def benchmark(output):
    strike, barrier, years, rate, q = 100.,85.,.5,.04,.015
    args = (strike, barrier, years, rate, q)
    spots = np.array([86.,95.,100.,110.])
    ref, ref_delta = barrier_reference(spots,*args,.20)
    cases = {
        "constant variance": (.04,1.5,.04,0.,0.),
        "stochastic variance": (.04,1.5,.04,.35,-.65),
    }
    grids = [(96,24,80),(192,48,160),(384,96,320)]
    records, solutions = [], {}
    for label, params in cases.items():
        for nx,nv,steps in grids:
            print(f"{label}: {nx} spot × {nv} variance × {steps} time intervals",flush=True)
            spline=heston_barrier(*args,params,nx=nx,nv=nv,steps=steps)
            price,delta=numerical(spline,spots,barrier)
            solutions[label,nx] = (price,delta)
            for s,p,d in zip(spots,price,delta):
                records.append(dict(case=label,spot_intervals=nx,variance_intervals=nv,
                                    time_intervals=steps,spot=s,price=p,delta=d))

    flat = solutions["constant variance",384]
    fine = solutions["stochastic variance",384]
    middle = solutions["stochastic variance",192]
    coarse = solutions["stochastic variance",96]
    near_flat = numerical(heston_barrier(*args,(.04,1.5,.04,.001,-.65),
                                         nx=384,nv=96,steps=320),spots,barrier)
    wider = numerical(heston_barrier(*args,cases["stochastic variance"],
                                      nx=448,nv=144,steps=320,upper_spot=500.,vmax=.72),
                      spots,barrier)
    print("Checking vanilla bounds and sensitivity to the knock-out level.",flush=True)
    vanilla = heston(spots,strike,years,False,rate,q,cases["stochastic variance"],
                     nodes=384,cutoff=400)[0]
    lower = numerical(heston_barrier(strike,80.,years,rate,q,cases["stochastic variance"],
                                     nx=384,nv=96,steps=320),spots,80.)[0]
    higher = numerical(heston_barrier(strike,85.5,years,rate,q,cases["stochastic variance"],
                                      nx=384,nv=96,steps=320),spots,85.5)[0]

    def gap(first,second):
        return tuple(float(np.max(np.abs(a-b))) for a,b in zip(first,second))

    flat_error = gap(flat,(ref,ref_delta))
    low_noise_error = gap(near_flat,(ref,ref_delta))
    coarse_move = gap(coarse,middle)
    fine_move = gap(middle,fine)
    boundary_move = gap(wider,fine)
    bounds_ok = bool(np.all((fine[0]>=-1e-7)&(fine[0]<=vanilla+1e-7)))
    ordered = bool(np.all((lower>=fine[0]-1e-7)&(fine[0]>=higher-1e-7)))
    passed = (max(flat_error[0],low_noise_error[0])<.005
              and max(flat_error[1],low_noise_error[1])<.002
              and fine_move[0]<.015 and fine_move[1]<.005
              and boundary_move[0]<.015 and boundary_move[1]<.005 and bounds_ok and ordered)
    output.mkdir(parents=True,exist_ok=True)
    with (output/"grid_prices.csv").open("w",newline="",encoding="utf-8") as stream:
        writer=csv.DictWriter(stream,fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)
    lines=[
        "# Project 3 — Heston barrier solver benchmark","",
        f"Benchmark: {'PASS' if passed else 'CHECK FAILED'}.",
        "Hypothetical European down-and-out call. Strike 100, lower barrier 85, "
        "maturity 0.5 years, zero rebate, rate 4%, dividend yield 1.5%.",
        "Stochastic parameters: initial and long-run variance 0.04, mean reversion 1.5, "
        "volatility of variance shocks 0.35, correlation −0.65.","",
        "| Check | Max price difference | Max delta difference |","| --- | ---: | ---: |"]
    for name,pair in (
        ("Constant variance vs exact barrier reference",flat_error),
        ("Small nonzero variance noise vs exact constant-volatility reference",low_noise_error),
        ("Stochastic coarse to middle grid",coarse_move),
        ("Stochastic middle to fine grid",fine_move),
        ("Stochastic wider spot and variance boundaries",boundary_move)):
        lines.append(f"| {name} | {pair[0]:.6g} | {pair[1]:.6g} |")
    lines.extend(["",f"Barrier price between zero and vanilla price: {'PASS' if bounds_ok else 'FAIL'}.",
                  f"Price decreases when the lower barrier rises: {'PASS' if ordered else 'FAIL'}.",
                  "", "Differences are maxima across spots 86, 95, 100 and 110. "
                  "The benchmarks require price and delta errors below 0.005 and 0.002 in the "
                  "constant-variance cases. The last stochastic refinement and wider-domain "
                  "comparison must remain below 0.015 price points and 0.005 in delta.",
                  "", "The upper variance boundary uses a frozen-variance price. The wider-domain "
                  "check changes both spot and variance cutoffs and also changes grid spacing. "
                  "The stochastic checks measure numerical stability for this contract and "
                  "parameter set, without an independent exact stochastic barrier reference."])
    (output/"report.md").write_text("\n".join(lines)+"\n",encoding="utf-8")

    fig,axes=plt.subplots(1,2,figsize=(11,4.5),layout="constrained",facecolor="#F3F7FA")
    fig.suptitle("Project 3 · Heston knock-out call benchmark",fontsize=20,weight="bold")
    for i,ax in enumerate(axes):
        for label,color in (("stochastic variance","#075C9F"),("constant variance","#A44812")):
            ax.plot(spots,solutions[label,384][i],marker="o",color=color,label=label.capitalize())
        ax.scatter(spots,(ref,ref_delta)[i],marker="x",color="#253C56",label="Exact constant-vol reference")
        ax.set(xlabel="Index level",ylabel=("Price (index points)","Spot delta")[i])
        ax.grid(alpha=.22)
        ax.legend(frameon=False,fontsize=8)
    for suffix in ("png","pdf"):
        fig.savefig(output/f"heston_barrier_benchmark.{suffix}",dpi=200)
    plt.close(fig)
    print("\n".join(lines[2:15]))
    print(f"Report: {output / 'report.md'}")
    return 0 if passed else 1


if __name__=="__main__":
    raise SystemExit(benchmark(_ROOT / "project_3_exotic_pricing_model_risk" / "results" / "project3_heston_barrier"))
