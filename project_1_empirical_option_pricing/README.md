# Project 1 — Empirical option pricing

- Main historical study: `theta_year_compare.py`; saved results: `results/theta_year_comparison/`.
- Core comparison and calibration drivers: `compare_models.py`, `calibrate_snapshots.py`; pricing and calibration modules are in `../shared/`.
- Numerical PDE: `heston_pde.py`; tests: `tests/`.
- Earlier hedging workflow: `backtest.py`, `historical_pilot.py`, `prepare_quotes.py`, `reconcile_ledger.py`, `normalize_cboe.py`, `synthetic_demo.py`, `verify_project1.py`; synthetic examples in `examples/`.
- Plots: `plot_theta_results.py`.
- Earlier acceptance evidence: `results/project1_demo_check/` and `results/project1_final_check/`. Historical hedge acceptance was blocked, rather than passed.

The saved year-long pricing report records 250 of 251 sessions, with mean daily RMSE of 56.06 (Black–Scholes) versus 19.44 (Heston) SPX points. These are same-day calibrated fits, not historical hedging results.

Run `python -m unittest discover -s tests` from this directory. `README_original.md` preserves the prior detailed instructions; existing result folders have since moved under `results/`, and the shared pricing and calibration modules have moved under `../shared/`. `RESEARCH.md` preserves the original future directions.
