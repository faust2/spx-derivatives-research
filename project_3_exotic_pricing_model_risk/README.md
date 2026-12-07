# Project 3 — Exotic pricing and model risk

- Numerical benchmarks: `project3_barrier_benchmark.py`, `project3_heston_barrier.py`.
- Model setup and local-volatility work: `project3_model_comparison.py`, `project3_vanilla_repricing.py`, `project3_short_time_calibration.py`, `project3_sequential_calibration.py`.
- Barrier pricing and attribution: `project3_calibrated_barriers.py`, `project3_barrier_attribution.py`.
- Main year-long study: `project3_year_barriers.py`; saved results: `results/project3_year_barriers/`.
- Companion validation: `project3_year_heldout.py` and `results/project3_year_heldout/` preserve the separate saved run of the withheld-expiry validation also covered in Project 2. Do not count these as independent evidence.

The saved barrier report records 239 usable sessions and three barrier levels. It measures disagreement between calibrated models for hypothetical contracts, not observed exotic market prices or realised hedging P&L.

Project 3 uses shared pricing/calibration modules, Project 2's volatility-surface routines and selected saved smile outputs. It also reads the local historical data. Original output folder names are retained within `results/`.
