# Project 2 — Volatility surface construction and validation

The scripts retain their original descriptive names.

1. `project2_implied_volatility.py` — construct implied-volatility smiles.
2. `project2_surface.py`, `project2_constrained_surface.py`, `project2_smooth_surface.py` and `project2_regularised_fit.py` — surface construction and fitting.
3. `project2_validate_surface.py`, `project2_multidate_validation.py`, `project2_heldout_expiry.py` — validation and selected-date tests.
4. `project2_year_heldout.py` — year-long withheld-expiry investigation.

Saved results are under `results/`, including `results/project2_year_heldout/report.md`. The report records 617 completed withheld-expiry tests covering 135,836 quotes, with pooled pricing RMSE of 1.81 for linear total variance and 2.00 for constrained splines. This is within-day maturity holdout validation, not forward-in-time forecasting.

Historical scripts use local inputs under `../data/theta_year/` and shared pricing code under `../shared/`. Run scripts in the sequence appropriate to the original investigation.
