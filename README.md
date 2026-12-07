# SPX Derivatives Pricing and Model Risk

Three connected quantitative investigations of SPX options, from empirical vanilla pricing through volatility-surface validation to exotic derivative model risk.

## Repository guide

| Investigation | Scope | Folder |
|---|---|---|
| 1 | Black–Scholes and Heston calibration, pricing comparison, numerical checks and hedging prototype | [project_1_empirical_option_pricing](project_1_empirical_option_pricing/) |
| 2 | Implied volatility, constrained surface construction and withheld-expiry testing | [project_2_volatility_surface_validation](project_2_volatility_surface_validation/) |
| 3 | Local-volatility and Heston barrier pricing, sensitivity and model risk attribution | [project_3_exotic_pricing_model_risk](project_3_exotic_pricing_model_risk/) |

`shared/` contains the original pricing and calibration modules used across investigations. `data_tools/` contains ThetaData download and probe scripts. `data/` holds local market inputs. Each investigation has its own `results/` directory, preserving original output subfolder names.

## Local setup

From the repository root, create a Python environment and run `python -m pip install -r requirements.txt`. For optional ThetaData acquisition, install `requirements-data.txt` and consult the provider's instructions; the exact original vendor-client version was not supplied.

Run scripts using their paths from the repository root, for example:

```text
python project_1_empirical_option_pricing/theta_year_compare.py
python project_2_volatility_surface_validation/project2_year_heldout.py
python project_3_exotic_pricing_model_risk/project3_year_barriers.py
```

These historical commands need the original local data and may reuse existing checkpoints. Do not treat them as fresh independent replications. For offline checks, change to `project_1_empirical_option_pricing` and run `python -m unittest discover -s tests`. See each project's README for additional guidance.

## Local data and publication

The full local archive includes the original market data and generated research outputs. `.gitignore` excludes those by default; review licensing, derived data, logs and any personal information before explicitly publishing any result artifacts. The synthetic fixtures are included with Project 1. The original Project 1 instructions remain in `README_original.md` in that folder.

## Scope of this reorganisation

Mathematical algorithms and saved research outputs were not intentionally changed. Source edits are limited to import paths, repository location discovery and relocated default input/output paths. `FILE_MAP.tsv` records the original path, new path and SHA-256 hashes. Generated Python bytecode caches were omitted. No historical full-year numerical investigation was rerun as part of this administrative change.
