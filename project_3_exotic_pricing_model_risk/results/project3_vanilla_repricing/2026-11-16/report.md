# Project 3 — Dupire vanilla repricing check

Snapshot 2026-11-16. 28 contracts selected across 4 anchor expiries. Rate 4.00%; common fitted dividend yield 0.122%.

| Local-volatility extension | RMSE vs input surface | Max error vs input surface | RMSE vs market mid | Inside bid–ask | Max grid move | Max wider-domain move |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Dupire: flat extension | 16.7695 | 40.3652 | 16.7974 | 0/28 | 0.1065 | 0.0263 |
| Dupire: short-time blend | 17.5406 | 41.1140 | 17.5613 | 0/28 | 0.0821 | 0.0263 |
| Dupire: wing blend | 17.8367 | 46.0258 | 17.8647 | 0/28 | 0.1068 | 0.0261 |

Price errors are in SPX index points. The grid comparison doubles intervals in time and log spot. The domain comparison pushes the remote boundaries outward at comparable log-spot spacing. Puts are repriced via put–call parity.

The input spline and its Dupire derivatives are reconstructed from the same saved smile quotes, carry fit and settings used in the barrier comparison. This tests the extended PDE dynamics, which may reprice their inputs differently because the fitted surface starts after time zero and has a finite strike range.

Input surface grid violations: 0. Local-volatility grid interventions: 1 filled nodes, 29 clipped nodes out of 46655. The tested quotes span each fitted expiry's strike range. The check is descriptive for these selected contracts.
