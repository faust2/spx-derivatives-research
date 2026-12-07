# SPX held-out expiry validation

Completed 6 of 6 dates.

| Snapshot | Omitted expiry | Model | Inside spread | RMSE | Mean outside spread |
| --- | --- | --- | ---: | ---: | ---: |
| 2025-12-04 | 2026-03-20 | Constrained spline | 1/217 | 1.68 | 0.77 |
| 2025-12-04 | 2026-03-20 | Linear total variance | 54/217 | 1.09 | 0.30 |
| 2026-03-06 | 2026-06-18 | Constrained spline | 220/220 | 0.85 | 0.00 |
| 2026-03-06 | 2026-06-18 | Linear total variance | 220/220 | 0.50 | 0.00 |
| 2026-06-05 | 2026-09-18 | Constrained spline | 268/268 | 0.77 | 0.00 |
| 2026-06-05 | 2026-09-18 | Linear total variance | 268/268 | 0.80 | 0.00 |
| 2026-09-04 | 2026-12-18 | Constrained spline | 24/249 | 2.35 | 1.38 |
| 2026-09-04 | 2026-12-18 | Linear total variance | 23/249 | 2.13 | 1.23 |
| 2026-11-16 | 2027-02-19 | Constrained spline | 132/284 | 1.24 | 0.22 |
| 2026-11-16 | 2027-02-19 | Linear total variance | 93/284 | 1.48 | 0.39 |
| 2026-12-03 | 2027-03-19 | Constrained spline | 59/271 | 1.57 | 0.62 |
| 2026-12-03 | 2027-03-19 | Linear total variance | 15/271 | 1.22 | 0.26 |

| Model | Pooled inside spread | Pooled RMSE |
| --- | ---: | ---: |
| Constrained spline | 704/1,509 | 1.51 |
| Linear total variance | 673/1,509 | 1.32 |

One interior expiry per date is omitted, nearest the midpoint of the original maturity window. Panel availability and eligibility are screened as in the multi-date validation. Neither omitted option prices nor the omitted expiry's observed parity forward enter the forecasts. Both models use the same log-linearly interpolated forward from adjacent training expiries.

The spline uses 12 strike segments, two expiry segments, and the prior 10% weighted midpoint-error budget. The benchmark interpolates total variance linearly between adjacent expiry smiles. The comparisons use screened out-of-the-money quotes inside the training strike domain. Errors are in SPX points. This is validation across expiry on the same snapshot.
