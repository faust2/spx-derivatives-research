# SPX surface validation

2026-11-16. 1,017 quotes. Annual discount rate 4.00%.
Regularised fits preserve the minimum weighted bid–ask breach and allow up to 10% additional weighted absolute midpoint error versus the same knot setup. Roughness is measured by mean absolute spline coefficients of third strike and second maturity derivatives on unit-length coordinates.

| Objective | Resolution change | Compared interior points | Median | 95th percentile |
| --- | --- | ---: | ---: | ---: |
| original objective | Strike only | 29,643/29,643 | 0.66 | 5.11 |
| regularised | Strike only | 29,643/29,643 | 0.11 | 0.77 |
| original objective | Expiry only | 29,643/29,643 | 1.20 | 10.24 |
| regularised | Expiry only | 29,643/29,643 | 0.62 | 6.07 |
| original objective | Both coordinates | 29,643/29,643 | 2.29 | 11.58 |
| regularised | Both coordinates | 29,643/29,643 | 0.50 | 5.95 |
| original objective | Strike at finer expiry resolution | 29,643/29,643 | 1.83 | 20.12 |
| regularised | Strike at finer expiry resolution | 29,643/29,643 | 0.23 | 1.21 |
| original objective | Expiry at finer strike resolution | 29,643/29,643 | 1.97 | 9.57 |
| regularised | Expiry at finer strike resolution | 29,643/29,643 | 0.42 | 6.10 |

Changes are absolute differences in annualised local volatility, in percentage points. Each original/regularised comparison uses the same valid points. The outer 10% of each coordinate is excluded. The maps share one colour scale, capped at the largest plotted 95th percentile.

| Objective | Fit | Inside bid–ask | Largest breach (SPX points) | Grid violations |
| --- | --- | ---: | ---: | ---: |
| original objective | baseline | 1,017/1,017 | 0.0000 | 0 |
| original objective | strike finer | 1,017/1,017 | 0.0000 | 0 |
| original objective | expiry finer | 1,017/1,017 | 0.0000 | 0 |
| original objective | both finer | 1,017/1,017 | 0.0000 | 0 |
| regularised | baseline | 1,017/1,017 | 0.0000 | 0 |
| regularised | strike finer | 1,017/1,017 | 0.0000 | 0 |
| regularised | expiry finer | 1,017/1,017 | 0.0000 | 0 |
| regularised | both finer | 1,017/1,017 | 0.0000 | 0 |

The report measures sensitivity on one date over the bounded quote domain. It does not select a production local-volatility model or validate extrapolation.
