# SPX surface pilot

Snapshot: 2026-11-16. Expiries used: 2026-12-18 (SPX), 2027-01-15 (SPX), 2027-02-19 (SPX), 2027-05-21 (SPX).
Domain: 32–186 days and log-strike/forward -0.1772 to 0.0975.
Total variance is fitted within each expiry using shape-preserving cubic interpolation and interpolated linearly across expiries at fixed log-moneyness. The domain is restricted to common observed strike coverage.

| Check | Grid comparisons | Violations |
| --- | ---: | ---: |
| Call bounds | 46,655 | 0 |
| Strike monotonicity or slope bound | 46,500 | 0 |
| Strike convexity | 46,345 | 17,600 |
| Calendar total variance | 46,354 | 0 |

Call-price checks use strike divided by forward and prices divided by discounted forward. Calendar checks use nondecreasing total variance at fixed log-moneyness under the proportional-carry convention. Tolerances are 1e-9 for prices, 1e-7 for strike slopes and 1e-10 for total variance.

These are sampled-grid diagnostics. They do not certify absence of arbitrage between grid points or outside the observed domain. This interpolation is a baseline for validation before differentiating the surface for local volatility.
