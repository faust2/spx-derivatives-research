# Multi-date SPX expiry validation

Completed 6 of 6 selected dates.

| Date | Expiries | Shared interior points | Four-expiry P95 | Denser-expiry P95 |
| --- | ---: | ---: | ---: | ---: |
| 2025-12-04 | 4 vs 6 | 29,402/29,402 | 6.01 | 1.89 |
| 2026-03-06 | 4 vs 5 | 24,341/24,341 | 1.67 | 1.15 |
| 2026-06-05 | 4 vs 5 | 24,341/24,341 | 3.16 | 1.03 |
| 2026-09-04 | 4 vs 5 | 24,341/24,341 | 3.51 | 2.17 |
| 2026-11-16 | 4 vs 6 | 29,643/29,643 | 6.07 | 4.79 |
| 2026-12-03 | 4 vs 5 | 24,341/24,341 | 2.70 | 1.23 |

Denser expiries reduced the 95th-percentile sensitivity on 6 of 6 comparable dates.

Sensitivity is the absolute change in annualised local volatility from refining the maturity spline from one segment to two, in volatility percentage points. Both fits use the same strike resolution and smoothing budget.

Dates are selected at five roughly equally spaced positions in the saved manifest, plus the original pilot when available. The denser panel retains all four anchors and fills maturity gaps with additional SPX expiries covering the inner 80% of the original shared strike range. Both panels use the same common domain and valid interior grid points. The outer 10% in each coordinate is excluded from the comparison.

Fit quality is recorded per fit. Use these comparisons as a dated sensitivity study over the observed domain.
