# Smooth constrained SPX surface

Snapshot: 2026-11-16. Selected expiries: 2026-12-18, 2027-01-15, 2027-02-19, 2027-05-21.
1,017 quotes. Constant annual discount rate: 4.00%.

| Fit | Quotes inside spread | Largest breach (SPX points) | Grid violations |
| --- | ---: | ---: | ---: |
| baseline | 1,017/1,017 (100.00%) | 0.0000 | 0 |
| finer knots | 1,017/1,017 (100.00%) | 0.0000 | 0 |

Dupire local volatility comparable at 29,643/29,643 interior points.
Median difference: 2.29 volatility points. 95th percentile difference: 11.58 points.

Both fits use cubic B-splines on normalised call prices, with constraints on price bounds, strike slopes, strike convexity and the maturity derivative. The baseline uses 12 strike segments and one maturity segment. The alternative uses 20 strike segments and two maturity segments.

Dupire variance uses twice the call maturity derivative divided by squared normalised strike times call strike curvature, under the proportional-carry convention. The maturity derivative is per year. Points with curvature at or below 1e-6 or a materially negative maturity derivative are omitted.

Knot sensitivity is a one-snapshot diagnostic. Project 3 also needs validation across dates and a treatment of maturities and strikes outside this fitted domain.
