# Constrained SPX call-price surface

Snapshot 2026-11-16. Annual discount rate 4.00%. 1,017 eligible quotes within the shared domain.
Inside spreads: 1,017 / 1,017 (100.00%). Largest outside-spread adjustment: 0.0000 SPX points.
Minimum total weighted spread breach: 0 (weights use half-spread, with a 0.05 SPX point floor).

| Grid check | Original surface | Constrained surface |
| --- | ---: | ---: |
| Call bounds | 0 | 0 |
| Strike monotonicity or slope bound | 0 | 0 |
| Strike convexity | 17,600 | 0 |
| Calendar total variance | 0 | 0 |

A linear program fits normalised call prices on a shared strike grid. Puts are converted to calls via parity using the saved forward. It minimises outside-spread adjustments, then midpoint deviations. Strike bounds, slopes, convexity and calendar ordering are imposed at the knots. Piecewise linear interpolation preserves these properties on the fitted domain. The audit reports sampled-grid results and its original baseline for comparison.

This price surface has slope changes at strike knots and is unsuitable for direct Dupire differentiation. Smooth, constrained repricing and derivative stability are later validation steps. The quote analysis uses the pilot's screened quotes within the shared domain.
