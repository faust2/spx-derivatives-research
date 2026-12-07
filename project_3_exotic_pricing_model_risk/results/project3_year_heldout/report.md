# Project 3 — Year-long SPX held-out expiry validation

Completed 617 withheld-expiry tests. Skipped 131, failed 5, pending 0.

| Maturity | Tested | Skipped | Failed | Pending |
| --- | ---: | ---: | ---: | ---: |
| Short (30–59 days) | 118 | 131 | 2 | 0 |
| Medium (60–119 days) | 249 | 0 | 2 | 0 |
| Long (120–190 days) | 250 | 0 | 1 | 0 |

| Maturity | Model | Inside spread | Pooled RMSE | Mean outside spread | Lower RMSE tests |
| --- | --- | ---: | ---: | ---: | ---: |
| Short | Constrained spline | 10,561/32,878 (32.1%) | 2.15 | 0.93 | 67/118 |
| Short | Linear total variance | 10,837/32,878 (33.0%) | 2.39 | 1.03 | 51/118 |
| Medium | Constrained spline | 37,529/65,106 (57.6%) | 1.75 | 0.42 | 176/249 |
| Medium | Linear total variance | 29,896/65,106 (45.9%) | 1.72 | 0.57 | 73/249 |
| Long | Constrained spline | 16,210/37,852 (42.8%) | 2.27 | 0.87 | 64/250 |
| Long | Linear total variance | 23,215/37,852 (61.3%) | 1.30 | 0.31 | 186/250 |
| All | Constrained spline | 64,300/135,836 (47.3%) | 2.00 | 0.67 | 307/617 |
| All | Linear total variance | 63,948/135,836 (47.1%) | 1.81 | 0.61 | 310/617 |

Spline training grids with post-fit violations: 0.

One eligible interior SPX expiry per band is selected nearest 45, 90 or 150 days. Candidates are screened for usable quote coverage before selection. The selected expiry's prices and observed parity forward are withheld from prediction. The dense panel is used for training with the selected expiry removed if present. Both methods forecast using the same forward interpolated from neighbouring training expiries.

Scores use the same screened out-of-the-money quotes on training-supported strikes. Pooled metrics weight individual quotes equally. Errors are in SPX index points. Expiry hold-outs are within each day's chain. Counts describe the saved sample.
