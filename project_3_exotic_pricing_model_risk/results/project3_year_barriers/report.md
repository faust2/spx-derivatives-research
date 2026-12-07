# Project 3 — Year-long SPX barrier model risk

239 of 251 sessions produced paired model prices. Skipped 1; failed 11; pending 0.

| Barrier | Usable dates | Median price gap | Median delta gap | Heston delta higher | Delta gap above tested moves | Knock-out narrows delta gap | Price reversals above tested moves* |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 85% | 239 | -1.162 | +0.2785 | 239/239 | 239/239 | 239/239 | 71/239 |
| 90% | 239 | -4.703 | +0.2423 | 239/239 | 239/239 | 239/239 | 144/239 |
| 95% | 239 | -8.194 | +0.1272 | 239/239 | 239/239 | 239/239 | 148/239 |

*A reversal is a price gap with the opposite sign to the vanilla gap. It is counted here only when the absolute barrier gap exceeds the sum of the models’ largest observed grid or boundary moves. This is a numerical screen, not a confidence interval or a proof of convergence.

The hypothetical contracts are continuously monitored 95-day zero-rebate down-and-out calls struck at the valuation spot. Each date uses a common vanilla panel with up to three expiries below day 95 and the nearest available expiry on or after day 95, plus common fitted carry. The spline provides targets for the sequential local-volatility calibration. The local model uses a flat wing extension. Dates or cases that fail the stated coverage and vanilla-bound checks are recorded in the CSV outputs.

All gaps are Heston minus local volatility. Delta holds the model parameters, reference forward and contract terms fixed. The results describe model disagreement on the saved market snapshots. They do not establish traded barrier prices or hedge P&L.
