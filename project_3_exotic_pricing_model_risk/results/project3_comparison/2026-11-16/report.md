# Project 3 — Heston vs Dupire barrier comparison

Market snapshot 2026-11-16. SPX close 7416.59. European down-and-out call, strike 7416.59, maturity 95 calendar days, continuous monitoring, zero rebate.
Both models used 1,016 screened vanilla quotes and constant carry: rate 4.00%, fitted common dividend yield 0.122%.

| Vanilla fit | Midpoint RMSE | Quotes inside spread |
| --- | ---: | ---: |
| Heston | 2.37 | 287 |
| Dupire input surface | 0.29 | 1,005 |

| Barrier | Heston price | Dupire price | Heston minus Dupire | Max grid move | Max extension move |
| --- | ---: | ---: | ---: | ---: | ---: |
| 85% | 296.5309 | 285.3996 | 11.1314 | 0.4987 | 1.1883 |
| 90% | 282.2797 | 277.1905 | 5.0892 | 0.4751 | 1.7956 |
| 95% | 230.7621 | 233.0571 | -2.2950 | 0.6186 | 2.2628 |

| Barrier | Heston delta | Dupire delta | Heston minus Dupire | Max grid move | Max extension move |
| --- | ---: | ---: | ---: | ---: | ---: |
| 85% | 0.70591 | 0.42420 | 0.28171 | 0.00099 | 0.05204 |
| 90% | 0.71091 | 0.46489 | 0.24602 | 0.00088 | 0.04221 |
| 95% | 0.75849 | 0.63611 | 0.12238 | 0.00128 | 0.01723 |

Prices in SPX points. Deltas hold each fitted model fixed, including the Dupire reference forward anchored to today's spot. Grid moves are the maximum middle-to-fine changes across both models and all extensions. Extension moves compare each alternative with the flat-edge Dupire case at the fine grid.

Heston parameters (v0, mean reversion, long-run variance, vol-of-variance, correlation): 0.0420686, 7.69244, 0.0436453, 1.75227, -0.721034. Upper variance boundary 0.480.
Dupire grid: 1/46,655 nodes filled from nearby nodes because Dupire was undefined there. 29 nodes were clipped to the 4%–90% volatility safeguards. Input surface grid violations: 0.

Flat extension clamps time and strike to the fitted domain. The short-time alternative blends the first usable time slice in variance from ATM at time zero. The wing alternative blends the strike-edge variance toward ATM over 0.10 log-moneyness. Forward carry is fitted to the observed forwards and shared by both models. The vanilla table compares the Heston pricer with the Dupire input spline. Repricing vanillas through the extended local-volatility dynamics is a separate validation.

Barrier prices are hypothetical. Differences may reflect vanilla fit, dynamics and extension choices as well as numerical error. This is a single-date comparison.
