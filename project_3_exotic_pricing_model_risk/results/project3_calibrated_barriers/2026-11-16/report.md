# Project 3 — Calibrated barrier comparison

Snapshot 2026-11-16. Down-and-out call, spot and strike 7416.59, maturity 95 calendar days, continuous monitoring, zero rebate.
Both models use the same 936 screened vanilla quotes through day 95 and the same carry. Rate 4.00%; dividend yield 0.122%.
Heston vanilla midpoint RMSE: 1.7617, inside spread: 310/936.

| Local-volatility backward checks | Market RMSE | Inside spread |
| --- | ---: | ---: |
| 32 days | 0.1586 | 6/7 |
| 60 days | 0.1518 | 7/7 |
| 95 days | 0.1130 | 7/7 |

Heston fit statistics cover the full shared panel. Local-volatility statistics are the saved backward-pricer checks on a selected subset.

## Price

| Barrier | Heston | Sequential local vol | Heston minus local vol | Max grid move | Max boundary move |
| --- | ---: | ---: | ---: | ---: | ---: |
| 85% | 297.44740 | 296.69576 | +0.75164 | 0.40502 | 1.02913 |
| 90% | 283.84688 | 285.61329 | -1.76641 | 0.39332 | 0.15898 |
| 95% | 232.68152 | 235.83101 | -3.14949 | 0.55049 | 0.00914 |

## Delta

| Barrier | Heston | Sequential local vol | Heston minus local vol | Max grid move | Max boundary move |
| --- | ---: | ---: | ---: | ---: | ---: |
| 85% | 0.70085 | 0.41144 | +0.28941 | 0.00076 | 0.00258 |
| 90% | 0.70524 | 0.46302 | +0.24222 | 0.00066 | 0.00077 |
| 95% | 0.75561 | 0.64382 | +0.11179 | 0.00103 | 0.00009 |

All fine-grid prices between zero and the corresponding vanilla call value: yes. The test allows 0.01 SPX points for numerical rounding.

Heston parameters (v0, mean reversion, long-run variance, vol-of-variance, correlation): 0.0447343, 10.1239, 0.0402885, 1.92385, -0.719042.

Prices are in SPX points. Deltas hold the fitted models and the reference forward fixed. Grid moves are middle-to-fine differences. Boundary moves compare the fine grid with farther spot and variance cutoffs at approximately comparable spacing. Each column takes the larger move across the models. These are numerical diagnostics, not error bounds.

The local-volatility model uses the calibrated three time intervals and flat strike-wing extension. Differences can still reflect calibration quality and model assumptions. Results concern these hypothetical contracts on this date.
