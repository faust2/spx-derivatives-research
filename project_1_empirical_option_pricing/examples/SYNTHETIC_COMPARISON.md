# Synthetic SPX delta-hedging comparison

Evaluation starts 2025-04-04. Cash ledgers reconciled.

## Contemporaneous pricing fit on evaluation dates

| Model | Dates | Mean daily RMSE (index points) | Mean inside-spread fraction |
| --- | ---: | ---: | ---: |
| Black–Scholes | 9 | 11.0542 | 3.70% |
| Heston | 9 | 0.0028 | 100.00% |

## Hedge performance after simulated costs

| Scenario | Model | Episodes | Mean P&L (USD) | RMS P&L (USD) | 10th percentile (USD) | Mean turnover (shares) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| base | Black–Scholes | 3 | -458.80 | 1139.63 | -1355.63 | 1010.95 |
| double_spy_spread | Black–Scholes | 3 | -479.03 | 1148.29 | -1378.10 | 1010.95 |
| every_other_session | Black–Scholes | 3 | -370.55 | 951.68 | -995.25 | 986.93 |
| base | Heston | 3 | -339.34 | 861.04 | -966.38 | 1043.16 |
| double_spy_spread | Heston | 3 | -360.21 | 868.56 | -989.52 | 1043.16 |
| every_other_session | Heston | 3 | -254.65 | 709.02 | -805.58 | 1019.04 |
| base | Heston PDE | 1 | -993.90 | 993.90 | -993.90 | 1273.91 |

## PDE benchmark

| Option | Spot intervals | Variance intervals | Price error | Delta error |
| --- | ---: | ---: | ---: | ---: |
| call | 60 | 24 | 0.135450 | 0.014906 |
| call | 120 | 48 | 0.026530 | 0.003580 |
| call | 240 | 96 | 0.006254 | 0.000601 |
| put | 60 | 24 | 0.066708 | 0.029697 |
| put | 120 | 48 | 0.019526 | 0.008221 |
| put | 240 | 96 | 0.005636 | 0.002038 |

## Interpretation

Pricing errors measure fit to each day's own calibration quotes. Hedge P&L is evaluated on later price movements under the documented same-snapshot execution assumption. Episode statistics are descriptive.
The quote fixture is generated with Heston and illustrates the software only.
