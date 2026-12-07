# Project 3 — Barrier price and delta attribution

Snapshot 2026-11-16. Spot and strike 7416.59. 95 calendar days to expiry.

| Vanilla call | Price (SPX points) | Spot delta |
| --- | ---: | ---: |
| Heston | 301.18873 | 0.69668 |
| Sequential local volatility | 300.74363 | 0.38784 |

## Price gap (SPX points)

| Barrier | Vanilla gap | Knock-out contribution | Net barrier gap | Max barrier grid move | Max barrier boundary move |
| --- | ---: | ---: | ---: | ---: | ---: |
| 85% | +0.44510 | +0.30654 | +0.75164 | 0.40502 | 1.02913 |
| 90% | +0.44510 | -2.21151 | -1.76641 | 0.39332 | 0.15898 |
| 95% | +0.44510 | -3.59459 | -3.14949 | 0.55049 | 0.00914 |

## Spot delta gap

| Barrier | Vanilla gap | Knock-out contribution | Net barrier gap | Max barrier grid move | Max barrier boundary move |
| --- | ---: | ---: | ---: | ---: | ---: |
| 85% | +0.30883 | -0.01943 | +0.28941 | 0.00076 | 0.00258 |
| 90% | +0.30883 | -0.06661 | +0.24222 | 0.00066 | 0.00077 |
| 95% | +0.30883 | -0.19705 | +0.11179 | 0.00103 | 0.00009 |

The knock-out deduction is the vanilla value minus the down-and-out value for each model. For delta it is the derivative of that deduction and may have either sign. The net barrier gap equals the vanilla gap plus the local model's deduction minus the Heston deduction. Positive gaps mean Heston is higher.

Largest difference between the repeated Heston calibration prices and saved calibration prices: 0 SPX points. The Heston vanilla price and delta moved 4.31024e-07 and 2.90701e-11 on Fourier refinement. The local-volatility vanilla price and delta moved 0.00239164 and 2.19908e-07 on widening the numerical domain.

Deltas keep the calibrated models, reference forward and contract terms fixed. Numerical moves are diagnostics. This single-snapshot comparison concerns hypothetical contracts and does not establish their traded prices or real hedge P&L.
