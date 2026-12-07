# Project 3 — Sequential vanilla calibration

Snapshot 2026-11-16. 21 vanilla checks through day 95. Rate 4.00%, common fitted dividend yield 0.122%.

| Expiry days | Forward fit RMSE | Max forward grid move | Backward RMSE vs input | Backward RMSE vs market | Max backward grid move | Inside spread |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 0.4649 | 0.0234 | 0.4837 | 0.1586 | 0.0325 | 6/7 |
| 60 | 0.0685 | 0.0168 | 0.1345 | 0.1518 | 0.0157 | 7/7 |
| 95 | 0.0644 | 0.0133 | 0.2694 | 0.1130 | 0.0198 | 7/7 |

Errors and grid moves are in SPX index points. Forward fitting uses all eligible quotes at each calibration expiry and carries the preceding model call curve into each new interval. Backward repricing uses up to seven contracts per expiry. These are independent solver checks of fitted maturities.

Each interval has nine fitted log-volatility nodes and a second-difference smoothness penalty. Volatility is flattened outside the fitted strike knots and may jump in time between intervals. The exported model is defined only through day 95. This stage does not report a revised barrier comparison.
