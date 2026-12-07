# ThetaData year-long pricing comparison

Completed 250 of 251 listed sessions.

Each session is calibrated independently using that day's eligible quotes. These are same-day pricing fits from end-of-day reports. The study assumes a constant annual rate of 4% and dividend yield of 1.5%. No historical hedge is simulated.

First and last successful sessions: 2025-12-04 to 2026-12-03.
Heston had lower RMSE on 250 of 250 completed sessions.

| Model | Mean daily RMSE | Median daily RMSE | Mean inside-spread fraction |
| --- | ---: | ---: | ---: |
| Black–Scholes | 56.06 | 54.90 | 3.64% |
| Heston | 19.44 | 18.64 | 12.90% |

Coverage is incomplete. See session_status.csv for dates without results.

RMSE is in index points. Each completed day carries equal weight.
