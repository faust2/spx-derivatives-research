# Project 3 — Short-time local-volatility calibration

Snapshot 2026-11-16. 28 contracts across 4 expiries. The first fitted expiry is 32 calendar days from the snapshot.
Forward calibration RMSE against the first fitted slice: 0.4679 SPX points. Largest forward-grid refinement change: 0.0372 points.

| Days to expiry | Original RMSE | Calibrated RMSE | Max calibrated grid move | Calibrated inside spread |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 15.1531 | 0.4929 | 0.0326 | 6/7 |
| 60 | 14.0618 | 1.9915 | 0.0275 | 4/7 |
| 95 | 14.1744 | 3.9828 | 0.0354 | 3/7 |
| 186 | 22.2845 | 14.5624 | 0.0998 | 0/7 |
| All | 16.7695 | 7.6180 | 0.0998 | 13/28 |

RMSE and grid changes are in SPX index points. RMSE here is against the input spline. Bid–ask coverage uses the original market quotes.

Before the first expiry the model uses a time-independent local volatility in forward-normalised coordinates. Nine log-volatility nodes are fitted to the first spline slice with a penalty on second differences. The normalised forward call PDE starts at intrinsic value. After the first expiry the original Dupire dynamics are used. The early-time volatility is held flat in the wings and the time join may have a jump.

Original Dupire grid interventions: 1 filled and 29 clipped nodes. The first expiry supplies calibration targets. Repricing at later expiries tests how well that initial fit carries through the original dynamics. This check does not validate a barrier price.
