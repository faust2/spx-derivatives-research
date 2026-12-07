# Cboe sample calibration check

The public Cboe Option EOD Summary ZIP contains a representative sample
for 25 August 2023. We used the `cgi_or_historical` CSV in that ZIP.
The 15:45 New York snapshot supplied the SPX options and contemporaneous
underlying quotes for SPX and SPY. The sample covers one trading session.
[Cboe DataShop](https://datashop.cboe.com/option-eod-summary).

The calibration used illustrative constant annual inputs of 5% for the
interest rate and 1.5% for the index dividend yield. The 11,033 quotes
below are the eligible rows in the sample after applying the project's
filters.

| Model | Midpoint RMSE, index points | Prices inside spread |
| --- | ---: | ---: |
| Black–Scholes | 22.6580 | 6.25% |
| Heston | 8.4146 | 14.46% |

These figures describe same-snapshot fit under the stated inputs. A hedge
P&L comparison needs multiple matched sessions. The vendor CSV is available
from the product page.

To reproduce, create a local `sessions.csv` with:

```csv
date,timestamp,spy_dividend
2023-08-25,2023-08-25T15:45:00-04:00,0
```

The dividend field is unused in calibration. Extract the sample ZIP and
replace the example path below with the historical-format CSV path.

```powershell
python .\normalize_cboe.py --sessions .\sessions.csv --output-dir .\sample_normalized .\UnderlyingOptionsEODCalcs_2023-08-25_cgi_or_historical.csv
python .\calibrate_snapshots.py --sessions .\sessions.csv --options .\sample_normalized\options.csv --index .\sample_normalized\index.csv --output .\sample_calibration.csv --rate 0.05 --dividend-yield 0.015
```
