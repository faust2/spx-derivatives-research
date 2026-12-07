# SPX options pricing and hedging

The project asks whether Heston improves out-of-sample hedging after costs.
This first milestone implements the Black–Scholes hedge and cash ledger in
Python 3. It uses the standard library and runs offline.

## Run the example

From this directory:

```sh
python3 backtest.py examples/synthetic_quotes.csv --output ledger.csv \
  --expiry 2025-05-16 --strike 5500 --right call --volatility 0.20 \
  --rate 0.04 --dividend-yield 0.015 --multiplier 100
```

The bundled quotes are synthetic. The output contains simulated fills, trade
sizes, costs relative to the SPY midpoint, financing, dividends, cash and
portfolio value in USD. The final row closes both positions, so its cash
balance is the simulated P&L.

## Preparing a historical input

Supply one SPX option contract and one row per observation date. Use raw SPY
quotes, the observed SPX index level and the option bid and ask at a common
snapshot. Align them upstream and use the same snapshot time each session.
Supply the actual SPY cash dividend per share on ex-dividend dates and zero on
other dates. Include every session in the holding period so the dividend
accounting can use the prior position. Confirm the contract multiplier and use
an exit date strictly before expiry. The CLI accepts decimal annual rates and
volatility and uses ACT/365 calendar time.

The simulation buys the option at the ask on the first date, hedges at each
snapshot, and sells the option at the bid on the final date. SPY buys fill at
the ask and sells at the bid. The hedge assumes equal instantaneous percentage
moves in SPX and SPY, fractional shares and full fills at the displayed price.
The same snapshot sets the hedge and supplies its simulated fill. Cash accrues
at a single constant rate and the ledger books dividend entitlements on the
ex-date. Borrow fees, explicit commissions, latency and market impact are
outside this milestone. Pass a volatility available at entry and keep it fixed
for this baseline. There is no calibration or expiry-settlement routine yet.

## Next milestones

Validate quote alignment and reconcile one contract against real snapshots.
Then add rolling calibration and a semi-analytical Heston pricer so both models
can use the same ledger. Benchmark the later Heston PDE solver against the
semi-analytical prices and deltas. Compare the hedges on a later holdout period.

See [RESEARCH.md](RESEARCH.md) for the research directions to revisit.

## Run the historical pilot workflow

The example below uses the same synthetic prices as the original demo, split
into the separate input tables expected for a historical run. From the project
folder in PowerShell, paste this command as one line:

```powershell
python .\historical_pilot.py --sessions .\examples\pilot\sessions.csv --options .\examples\pilot\options.csv --index .\examples\pilot\index.csv --spy .\examples\pilot\spy.csv --output-dir .\pilot_demo --root SPX --expiry 2025-05-16 --strike 5500 --right call --volatility 0.20 --rate 0.04 --dividend-yield 0.015 --multiplier 100 --data-kind synthetic
```

Expected result is four matched snapshots and closing P&L of USD -778.91.
Use a fresh output directory name on each run. The script writes
`aligned_quotes.csv`, `ledger.csv`, and `reconciliation.json` there.
The JSON breaks closing cash into net option cash, SPY cash at midpoint
less the SPY spread cost, dividends, and financing. Net option cash already
uses the executable bid and ask. Amounts are in USD.

### Use historical data

Export these four normalised CSVs using the headers below. The scripts accept
local files. Vendor exports may require renaming or reshaping their columns.

| File | Required columns | Contents |
| --- | --- | --- |
| Sessions | `date,timestamp,spy_dividend` | One row per intended exchange session, in order. Supply dividends per share on ex-dates and an explicit zero for other sessions. |
| Options | `timestamp,root,expiry,strike,right,bid,ask` | SPX-series quotes in index points. The script selects the root, expiry, strike and call or put. Use the exact product root and verify its multiplier. |
| Index | `timestamp,level` | SPX index levels in index points at the designated snapshots. |
| SPY | `timestamp,bid,ask` | Raw contemporaneous SPY quotes in USD per share. |

Choose a short run of consecutive trading sessions before expiry, including any
ex-dividend sessions. Check the schedule against the exchange calendar and
confirm the source timestamp convention before assigning offsets. Dates use
`YYYY-MM-DD` and timestamps include a UTC offset, for example
`2025-04-01T15:45:00-04:00`. Quotes must match the schedule by exact UTC instant.
Missing inputs or duplicate timestamps for a selected feed cause an error.
The script relies on your session schedule for calendar completeness.

Use the command above with your four file paths, the historical contract
settings, a fixed volatility available at entry, and `--data-kind historical`.
The data label records your input choice and does not authenticate the source.
The reconciliation checks trade increments against delta-based target holdings,
fills against quotes, daily cash movements, and the closing P&L decomposition.
For a manual check, choose a middle ledger row and verify that the share trade
equals the change in holdings and that the cash balance equals prior cash with
financing, plus dividends and option cash, less trade size times fill price.

## Full Black–Scholes and Heston comparison

Run these three PowerShell commands from the extracted project folder, using
Python 3.10 or later. The original pilot still runs with the standard library.

```powershell
python -m pip install -r requirements.txt
python .\synthetic_demo.py .\comparison_inputs
python .\compare_models.py --sessions .\comparison_inputs\sessions.csv --options .\comparison_inputs\options.csv --index .\comparison_inputs\index.csv --spy .\comparison_inputs\spy.csv --episodes .\comparison_inputs\episodes.csv --output-dir .\comparison_results --rate 0.04 --dividend-yield 0.015 --multiplier 100 --holdout-start 2025-04-04 --data-kind synthetic --pde-episode example_1
```

Use fresh folder names when rerunning. Open `comparison_results/report.md`
for the readable report. The other files contain fitted parameters and pricing
errors by date, trade and cash ledgers, episode-level P&L and its attribution,
paired model differences, summary metrics and PDE convergence results.
`--pde-episode` is optional and reruns one named episode with PDE deltas.
The fixed PDE grid benchmark runs with or without that option.

### Historical data

Use the same four CSV schemas as the pilot, with a full SPX option panel in
`options.csv` at every session. Add an `episodes.csv` with these columns:

```text
episode,entry,exit,root,expiry,strike,right
```

An episode starts and ends on specified dates in the session schedule. Choose
its contract and entry rule without using subsequent quote or P&L information.
The manifest is explicit so the choice can be audited. Include a development
period before `--holdout-start` and put the hedge episodes on or after that
date. Exit before expiry; each held contract must remain within the model's
14–365 calendar-day window. Quote availability at exit is enforced. Record
exclusions if the original planned data are incomplete. Use a new output
folder and `--data-kind historical` when running real input data.

For Cboe Option EOD Summary extracts with 15:45 underlying bid and ask fields
for SPX and SPY, pass the daily CSVs and your session schedule to the converter.
Example for one CSV:

```powershell
python .\normalize_cboe.py --sessions .\sessions.csv --output-dir .\normalized .\cboe_daily.csv
```

The converter produces `options.csv`, `index.csv` and `spy.csv`. It uses
the midpoint of the published SPX bid and ask as the pricing spot proxy.
Supply the 15:45 New York UTC offset for each scheduled session. The converter
was exercised on Cboe's public 25 August 2023 sample; it is a representative
single-date extract. With only one date you can use `calibrate_snapshots.py`
to test calibration independently. See its `--help` for the arguments.
[Source: Cboe DataShop Option EOD Summary](https://datashop.cboe.com/option-eod-summary).

### Model and experiment choices

- The daily comparison fits a single flat Black–Scholes volatility and five
  bounded Heston parameters by minimising squared midpoint errors scaled by
  the larger of half the bid–ask spread and 0.50 index points. Both use the
  same eligible 14–365 day options, strike/spot ratios from 0.80 to 1.20 and
  positive, non-crossed quotes with spreads no wider than 40% of the midpoint.
  Heston starts from fixed parameters and may also start from the prior
  session's fit. The best converged fit wins. The output reports in-sample
  daily pricing fit even on hedge evaluation dates.
- The semi-analytical Heston pricer uses Fourier quadrature of the
  risk-neutral characteristic function and differentiates it for spot delta.
  Refinement checks compare two quadrature settings. The separate numerical
  PDE uses a log-spot/variance grid, sparse Crank–Nicolson with initial
  implicit damping, the degenerate variance equation at zero and a
  semi-analytical Dirichlet value at the upper variance boundary. The latter
  is part of the benchmark design. Grid errors are measured against the
  semi-analytical values for two specified contracts.
  [Heston (1993)](https://doi.org/10.1093/rfs/6.2.327).
- Every episode uses the same option fills for both models. The base
  simulation rebalances daily at the contemporaneous SPY bid or ask.
  Sensitivities double the SPY spread or rebalance every other session.
  The ledger uses fractional shares, one constant financing rate, simple
  SPY dividend accounting and no borrow fees, latency or market impact.
  Rates and option dividend yield are fixed inputs to a run. Time to expiry
  is measured using ACT/365 and calendar dates, without intraday settlement
  adjustments.
- Hedge RMS P&L measures deviation from zero and includes financing and
  trading costs. Tail and dispersion statistics are descriptive. Overlapping
  episodes can be dependent. The synthetic fixture is deliberately generated
  with Heston and serves as a software demonstration. An empirical conclusion
  needs a matched, longer historical holdout.

See [the real snapshot calibration check](examples/CBOE_SNAPSHOT_CHECK.md)
for the sample provenance, commands and fitted pricing errors. Run the numerical
regression checks with `python -m unittest discover -s tests`.

## Project 1 acceptance checks

The verifier runs the existing pricing and hedge code, then audits the output.
It checks the numerical tests, timestamp coverage, hedge deltas against the
saved daily fits, share movements, bid/ask fills, cash accounting, the paired
P&L report, and the agreed spread and rebalancing scenarios. It also verifies
the fixed PDE benchmark errors. The comparison includes one specified PDE
hedge rerun. Its difference from the Fourier hedge is reported as a
diagnostic. A Heston win is unnecessary for acceptance.

From the project folder, use a new output directory:

```powershell
python -m pip install -r requirements.txt
python .\verify_project1.py --demo --output-dir .\project1_demo_check
```

Open `project1_demo_check\acceptance.md`. A successful fixture run prints
`DEMO PASS` and exits with status 2 because historical acceptance is open.

For the acceptance run, prepare the five normalised historical CSVs described
above and a study plan JSON. Use the keys in
`examples/acceptance_demo_plan.json` as a template. Before examining holdout
P&L, set a holdout start and justify the minimum coverage for your actual
study. The minimum accepted settings are three distinct covered holdout
sessions and two episodes; those are structural checks, not a claim that
such a small sample supports generalisation. Choose a PDE episode from the
manifest, and record the source, coverage rationale and episode selection
rule. Verify that the supplied dates cover the intended exchange sessions.

```powershell
python .\verify_project1.py --data-dir .\historical_inputs --plan .\historical_plan.json --output-dir .\project1_final_check
```

Read `acceptance.md` for the decision and `comparison\report.md` for the full
pricing and hedging results. `acceptance.json` records the checks and input
fingerprints, and the logs preserve the commands. A historical `PASS` returns
0, a failed check returns 1, and missing evidence returns 2. Market data
provenance and preselection are researcher attestations. The software can
check the files, not their provenance or what the researcher knew when
selecting the episodes.
