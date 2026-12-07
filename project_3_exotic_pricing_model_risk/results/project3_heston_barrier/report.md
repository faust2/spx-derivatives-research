# Project 3 — Heston barrier solver benchmark

Benchmark: PASS.
Hypothetical European down-and-out call. Strike 100, lower barrier 85, maturity 0.5 years, zero rebate, rate 4%, dividend yield 1.5%.
Stochastic parameters: initial and long-run variance 0.04, mean reversion 1.5, volatility of variance shocks 0.35, correlation −0.65.

| Check | Max price difference | Max delta difference |
| --- | ---: | ---: |
| Constant variance vs exact barrier reference | 0.000161713 | 2.09586e-05 |
| Small nonzero variance noise vs exact constant-volatility reference | 0.00126987 | 0.000353862 |
| Stochastic coarse to middle grid | 0.03445 | 0.00637536 |
| Stochastic middle to fine grid | 0.00696765 | 0.000972322 |
| Stochastic wider spot and variance boundaries | 0.000259145 | 5.14404e-05 |

Barrier price between zero and vanilla price: PASS.
Price decreases when the lower barrier rises: PASS.

Differences are maxima across spots 86, 95, 100 and 110. The benchmarks require price and delta errors below 0.005 and 0.002 in the constant-variance cases. The last stochastic refinement and wider-domain comparison must remain below 0.015 price points and 0.005 in delta.

The upper variance boundary uses a frozen-variance price. The wider-domain check changes both spot and variance cutoffs and also changes grid spacing. The stochastic checks measure numerical stability for this contract and parameter set, without an independent exact stochastic barrier reference.
