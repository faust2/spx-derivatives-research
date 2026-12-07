# Project 3 — Down-and-out call numerical benchmark

Benchmark: PASS.
Hypothetical European call, strike 100, continuous lower barrier 85, zero rebate, maturity 0.5 years, volatility 20%, rate 4%, dividend yield 1.5%.

| Spot intervals | Time intervals | Max price error | Max delta error |
| ---: | ---: | ---: | ---: |
| 160 | 80 | 0.00146418 | 0.000175284 |
| 320 | 160 | 0.000140546 | 1.93767e-05 |
| 640 | 320 | 0.000117112 | 1.38462e-05 |
| 1280 | 640 | 1.36914e-05 | 1.80059e-06 |

Widening the upper boundary from 400 to 600 changed prices by at most 3.10812e-05 points and deltas by 3.31108e-06. This comparison uses a slightly different spot spacing on the wider domain.

Errors are maxima over spots 86, 95, 100 and 110. Tolerances for the finest grid and upper-boundary sensitivity are 0.005 points in price and 0.001 in delta. The price at the barrier is zero. Delta at the barrier is not reported because the two-sided derivative is not defined.

References use the method of images for the absorbed log-price density. See [Howison, Barrier Options](https://people.maths.ox.ac.uk/howison/barriers.pdf).
