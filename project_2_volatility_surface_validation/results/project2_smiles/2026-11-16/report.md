# SPX implied volatility pilot

Date: 2026-11-16. Discount rate: 4.00% constant. Maturity uses calendar days divided by 365.

Forward estimates use the median midpoint of the parity intervals from up to 12 nearest-spot call–put pairs, separately by expiry and root. The diagnostics show how many of those intervals contain the estimated forward. Zero coverage flags inconsistency in the input quotes or discount assumption.

The plotted points use puts below and calls at or above the forward. Only quotes with finite implied volatilities at bid, midpoint and ask are shown. The plots show individual expiry slices. Interpolation and static-arbitrage validation are later milestones.

Usable slices: 11. Plotted slices: 4.
quote filter: 3656
