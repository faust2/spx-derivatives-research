# Project 1 acceptance report

**DEMO PASS — historical acceptance is still open**

Input type: synthetic.

- PASS — Numerical regression tests: Pricing identities, spot delta and PDE refinement checks passed.
- PASS — Synthetic fixture: Bundled deterministic fixture generated.
- PASS — Input files and predeclared study plan: Required files and study settings are present.
- PASS — Input fingerprints: SHA-256 fingerprints recorded for the input CSVs.
- PASS — Full comparison run: Both models, both sensitivity scenarios and the selected PDE episode ran.
- PASS — Output reconciliation and benchmark audit: Ledgers, paired outcomes and numerical diagnostics passed.
- PASS — Study coverage: 3 episodes and 9 covered holdout sessions. Plan requires 3 episodes and 9 sessions.

## Sample result

3 paired episodes across 9 covered holdout sessions, 2025-04-04 to 2025-04-16.
Base-case RMS P&L: Black–Scholes USD 1,139.63. Heston USD 861.04.
Heston had lower RMS P&L in this sample.
This measures closeness to zero after simulated costs. See [the comparison report](comparison/report.md) for the sensitivities.

Historical provenance, exchange calendar coverage and the timing of episode selection rely on the supplied study documentation. The verifier checks the supplied files and execution assumptions. Synthetic data cannot close the project.
