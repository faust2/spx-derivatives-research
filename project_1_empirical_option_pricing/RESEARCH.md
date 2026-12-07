# Research extensions to revisit

- **Short-maturity asymptotics.** Benchmark published Heston expansions against
  semi-analytical prices and deltas across maturity and moneyness.
  [Forde, Jacquier and Lee](https://doi.org/10.1137/110830241).
- **Discrete hedging asymptotics.** Vary hedge interval and time to expiry
  independently. Compare discretisation error, residual variance risk and costs.
  [Toft](https://www.cambridge.org/core/journals/journal-of-financial-and-quantitative-analysis/article/abs/on-the-mean-variance-tradeoff-in-option-replication-with-transactions-costs/2985DAF3690B5E507F293131D2251775).
- **Limit order book.** Study when spread-only fills cease to be a good
  approximation as hedge size grows relative to SPY depth or execution is
  delayed. Compare spread-only fills with a model of the best bid and ask
  queues and then a multi-level book. Assess execution costs, tail losses and
  whether model rankings change. Use event-level depth data for empirical
  validation. [Cont and de Larrard](https://doi.org/10.1137/110856605).

The order-book question is the first research extension to revisit. A more
ambitious related direction is deriving volatility dynamics from order flow
under scaling. This raises a separate question about how to justify a
risk-neutral pricing model.
[Jaisson and Rosenbaum](https://arxiv.org/abs/1504.03100).
