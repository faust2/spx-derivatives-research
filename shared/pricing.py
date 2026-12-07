"""Vectorised European option prices and spot deltas."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


from functools import lru_cache

import numpy as np
from scipy.special import ndtr, roots_legendre


def black_scholes(spot, strike, years, put, rate, yield_rate, volatility):
    root_time = volatility * np.sqrt(years)
    d1 = (np.log(spot / strike) + (rate - yield_rate) * years) / root_time + root_time / 2
    d2 = d1 - root_time
    discount_spot = np.exp(-yield_rate * years)
    discounted_strike = strike * np.exp(-rate * years)
    price = spot * discount_spot * ndtr(d1) - discounted_strike * ndtr(d2)
    delta = discount_spot * ndtr(d1)
    return (price + put * (discounted_strike - spot * discount_spot),
            delta - put * discount_spot)


@lru_cache
def quadrature(nodes, cutoff):
    points, weights = roots_legendre(nodes)
    return (points + 1) * cutoff / 2, weights * cutoff / 2


def heston(spot, strike, years, put, rate, yield_rate, parameters, *, nodes=192, cutoff=200):
    inputs = np.broadcast_arrays(spot, strike, years, put)
    if inputs[0].size <= 512:
        return _heston(*inputs, rate, yield_rate, parameters, nodes=nodes, cutoff=cutoff)
    flattened = [value.ravel() for value in inputs]
    prices, deltas = [], []
    for start in range(0, inputs[0].size, 512):
        chunk = [value[start:start+512] for value in flattened]
        price, delta = _heston(*chunk, rate, yield_rate, parameters, nodes=nodes, cutoff=cutoff)
        prices.append(price)
        deltas.append(delta)
    return (np.concatenate(prices).reshape(inputs[0].shape),
            np.concatenate(deltas).reshape(inputs[0].shape))


def _heston(spot, strike, years, put, rate, yield_rate, parameters, *, nodes=192, cutoff=200):
    """Lewis inversion of the log-forward return characteristic function.

    Parameter order is initial variance, mean reversion, long-run variance,
    volatility of variance shocks, and spot/variance correlation.
    """
    strike, years, put = np.broadcast_arrays(strike, years, put)
    v0, kappa, theta, xi, rho = parameters
    u, weights = quadrature(nodes, cutoff)
    z = u - 0.5j
    tau = years[..., None]
    b = kappa - rho * xi * 1j * z
    d = np.sqrt(b**2 + xi**2 * (z**2 + 1j * z))
    g = (b - d) / (b + d)
    decay_minus_one = np.expm1(-d * tau)
    decay = decay_minus_one + 1
    c = kappa * theta / xi**2 * (
        (b - d) * tau - 2 * np.log1p(-g * decay_minus_one / (1 - g)))
    variance_term = -(b - d) / xi**2 * decay_minus_one / (1 - g * decay)
    log_forward_moneyness = np.log(spot / strike) + (rate - yield_rate) * years
    integrand = np.exp(c + v0 * variance_term + 1j * u * log_forward_moneyness[..., None])
    integrand *= weights / (u**2 + 0.25)
    prefactor = np.sqrt(spot * strike) * np.exp(-(rate + yield_rate) * years / 2) / np.pi
    discount_spot = np.exp(-yield_rate * years)
    discounted_strike = strike * np.exp(-rate * years)
    price = spot * discount_spot - prefactor * np.sum(integrand.real, axis=-1)
    delta = discount_spot - prefactor / spot * np.sum(
        (integrand * (0.5 + 1j * u)).real, axis=-1)
    return (price + put * (discounted_strike - spot * discount_spot),
            delta - put * discount_spot)
