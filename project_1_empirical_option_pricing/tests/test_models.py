"""Regression checks for the pricing and hedging calculations."""

# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[2]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))


from math import exp
import unittest

from project_1_empirical_option_pricing.heston_pde import benchmark
from shared.pricing import black_scholes, heston


class ModelTests(unittest.TestCase):
    spot, strike, years, rate, yield_rate = 100, 105, .5, .04, .015
    parameters = (.04, 1.5, .04, .35, -.65)

    def price(self, spot, put=False, parameters=None):
        return heston(spot, self.strike, self.years, put, self.rate, self.yield_rate,
                      parameters or self.parameters, nodes=384, cutoff=400)

    def test_heston_put_call_parity(self):
        call, call_delta = self.price(self.spot)
        put, put_delta = self.price(self.spot, put=True)
        discount = exp(-self.yield_rate * self.years)
        self.assertAlmostEqual(call - put, self.spot * discount
                               - self.strike * exp(-self.rate * self.years), places=10)
        self.assertAlmostEqual(call_delta - put_delta, discount, places=10)

    def test_heston_delta_matches_spot_bump(self):
        _, delta = self.price(self.spot)
        bump = .001
        up, _ = self.price(self.spot + bump)
        down, _ = self.price(self.spot - bump)
        self.assertAlmostEqual(delta, (up - down) / (2 * bump), places=7)

    def test_heston_approaches_black_scholes_at_small_vol_of_variance(self):
        actual = self.price(self.spot, parameters=(.04, 1.5, .04, .00001, -.65))
        expected = black_scholes(self.spot, self.strike, self.years, False,
                                 self.rate, self.yield_rate, .2)
        self.assertAlmostEqual(actual[0], expected[0], delta=2e-5)
        self.assertAlmostEqual(actual[1], expected[1], delta=3e-6)

    def test_pde_refinement(self):
        rows = benchmark()
        for right in ("call", "put"):
            levels = [row for row in rows if row["right"] == right]
            for field in ("price_error", "delta_error"):
                errors = [row[field] for row in levels]
                self.assertTrue(errors[0] > errors[1] > errors[2], errors)
            self.assertLess(levels[-1]["price_error"], 0.01)
            self.assertLess(levels[-1]["delta_error"], 0.003)
