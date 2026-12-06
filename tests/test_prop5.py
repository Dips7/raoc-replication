"""Proposition 5 (docs/theory.md section 5): whole-line excursion of lag-d ACI after a persistent shock."""
import itertools
import math

import pytest


def excursion(d, g, a_star, a0, tau=200, T=4000):
    alpha = {1: a0}
    M = {}
    for s in range(1, T):
        al = alpha[s]
        M[s] = 0 if s < tau else (1 if al > 0 else 0)          # shock: every non-whole-line interval misses
        alpha[s + 1] = al + (g * (a_star - M[s - d]) if s - d >= 1 else 0.0)
    s = tau
    while alpha[s] > 0:
        s += 1
    start = s
    while alpha[s] <= 0:
        s += 1
    return s - start, min(alpha[t] for t in range(start, s + 1))


CONFIGS = [c for c in itertools.product([1, 2, 4, 8, 12], [0.005, 0.02, 0.05, 0.2], [0.05, 0.1, 0.2], [0.05, 0.1, 0.3])
           if c[3] + c[0] * c[1] * c[2] < 1]


@pytest.mark.parametrize("d,g,a_star,a0", CONFIGS)
def test_overshoot_and_excursion_bounds(d, g, a_star, a0):
    W, trough = excursion(d, g, a_star, a0)
    assert -g * (d + 1) - 1e-12 <= trough <= -g * (1 - a_star) * d + 1e-12
    assert math.ceil(d / a_star - 1e-9) <= W <= d + 2 + (d + 1) / a_star
