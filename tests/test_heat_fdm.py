"""Check the FDM solver against the exact separation-of-variables solution
from notebook 05, section 5.1: L = pi, alpha = 1,
u(x, 0) = 3 sin(x) + 5 sin(2x)  ->  u(x, t) = 3 e^(-t) sin(x) + 5 e^(-4t) sin(2x).
"""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from heat_fdm import solve_heat_ftcs  # noqa: E402

L = np.pi
ALPHA = 1.0
T_END = 0.5


def exact(x, t):
    return 3 * np.exp(-t) * np.sin(x) + 5 * np.exp(-4 * t) * np.sin(2 * x)


def max_error(nx):
    x0 = np.linspace(0.0, L, nx)
    x, u = solve_heat_ftcs(exact(x0, 0.0), ALPHA, L, T_END)
    return np.max(np.abs(u - exact(x, T_END)))


def test_matches_exact_solution():
    # Peak amplitude is about 6, so 2e-3 is a relative error below 0.05 %.
    assert max_error(81) < 2e-3


def test_second_order_convergence():
    # Halving dx (and dt with it, via the stability limit) should cut the
    # error by about 4 for this second-order scheme.
    ratio = max_error(41) / max_error(81)
    assert 3.5 < ratio < 4.5


def test_boundaries_stay_at_zero():
    x0 = np.linspace(0.0, L, 41)
    _, u = solve_heat_ftcs(exact(x0, 0.0) + 1.0, ALPHA, L, T_END)
    assert u[0] == 0.0 and u[-1] == 0.0


def test_rejects_unstable_time_step():
    with pytest.raises(ValueError):
        solve_heat_ftcs(np.zeros(11), ALPHA, L, T_END, safety=1.5)
