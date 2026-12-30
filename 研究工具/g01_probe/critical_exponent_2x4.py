"""Cross-check the analytic optimizer classification on (1, 2) by full LPs."""
import numpy as np
from scipy.optimize import brentq

from critical_agent_tool import solve_lp


def direction_value(p):
    return 9 - 4 * 2**p - 3**p + 4**p


def solve_full_lp(p, terminal):
    return solve_lp([1, 2], [0.5, 0.5], [0, 1, 2, 5], terminal, p)


if __name__ == "__main__":
    markets = {"A": [0.20, 0.55, 0.10, 0.15], "B": [0.30, 0.20, 0.40, 0.10]}
    root = brentq(direction_value, 1.76, 1.78)
    print(f"p* = {root:.12f}")
    for name, terminal in markets.items():
        probes = (1.001, 1.25, 1.76, 1.768, 1.77, 1.78, 1.9, 1.999)
        for p in probes:
            first_row = solve_full_lp(p, terminal)[0]
            if name == "B":
                expected = [0.25, 0, 0.25, 0]
            elif p < root:
                expected = [0.2, 0.175, 0.1, 0.025]
            else:
                expected = [0.1, 0.3, 0.1, 0]
            np.testing.assert_allclose(first_row, expected, atol=1e-9, rtol=0)
            print(name, p, first_row.round(6).tolist())

        # At the approximate root the LP may return any optimal vertex.
        # Check both predicted A endpoints directly against the LP optimum.
        terminal_array = np.asarray(terminal)
        payoff = abs(np.array([[1], [2]]) - np.array([0, 1, 2, 5]))**root
        optimum = np.sum(solve_full_lp(root, terminal) * payoff)
        witnesses = ([[0.2, 0.175, 0.1, 0.025], [0.1, 0.3, 0.1, 0]]
                     if name == "A" else [[0.25, 0, 0.25, 0]])
        for first in witnesses:
            model = np.vstack([first, terminal_array - first])
            assert np.min(model) >= -1e-12
            np.testing.assert_allclose(model.sum(axis=1), [0.5, 0.5])
            np.testing.assert_allclose(model @ [0, 1, 2, 5], [0.5, 1.0])
            np.testing.assert_allclose(np.sum(model * payoff), optimum, atol=1e-10, rtol=0)
        print(f"{name}: {len(witnesses)} root witness(es) verified")
