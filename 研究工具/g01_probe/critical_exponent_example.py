"""Search for a sign reversal, then check the resulting market independently by LP."""
from itertools import combinations
from math import isclose

import numpy as np
from scipy.optimize import brentq, linprog


def find_example():
    for c in range(3, 36):
        for b in range(1, c):
            y = np.array([0, b, c])
            direction = np.array([c-b, -c, b])
            for x, z in combinations(range(1, c), 2):
                diff = [direction @ (abs(x-y)**p - abs(z-y)**p) for p in (1.1, 1.9)]
                if diff[0] * diff[1] < -1e-7:
                    return x, z, b, c
    raise ValueError("No candidate")


if __name__ == "__main__":
    assert find_example() == (1, 2, 1, 5)
    g = lambda p: 9 - 4 * 2**p - 3**p + 4**p
    print("Interior root:", brentq(g, 1.1, 1.9))
    y = np.array([0, 1, 5])
    base = np.array([[4, 5, 1], [2, 5, 3]]) / 20
    direction = np.array([[4, -5, 1], [-4, 5, -1]]) / 20
    rows = [[1,1,1,0,0,0], [0,0,0,1,1,1], [0,1,5,0,0,0], [0,0,0,0,1,5]]
    rows.extend(np.tile(np.eye(3), (1, 2)).tolist())
    rhs = [0.5, 0.5, 0.5, 1, 0.3, 0.5, 0.2]
    for p in (1.1, 1.9):
        costs = abs(np.array([[1], [2]]) - y)**p
        res = linprog(-costs.ravel(), A_eq=rows, b_eq=rhs, method="highs")
        assert res.success
        t = 0.5 if g(p) > 0 else -1
        assert isclose(-res.fun, np.sum(costs * (base + t*direction)), abs_tol=1e-10)
        print(f"p={p}, maximizing t={t}, LP value={-res.fun:.10f}")
