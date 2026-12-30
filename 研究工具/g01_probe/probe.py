"""Numerical LP probe and exact 2x4 family test."""
from fractions import Fraction as F

import numpy as np
from scipy.optimize import linprog


def solve_lp(x, mu, y, nu, p):
    x, mu, y, nu = (np.asarray(v, dtype=float) for v in (x, mu, y, nu))
    payoff = abs(x[:, None] - y)**float(p)
    row_mass = np.kron(np.eye(len(x)), np.ones(len(y)))
    row_moment = np.kron(np.eye(len(x)), y)
    col_mass = np.tile(np.eye(len(y)), (1, len(x)))
    matrix = np.vstack([row_mass, row_moment, col_mass])
    rhs = np.r_[mu, mu*x, nu]
    result = linprog(-payoff.ravel(), A_eq=matrix, b_eq=rhs, method="highs")
    if not result.success:
        raise RuntimeError(result.message)
    np.testing.assert_allclose(matrix @ result.x, rhs, atol=1e-9, rtol=1e-9)
    return result.x.reshape(payoff.shape)


def probe(x, mu, y, nu, interval):
    witnesses = [solve_lp(x, mu, y, nu, p) for p in interval]
    same = np.allclose(*witnesses, rtol=0, atol=1e-8)
    return dict(status="numerical_probe", exponents=list(map(float, interval)),
                models=[w.tolist() for w in witnesses], same_returned_model=bool(same),
                next_action="certify",
                next_reason=("Check whether the candidate is inactive despite equal sampled models."
                             if same else "Check whether the change is a genuine critical point."))


def certify(x, mu, y, nu, interval):
    # The L,U theorem holds for every compatible nu on this support.
    if x != [1, 2] or mu != [F(1, 2)]*2 or y != [0, 1, 2, 5]:
        return dict(status="proof_needed", reason="The available L,U theorem has different hypotheses.")
    if interval[0] > F(176, 100) or interval[1] < F(178, 100):
        return dict(status="proof_needed",
                    reason="The requested interval does not cover the known 1.76 to 1.78 root bracket.")
    lower = max(F(0), (F(1, 2)-2*nu[2]-nu[1])/5)
    upper = min(nu[3], (nu[0]-nu[2])/4, (F(1, 2)-2*nu[2])/5)
    return dict(status="certified_by_family_theorem", lower=str(lower), upper=str(upper),
                critical=lower < upper, scope="Only the unique interior root of G",
                G="9 - 4*2^p - 3^p + 4^p", theorem="critical iff lower < upper",
                requested_interval=list(map(str, interval)))
