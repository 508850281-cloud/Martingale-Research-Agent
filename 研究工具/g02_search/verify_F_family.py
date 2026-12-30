"""Reproduce the two exact basis-feasibility intervals for market F."""
import json
from fractions import Fraction as Q
from data_paths import EXAMPLES, RESULTS

from critical_agent_tool import load_market
from g02_search.discover_exponents import market_equalities, reduce_rows
from g02_search.dual_exponents import judge


def verify():
    x, mu, y, nu = load_market((EXAMPLES / "discovery_F.json"), False)
    trace = json.loads((RESULTS / "g02_search" / "trace_F_result.json").read_text(encoding="utf-8"))
    assert trace["status"] == "certified" and trace["critical_count"] == 1
    event, = trace["candidate_points"]
    direction = [1, -2, 1, 0, 0, 0]
    _, rows = market_equalities(x, mu, y, nu)
    # Row operations depend only on prices. A unit change gives the exact RHS slope.
    _, shifted = market_equalities(x, mu, y, [v+s for v, s in zip(nu, direction)])
    change = [b[-1]-a[-1] for a, b in zip(rows, shifted)]
    windows = []
    affine = []
    for basis in trace["bases"]:
        cols = basis["columns"]
        sub = [[row[j] for j in cols]+[row[-1], db] for row, db in zip(rows, change)]
        solved, pivots = reduce_rows(sub, len(cols))
        assert len(pivots) == len(cols)
        intercept = [row[-2] for row in solved]
        slope = [row[-1] for row in solved]
        assert intercept == [Q(basis["vertex"][j]) for j in cols]
        assert all(v >= 0 for v, s in zip(intercept, slope) if s == 0)
        low = max(-v/s for v, s in zip(intercept, slope) if s > 0)
        high = min(-v/s for v, s in zip(intercept, slope) if s < 0)
        windows.append((low, high))
        affine.append(dict(zip(cols, zip(intercept, slope))))
    lo, hi = max(a for a, _ in windows), min(b for _, b in windows)
    assert (lo, hi) == (Q(-1, 312), Q(17, 2340))
    # Each exclusive column is positive at lo and vanishes at hi.
    for a, b in ((affine[0], affine[1]), (affine[1], affine[0])):
        j, = a.keys()-b.keys()
        v, s = a[j]
        assert v+s*lo > 0 and v+s*hi == 0
    for t in (lo, Q(1, 200), hi):
        nu_t = [v+s*t for v, s in zip(nu, direction)]
        result = judge(x, mu, y, nu_t, list(map(Q, event["bracket"])), event["equation"])
        assert result["status"] == "certified" and result["critical"] == (t < hi)
        print(t, result["critical"], result["rank"], result["rank_with_amplitudes"])
    print("Basis intervals:", [[str(a), str(b)] for a, b in windows])


if __name__ == "__main__":
    verify()
