"""Certify persistence of the optimal-edge fold for arbitrarily many price states."""
import json
from fractions import Fraction as Q
from data_paths import EXAMPLES

from g03_optimality.column_face import lock_face
from critical_agent_tool import load_market
from g02_search.discover_exponents import bounds, geometry, product, sign
from g02_search.dual_exponents import payoff_terms, trace
from g04_bounds.verify_optimal_tangency import (add, hull, logarithm, neg, point, power, slabs,
                                     sub, verify as verify_fold)


def abs_interval(v):
    lo, hi = v
    return (0 if lo <= 0 <= hi else min(abs(lo), abs(hi)), max(abs(lo), abs(hi)))


def score_dp(x, z, p):
    def derivative(r):
        assert r[0] > 0
        return product(power(r, p), logarithm(r))
    t = product(z, point(Q(10, 17)))
    return add(derivative(abs_interval(sub(z, x))),
               neg(product(sub(point(1), t), derivative(x))),
               neg(product(t, derivative(sub(point("1.7"), x)))))


def uniform_orders(parameter):
    extra_x = Q(".2999"), Q(".3001")
    extra_y = Q(".1499"), Q(".1501")
    core_y = add(parameter, point(".1"))
    orders = []
    for low, z in ((extra_x, core_y), (extra_x, extra_y), (point(".1"), extra_y)):
        enclosure = hull([sub(score_dp(point("1.1"), z, p), score_dp(low, z, p))
                          for p in slabs((Q(1), Q(2)), 64)])
        assert enclosure[1] < 0
        orders.append(dict(lower_row=low, column=z, derivative=enclosure))
    return orders


def interior_points(lo, hi, n):
    return [lo+(hi-lo)*Q(j, n+1) for j in range(1, n+1)]


def market(m, k, b, coupled=False):
    x = [Q(".1"), *interior_points(Q(".2999"), Q(".3001"), m-2), Q("1.1")]
    y = [Q(0), *interior_points(Q(".1499"), Q(".1501"), k-3), Q(".1")+b, Q("1.7")]
    if coupled:
        assert (m, k) == (3, 4)
        mu = list(map(Q, (".49", ".001", ".509")))
        total = Q(".05")
    else:
        mu = [Q(1, m)]*m
        total = min(u*min(xi, y[-1]-xi)/y[-1] for u, xi in zip(mu, x))/2
    inner_mass = total/(k-2)
    last = (sum(u*xi for u, xi in zip(mu, x))-inner_mass*sum(y[1:-1]))/y[-1]
    return x, mu, y, [1-total-last, *([inner_mass]*(k-2)), last]


def enumerate_check(args):
    x, mu, y, nu = args
    cells, vertices, _ = geometry(*args)
    radii = [abs(x[i]-y[j]) for i, j in cells]
    results = []
    for p in map(Q, ("1.1", "1.325", "1.7")):
        winner = 0
        for j, plan in enumerate(vertices):
            diff = payoff_terms((r, a-b) for r, a, b in zip(radii, plan, vertices[winner]))
            if not diff:
                continue
            order = sign(bounds(diff, p, p))
            assert order in (-1, 1)
            if order == 1:
                winner = j
        plan = vertices[winner]
        assert plan[2*len(y)+1] == nu[1]
        core_row, = [i for i in range(len(x)) if plan[i*len(y)+2] == nu[2]]
        results.append(dict(p=p, core_row=core_row))
    return dict(vertices=len(vertices), winners=results)


def verify():
    fold = verify_fold()
    b = fold["parameter"]
    orders = uniform_orders(b)
    runs = []
    for m, k, coupled in ((3, 4, True), (5, 7, False), (8, 11, False)):
        for beta in b:
            args = market(m, k, beta, coupled)
            result = lock_face(*args)
            assert result["status"] == "certified" and result["face_dimension"] == 1
            assert result["candidate_rows"][k-2] == [0, m-1]
            assert all(result["candidate_rows"][j] == [m-1] for j in range(1, k-2))
            row = dict(shape=[m,k], b=beta, market=dict(zip(("x","mu","y","nu"),args)),
                       capacity_margins=result["capacity_margins"], edge=result["edge_equation"])
            if coupled:
                check = enumerate_check(args)
                assert [v["core_row"] for v in check["winners"]] == (
                    [0, 2, 0] if beta == b[0] else [0, 0, 0])
                row["enumeration"] = check
            runs.append(row)
    benchmarks = {}
    for key in "ABCDFG":
        args = load_market((EXAMPLES / f"discovery_{key}.json"), require_interval=False)
        out = lock_face(*args)
        independent = trace(*args)
        assert independent["status"] == "certified"
        count = sum(v["critical"] for v in independent["candidate_points"])
        if key == "D":
            assert count == 2
            if "critical_count" in out:
                assert out["critical_count"] == count
        else:
            assert out["status"] == "certified" and out["critical_count"] == count
        benchmarks[key] = dict(reference_count=count, result=out)
    return dict(parameter=b, orders=orders, runs=runs, benchmarks=benchmarks)


if __name__ == "__main__":
    print(json.dumps(verify(), default=str, indent=2))
