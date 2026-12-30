"""Cover every compatible marginal parameter of F by exact basis intervals."""
import json
from fractions import Fraction as Q
from data_paths import EXAMPLES, RESULTS

from critical_agent_tool import load_market
from g02_search.discover_exponents import reduce_rows
from g02_search.dual_exponents import FiniteMarket, trace


def marginal(nu, t):
    return [v+s*t for v, s in zip(nu, (1, -2, 1, 0, 0, 0))]


def affine_bases(report, market, slope, domain):
    """Recover basis probabilities as intercept+slope*t and intersect positivity bounds."""
    lo, hi = domain
    tables = []
    for basis in report["bases"]:
        cols = basis["columns"]
        sub = [[row[j] for j in cols]+[v, dv]
               for row, v, dv in zip(market.a, market.b, slope)]
        reduced, pivots = reduce_rows(sub, len(cols))
        assert len(pivots) == len(cols)
        table = [(Q(0), Q(0))]*market.n
        for j, row in zip(cols, reduced):
            v, dv = row[-2:]
            table[j] = (v, dv)
            if dv > 0:
                lo = max(lo, -v/dv)
            elif dv < 0:
                hi = min(hi, -v/dv)
            else:
                assert v >= 0
        tables.append(table)
    return lo, hi, tables


def classify_at(market, t, tables, candidates):
    witnesses = [[v+t*dv for v, dv in table] for table in tables]
    for w in witnesses:
        assert min(w) >= 0
        assert all(sum(a*v for a, v in zip(row, w)) == b
                   for row, b in zip(market.a, market.b))
    critical = []
    for event in candidates:
        tight = event["tight"]
        w = witnesses[event["basis"]]
        assert all(v == 0 for j, v in enumerate(w) if j not in tight)
        face = market.face(tight, w)
        if face["critical"]:
            critical.append(event["equation"])
    return critical


def verify():
    x, mu, y, nu = load_market((EXAMPLES / "discovery_F.json"), False)
    base = FiniteMarket(x, mu, y, nu)
    other = FiniteMarket(x, mu, y, marginal(nu, Q(1, 100)))
    slope = [(v-u)*100 for v, u in zip(other.b, base.b)]
    domain = (Q(-3, 52), Q(3, 104))  # from nu_2 >= 0 and nu_1 >= 0
    todo = [domain]
    segments = []
    endpoints = {}
    while todo:
        left, right = todo.pop()
        sample = Q(0) if left < 0 < right else (left+right)/2
        report = trace(x, mu, y, marginal(nu, sample))
        if report["status"] != "certified":
            raise RuntimeError(f"Uncertified exponent coverage at {sample}: {report['reason']}")
        lo, hi, tables = affine_bases(report, base, slope, (left, right))
        assert lo <= sample <= hi and lo < hi
        mid = (lo+hi)/2
        results = {}
        for t in (lo, mid, hi):
            market = FiniteMarket(x, mu, y, marginal(nu, t))
            results[t] = classify_at(market, t, tables, report["candidate_points"])
        # Inside (lo,hi) the zero pattern of each affine witness is constant.
        # Thus its feasible directions on each fixed dual tight set are constant.
        for t in (lo, hi):
            if t in endpoints:
                assert endpoints[t] == results[t]
            endpoints[t] = results[t]
        segments.append((lo, hi, sample, results[mid]))
        if left < lo:
            todo.append((left, lo))
        if hi < right:
            todo.append((hi, right))

    segments.sort()
    assert segments[0][0] == domain[0] and segments[-1][1] == domain[1]
    assert all(b[0] == a[1] for a, b in zip(segments, segments[1:]))
    baseline = json.loads((RESULTS / "g02_search" / "trace_F_result.json").read_text(encoding="utf-8"))
    eq = baseline["candidate_points"][0]["equation"]
    threshold = Q(17, 2340)
    for lo, hi, sample, roots in segments:
        assert roots == ([eq] if (lo+hi)/2 < threshold else [])
        print(f"({lo}, {hi}): {len(roots)} critical; certificate seed {sample}")
    assert threshold in endpoints
    for t, roots in sorted(endpoints.items()):
        assert roots == ([eq] if domain[0] < t < threshold else [])
        print(f"t={t}: {len(roots)} critical")


if __name__ == "__main__":
    verify()
