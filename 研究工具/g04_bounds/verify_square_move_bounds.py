"""Reproduce per-equation bounds and cross-check pre-existing market certificates."""
import json
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from data_paths import EXAMPLES, RESULTS

from critical_agent_tool import load_market
from g02_search.discover_exponents import bounds, canonical, discover, sign, square_move_bound
from g02_search.dual_exponents import FiniteMarket, trace


def polynomial_terms(roots):
    # Evaluate the polynomial in z=2^p. Its factorization is the test oracle.
    coeffs = [Q(1)]
    for root in roots:
        product = [Q(0)]*(len(coeffs)+1)
        for i, v in enumerate(coeffs):
            product[i] -= root*v
            product[i+1] += v
        coeffs = product
    return [(Q(2**i), c) for i, c in enumerate(coeffs) if c]


def check_factored_sums():
    count = 0
    for extra in combinations_with_replacement(map(Q, ("-1", "1", "2", "5/2", "3", "7/2", "4", "5")), 3):
        roots = (Q(4), *extra)  # the compulsory zero p=2
        terms = polynomial_terms(roots)
        cert = square_move_bound(terms)
        actual = sum(2 < r < 4 for r in roots)
        assert actual <= cert["upper"] <= cert["variations"] <= cert["old_upper"]
        count += 1
    tangent = square_move_bound(polynomial_terms((4, 3, 3)))
    assert tangent["upper"] == 2
    # Three separated copies of the verified L,U market, weighted 35:24:4.
    # The two selected vertices differ by (4-z)*(35-24*z+4*z^2)/756.
    two_crossings = [(Q(r), Q(c, 756)) for r, c in zip((1, 2, 4, 8), (140, -131, 40, -4))]
    assert canonical(two_crossings) == canonical(polynomial_terms((4, Q(5, 2), Q(7, 2))))
    assert square_move_bound(two_crossings)["upper"] == 2
    assert square_move_bound(polynomial_terms((3, 3))) is None
    return count


def compare_market(key):
    market = load_market((EXAMPLES / f"discovery_{key}.json"), False)
    old_trace = json.loads((RESULTS / "g02_search" / f"trace_{key}_result.json").read_text(encoding="utf-8-sig"))
    new_trace = trace(*market)
    assert new_trace["status"] == old_trace["status"] == "certified"
    assert new_trace["critical_count"] == old_trace["critical_count"]
    # Early trace files predate change and region-level active cells.
    # Require every saved field to match, allowing only these two additions.
    for field, extra in (("candidate_points", "change"), ("regions", "active")):
        assert len(new_trace[field]) == len(old_trace[field])
        for current, saved in zip(new_trace[field], old_trace[field]):
            expected = dict(saved)
            if extra not in expected and extra in current:
                expected[extra] = current[extra]
            assert current == expected, (key, field)
    for i, event in enumerate(new_trace["candidate_points"]):
        left, right = new_trace["regions"][i:i+2]
        for region in (left, right):
            assert set(region["active"]) <= set(region["tight"])
            assert set(region["active"]) <= set(event["active"])
        kind = ("switch" if left["active"] != right["active"] else
                "touch" if left["active"] != event["active"] else "stable")
        assert event["change"] == kind
        assert event["critical"] == (kind != "stable")
    # Try certifying stability from just one global LP at p=3/2.
    p = Q(3, 2)
    _, _, slacks = FiniteMarket(*market).propose_basis(p)
    assert all(sign(bounds(f, p, p)) == 1 for f in slacks if f)
    midpoint_bounds = [square_move_bound(f)["upper"] for f in sorted({canonical(s) for s in slacks if s})]
    summary = dict(midpoint_slack_bounds=midpoint_bounds,
                   one_basis_certifies_stability=all(b == 0 for b in midpoint_bounds),
                   verified_critical_count=new_trace["critical_count"])
    if key not in "ABCD":
        return summary
    old = json.loads((RESULTS / "g02_search" / f"discovery_{key}_result.json").read_text(encoding="utf-8-sig"))
    new = discover(*market)
    assert new["status"] == old["status"] == "certified"
    assert new["critical_points"] == old["critical_points"]
    assert len(new["comparisons"]) == len(old["comparisons"])
    checks = []
    for fresh, original in zip(new["comparisons"], old["comparisons"]):
        assert fresh["terms"] == original["terms"] and fresh["roots"] == original["roots"]
        terms = [(Q(r), Q(a)) for r, a in fresh["terms"]]
        cert = fresh["root_bound"]
        heights = [sum(a*max(r*r-Q(k), 0) for r, a in terms) for k in cert["knots"]]
        assert list(map(str, heights)) == cert["heights"]
        assert len(fresh["roots"]) <= cert["upper"] <= cert["variations"] <= cert["old_upper"]
        checks.append(dict(terms=fresh["terms"], **cert))
    summary.update(groups=checks, totals={f: sum(c[f] for c in checks)
                                         for f in ("old_upper", "variations", "upper")})
    return summary


if __name__ == "__main__":
    print(json.dumps(dict(factored_tests=check_factored_sums(),
                          markets={k: compare_market(k) for k in "ABCDEF"}), indent=2))
