"""Certify a common face containing every optimizer for all 1 < p < 2."""
from fractions import Fraction as Q
from itertools import combinations

from g02_search.discover_exponents import ProofGap, bounds, sign, square_move_bound
from g02_search.dual_exponents import FiniteMarket, payoff_terms
from g04_bounds.two_row_bound import triple_difference


def strict_order(terms):
    if not terms:
        return 0, "identical"
    if square_move_bound(terms)["upper"] == 0:
        return sign(bounds(terms, Q(3, 2), Q(3, 2))), "zero_root_bound"
    # Every triple difference is zero at 2. A strict derivative sign on
    # the whole interval fixes its sign on the open interval.
    for count in (1, 4, 16, 64):
        signs = {sign(bounds(terms, 1+Q(i, count), 1+Q(i+1, count), True))
                 for i in range(count)}
        if signs in ({1}, {-1}):
            return -signs.pop(), f"derivative_{count}_slabs"
    return None, "undecided"


def edge_count(equation):
    report = dict(edge_equation=[[str(r), str(v)] for r, v in equation])
    if not equation:
        return dict(report, critical_count=0)
    bound = square_move_bound(equation)
    report["critical_upper"] = bound["upper"]
    if not bound["upper"]:
        report["critical_count"] = 0
    elif bound["upper"] == 1 and {bound["left_sign"], bound["right_sign"]} == {-1, 1}:
        report["critical_count"] = 1
    return report


def column_face(x, mu, y, nu):
    if len(y) == 1:
        return dict(status="certified", face_dimension=0, critical_count=0,
                    scope="unique terminal state")
    a, c = y[0], y[-1]
    inner = range(1, len(y)-1)
    weights = {j: (y[j]-a)/(c-a) for j in inner}
    rows = {}
    eliminations = []
    for j in inner:
        dominated = set()
        for i, h in combinations(range(len(x)), 2):
            if i in dominated or h in dominated:
                continue
            terms = triple_difference((x[i], x[h]), y, (0, j, len(y)-1))
            order, method = strict_order(terms)
            if order in (-1, 1):
                winner, loser = (i, h) if order == 1 else (h, i)
                dominated.add(loser)
                eliminations.append(dict(column=j, higher=winner, lower=loser, method=method))
        rows[j] = sorted(set(range(len(x)))-dominated)

    capacities = []
    for i, xi in enumerate(x):
        t = (xi-a)/(c-a)
        left = mu[i]*(1-t)-sum(nu[j]*(1-weights[j]) for j in inner if i in rows[j])
        right = mu[i]*t-sum(nu[j]*weights[j] for j in inner if i in rows[j])
        capacities.append((left, right))
    report = dict(domain="(1,2)", candidate_rows=rows, comparisons=eliminations,
                  capacity_margins=[list(map(str, r)) for r in capacities])
    if any(min(r) < 0 for r in capacities):
        return dict(report, status="proof_needed",
                    reason="The unconstrained column maxima need a joint feasibility or dual check.")
    dimension = sum(len(allowed)-1 for allowed in rows.values())
    report.update(status="certified", face_dimension=dimension,
                  scope="All optimal models lie in the indicated face over the full interval.")
    if dimension == 0:
        report["critical_count"] = 0
    if dimension == 1:
        j = next(j for j in inner if len(rows[j]) == 2)
        i, h = rows[j]
        diff = triple_difference((x[i], x[h]), y, (0, j, len(y)-1))
        report.update(edge_count(diff))
    return report


def guarded_positive(slack, guard):
    direct, method = strict_order(slack)
    if direct == 1:
        return dict(method=method, multiplier="0")
    coefficients = dict(slack)
    ratios = dict.fromkeys(coefficients[r]/c for r, c in guard if r in coefficients)
    for factor in ratios:
        if factor <= 0:
            continue
        residual = payoff_terms((*slack, *((r, -factor*c) for r, c in guard)))
        direction, method = strict_order(residual)
        if direction == 1:
            return dict(method=method, multiplier=str(factor))
    return None


def lock_face(x, mu, y, nu):
    report = column_face(x, mu, y, nu)
    if report["status"] == "certified" and report["face_dimension"] <= 1:
        return dict(report, method="column_capacity")
    market = FiniteMarket(x, mu, y, nu)
    try:
        bases = [market.propose_basis(p) for p in (Q("1.03"), Q("1.97"))]
        if bases[0][1] == bases[1][1]:
            bases = bases[:1]
        support = set(j for _, vertex, _ in bases for j, v in enumerate(vertex) if v)
        if any(set(cols) != {j for j,v in enumerate(vertex) if v}
               for cols, vertex, _ in bases):
            raise ProofGap("An endpoint basis is degenerate.")
        if len(support) != len(market.a)+len(bases)-1:
            raise ProofGap("The two proposed vertices do not span a common edge.")
        evidence = []
        for cols, _, slacks in bases:
            missing = support-set(cols)
            guard = slacks[next(iter(missing))] if missing else ()
            checks = {}
            for j, slack in enumerate(slacks):
                if j in support:
                    continue
                proof = guarded_positive(slack, guard)
                if proof is None:
                    raise ProofGap(f"Could not certify the off-face slack of cell {j}.")
                checks[j] = proof
            evidence.append(dict(basis=cols, guarded_by=sorted(missing), off_face=checks))
        out = dict(status="certified", method="endpoint_bases", domain="(1,2)",
                   face_dimension=len(bases)-1, support=sorted(support), certificates=evidence)
        if len(bases) == 1:
            return dict(out, critical_count=0)
        return dict(out, **edge_count(guard))
    except ProofGap as exc:
        return dict(report, endpoint_basis_gap=str(exc))
