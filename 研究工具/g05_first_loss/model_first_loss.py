"""Maximal interval of optimality for a supplied feasible martingale table."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb

from g02_search.discover_exponents import ProofGap, bounds, canonical, isolate, reduce_rows, sign, square_move_bound
from g02_search.dual_exponents import FiniteMarket, payoff_terms
from g04_bounds.stationary_cover import certify_split, equation_cover
from g03_optimality.support_optimality import validate_plans


def feasible_directions(market, table):
    """Generate the lineality and positive circuits of the tangent cone at table."""
    positive = [j for j, v in enumerate(table) if v > 0]
    zero = [j for j, v in enumerate(table) if not v]
    order = positive + zero
    rows, pivots = reduce_rows([[row[j] for j in order] for row in market.a], len(positive))
    rank = len(pivots)

    def lift(free):
        vector = [Q(0)] * market.n
        for k, v in free:
            vector[order[k]] = v
        for k, row in zip(pivots, rows):
            vector[order[k]] = -sum(row[j]*v for j, v in free)
        return vector

    for k in sorted(set(range(len(positive))) - set(pivots)):
        yield lift([(k, Q(1))])
        yield lift([(k, Q(-1))])

    start = len(positive)
    projected = rows[rank:]
    largest = min(len(zero), len(projected) + 1)
    count = sum(comb(len(zero), n) for n in range(1, largest+1))
    if count > 24000:
        raise ProofGap(f"Local direction enumeration requires {count} column subsets.")
    for size in range(1, largest + 1):
        for cols in combinations(range(start, market.n), size):
            matrix, basis = reduce_rows([[row[j] for j in cols] for row in projected], size)
            if len(basis) != size - 1:
                continue
            free, = set(range(size)) - set(basis)
            v = [Q(1)] * size
            for k, row in zip(basis, matrix):
                v[k] = -row[free]
            if min(v) > 0:
                yield lift(list(zip(cols, v)))


def trimmed(a):
    while a and not a[-1]:
        a.pop()
    return a


def divmod_poly(a, b):
    a = list(a)
    quotient = [Q(0)] * max(0, len(a)-len(b)+1)
    while len(a) >= len(b):
        k = len(a)-len(b)
        c = a[-1]/b[-1]
        quotient[k] = c
        for j, t in enumerate(b):
            a[k+j] -= c*t
        trimmed(a)
    return quotient, a


def gcd_poly(a, b):
    while b:
        a, b = b, divmod_poly(a, b)[1]
    return [v/a[-1] for v in a]


def quotient(a, b):
    q, rem = divmod_poly(a, b)
    if rem:
        raise ArithmeticError("Nonexact polynomial division.")
    return q


def odd_sign_terms(terms, base):
    """For commensurate radii return a signed polynomial with only odd-order factors."""
    scale = terms[0][0]
    exponent, power = 0, Q(1)
    poly = []
    for r, c in terms:
        while power < r/scale and exponent < 128:
            power *= base
            exponent += 1
        if power != r/scale:
            return None
        poly.extend([Q(0)]*(exponent+1-len(poly)))
        poly[exponent] = c
    leading = poly[-1]
    f = [v/leading for v in poly]
    common = gcd_poly(f, [i*f[i] for i in range(1, len(f))])
    radical = quotient(f, common)
    odd = [Q(1 if leading > 0 else -1)]
    multiplicity = 1
    while len(radical) > 1:
        shared = gcd_poly(radical, common)
        factor = quotient(radical, shared)
        if multiplicity % 2 and len(factor) > 1:
            coeff = [Q(0)]*(len(odd)+len(factor)-1)
            for i, a in enumerate(odd):
                for j, b in enumerate(factor):
                    coeff[i+j] += a*b
            odd = coeff
        radical = shared
        common = quotient(common, shared)
        multiplicity += 1
    return tuple((base**i, v) for i, v in enumerate(odd) if v)


def sign_chart(terms, base):
    reduced = odd_sign_terms(terms, base)
    eq = reduced if reduced is not None else terms
    method = "odd_polynomial" if reduced is not None else "exponential"
    budget = square_move_bound(eq)
    roots = None
    if (budget and budget["upper"] == 2 and budget["left_sign"] in (-1, 1)
            and budget["left_sign"] == budget["right_sign"]):
        roots = certify_split(eq, equation_cover(eq), budget["left_sign"], budget["right_sign"])
        if roots is not None:
            method += "_two_switches"
    if roots is None:
        roots, _ = isolate(eq)
    boundaries = [(Q(1), Q(1)), *roots, (Q(2), Q(2))]
    signs = []
    for low, high in zip(boundaries, boundaries[1:]):
        if low[1] >= high[0]:
            raise ProofGap("Two adjacent root brackets have not been separated.")
        sample = (low[1]+high[0])/2
        s = sign(bounds(eq, sample, sample))
        if s not in (-1, 1):
            raise ProofGap("Open interval sign undetermined.")
        signs.append(s)
    return boundaries, signs, method


def step_to_boundary(table, direction):
    step = min(-v/d for v, d in zip(table, direction) if d < 0)
    return [v+step*d for v, d in zip(table, direction)]


def first_loss(x, mu, y, nu, anchor, plan=None, power_base=2, *, local_side=None):
    anchor, base = Q(str(anchor)), Q(str(power_base))
    if not 1 < anchor < 2 or base <= 1:
        raise ValueError("Expected 1 < anchor < 2 and power_base > 1.")
    market = FiniteMarket(x, mu, y, nu)
    try:
        table = market.propose_basis(anchor)[1] if plan is None else [Q(str(v)) for v in plan]
    except ProofGap as exc:
        return dict(status="proof_needed", reason=str(exc))
    validate_plans(x, mu, y, nu, [table])
    if local_side is not None:
        from g05_first_loss.local_first_loss import assess_local
        if local_side not in ("both", "left", "right"):
            raise ValueError("Expected local_side to be both, left, or right.")
    for iteration in range(65):
        if local_side is None:
            report = assess_table(market, table, anchor, base)
        else:
            report = assess_local(market, table, anchor, base, local_side)
        report["proposal_replacements"] = iteration
        if plan is not None or report["status"] != "not_optimal_at_anchor":
            return report
        table = list(map(Q, report["strictly_better_table"]))
    return dict(status="proof_needed", reason="Anchor model improvement budget exhausted.")


def assess_table(market, table, anchor, base):
    report = dict(anchor=str(anchor), market=market.inputs)
    try:
        report.update(table=list(map(str, table)), directions=[], methods={})
        charts = {}
        limits = {"left": [], "right": []}
        for direction in feasible_directions(market, table):
            terms = payoff_terms(zip(market.r, direction))
            idx = len(report["directions"])
            report["directions"].append(list(map(str, direction)))
            if not terms:
                continue
            eq = canonical(terms)
            if eq not in charts:
                charts[eq] = sign_chart(eq, base)
            boundaries, signs, method = charts[eq]
            report["methods"][method] = report["methods"].get(method, 0)+1
            if any(lo < hi and lo <= anchor <= hi for lo, hi in boundaries):
                raise ProofGap("The anchor is inside a root bracket; its order needs refinement.")
            orientation = 1 if terms[0][1] > 0 else -1
            for lo, hi, s in zip(boundaries, boundaries[1:], signs):
                if s*orientation < 0:
                    continue
                if hi[1] <= anchor:
                    limits["left"].append((hi, idx))
                elif lo[0] >= anchor:
                    limits["right"].append((lo, idx))
                else:
                    # With even factors removed, an isolated equality can lie in a
                    # positive-sign region. Check the original gain at the anchor.
                    value = sign(bounds(terms, anchor, anchor))
                    if value == 1:
                        better = step_to_boundary(table, direction)
                        return dict(report, status="not_optimal_at_anchor", improving_direction=idx,
                                    strictly_better_table=list(map(str, better)))
                    if value != 0:
                        raise ProofGap("Unable to decide exact gain at the anchor.")
                    for side in limits:
                        limits[side].append(((anchor, anchor), idx))

        result = {}
        for side, entries in limits.items():
            endpoint = Q(1 if side == "left" else 2)
            pick = max if side == "left" else min
            bracket = tuple(pick(b[k] for b, _ in entries) for k in (0, 1)) if entries else (endpoint, endpoint)
            possible = sorted({i for (a,b), i in entries if a <= bracket[1] and bracket[0] <= b})
            result[side] = dict(bracket=list(map(str, bracket)), domain_end=not entries,
                                possible_first_improving_directions=possible)
        return dict(report, status="certified", interval=result, distinct_equations=len(charts))
    except ProofGap as exc:
        return dict(report, status="proof_needed", reason=str(exc))
