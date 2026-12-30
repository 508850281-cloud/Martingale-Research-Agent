"""Certified small-market edge search on 1 < p < 2 (rational inputs)."""

from decimal import Decimal, localcontext
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb

ZERO, ONE, TWO = Q(0), Q(1), Q(2)
ROOT_WIDTH = Q(1, 2**32)


class ProofGap(Exception):
    """A resource limit or unresolved analytic comparison."""


def reduce_rows(rows, ncols):
    """Exact elimination; appended right-hand sides are carried along."""
    a = [row[:] for row in rows]
    pivots = []
    for j in range(ncols):
        i = len(pivots)
        pivot = next((k for k in range(i, len(a)) if a[k][j]), None)
        if pivot is None:
            continue
        a[i], a[pivot] = a[pivot], a[i]
        scale = a[i][j]
        a[i] = [v / scale for v in a[i]]
        for k, row in enumerate(a):
            if k != i and row[j]:
                a[k] = [v - row[j]*u for v, u in zip(row, a[i])]
        pivots.append(j)
    return a, pivots


def market_equalities(x, mu, y, nu):
    cells = [(i, j) for i in range(len(x)) for j in range(len(y))]
    n = len(cells)
    rows = []
    for k, mass in enumerate(mu):
        rows.append([Q(i == k) for i, j in cells] + [mass])
        rows.append([y[j]-x[k] if i == k else ZERO for i, j in cells] + [ZERO])
    for k, mass in enumerate(nu):
        rows.append([Q(j == k) for i, j in cells] + [mass])
    rows, pivots = reduce_rows(rows, n)
    rank = len(pivots)
    if any(row[-1] for row in rows[rank:]):
        raise ValueError("Inconsistent market equalities.")
    return cells, rows[:rank]


def geometry(x, mu, y, nu):
    n = len(x)*len(y)
    if n > 24:
        raise ProofGap("Enumeration budget: more than 24 cells.")
    cells, rows = market_equalities(x, mu, y, nu)
    rank = len(rows)
    if comb(n, rank) > 12000:
        raise ProofGap("Enumeration budget: more than 12000 possible bases.")
    vertices = set()
    for basis in combinations(range(n), rank):
        sub = [[row[j] for j in basis] + [row[-1]] for row in rows]
        solved, cols = reduce_rows(sub, rank)
        if len(cols) != rank or any(row[-1] < 0 for row in solved):
            continue
        vertex = [ZERO]*n
        for j, row in zip(basis, solved):
            vertex[j] = row[-1]
        vertices.add(tuple(vertex))
    if not vertices:
        raise ValueError("No feasible vertices.")
    vertices = sorted(vertices)
    if len(vertices) > 150:
        raise ProofGap("Pairwise adjacency budget: more than 150 vertices.")
    edges = []
    for i, j in combinations(range(len(vertices)), 2):
        union = [k for k in range(n) if vertices[i][k] or vertices[j][k]]
        _, cols = reduce_rows([[row[k] for k in union] for row in rows], len(union))
        if len(union) - len(cols) == 1:
            edges.append((i, j))
    return cells, vertices, edges


def product(a, b):
    ends = [x*y for x in a for y in b]
    return min(ends), max(ends)


@lru_cache(maxsize=512)
def log_int(n):
    if n == 1:
        return ZERO, ZERO
    with localcontext() as ctx:
        ctx.prec = 60
        v = Decimal(n).ln()
        return Q(v.next_minus()), Q(v.next_plus())


@lru_cache(maxsize=512)
def log_range(r):
    a, b = log_int(r.numerator), log_int(r.denominator)
    return a[0]-b[1], a[1]-b[0]


@lru_cache(maxsize=32768)
def exp_bounds(t):
    # Enclose the conversion of the rational argument, then exp itself.
    with localcontext() as ctx:
        ctx.prec = 60
        v = Decimal(t.numerator) / Decimal(t.denominator)
        return Q(v.next_minus().exp().next_minus()), Q(v.next_plus().exp().next_plus())


@lru_cache(maxsize=32768)
def power_bounds(r, p):
    if p.denominator == 1 or r == 1:
        v = r ** int(p) if r != 1 else ONE
        return v, v
    lo, hi = log_range(r)
    return exp_bounds(p*lo)[0], exp_bounds(p*hi)[1]


def bounds(terms, a, b, derivative=False):
    low = high = ZERO
    for r, coef in terms:
        left, right = power_bounds(r, a), power_bounds(r, b)
        term = min(left[0], right[0]), max(left[1], right[1])
        if derivative:
            term = product(term, log_range(r))
        lo, hi = product(term, (coef, coef))
        low += lo
        high += hi
    return low, high


def sign(interval):
    a, b = interval
    if a > 0:
        return 1
    if b < 0:
        return -1
    if a == b == 0:
        return 0
    return None


def difference(radii, first, second):
    return tuple((r, a-b) for r, a, b in zip(radii, first, second) if a != b)


def canonical(terms):
    return tuple((r, c/terms[0][1]) for r, c in terms)


def square_move_bound(terms):
    """Count interior zeros with multiplicity when the signed second moment vanishes."""
    if not terms or any(r <= 0 or c == 0 for r, c in terms):
        return None
    squares = [r*r for r, _ in terms]
    if any(a >= b for a, b in zip(squares, squares[1:])):
        return None
    if sum(z*c for z, (_, c) in zip(squares, terms)) != 0:
        return None

    # H(K) = sum c*(r^2-K)_+. Between knots its slope is minus the tail mass.
    heights = [ZERO]*len(terms)
    tail_mass = height = ZERO
    next_knot = squares[-1]
    for i in reversed(range(len(terms))):
        height += (next_knot-squares[i])*tail_mass
        heights[i] = height
        tail_mass += terms[i][1]
        next_knot = squares[i]
    nonzero = [v for v in heights if v]
    variations = sum((a > 0) != (b > 0) for a, b in zip(nonzero, nonzero[1:]))
    left = sign(bounds(terms, ONE, ONE))
    if left == 0:
        left = sign(bounds(terms, ONE, ONE, derivative=True))
    derivative = sign(bounds(terms, TWO, TWO, derivative=True))
    right = -derivative if derivative in (-1, 1) else None
    upper = variations
    if left in (-1, 1) and right in (-1, 1):
        # A sign reversal uses an odd number of zeros, counted with multiplicity.
        upper -= (upper - int(left != right)) % 2
        if upper < 0:
            raise ProofGap("Endpoint signs contradict the square-move certificate.")
    return dict(old_upper=len(terms)-2, knots=list(map(str, squares)),
                heights=list(map(str, heights)), variations=variations,
                left_sign=left or None, right_sign=right, upper=upper)


def isolate(terms):
    certificate = square_move_bound(terms)
    if certificate is not None:
        if certificate["upper"] == 0:
            return [], 0
        left_sign, right_sign = certificate["left_sign"], certificate["right_sign"]
        if certificate["upper"] == 1 and left_sign and right_sign == -left_sign:
            # The signs are one-sided; p=2 itself is always a zero here.
            a, b = ONE, TWO
            for i in range(1, 66):
                mid = (a+b)/2
                middle = sign(bounds(terms, mid, mid))
                if middle is None:
                    break
                if middle == 0:
                    return [(mid, mid)], i
                if middle == left_sign:
                    a = mid
                else:
                    b = mid
                if b-a <= ROOT_WIDTH and ONE < a < b < TWO:
                    return [(a, b)], i
    # Also handles general exponential sums without the martingale identity.
    roots = set()
    stack = [(ONE, TWO, 0)]
    examined = 0
    while stack:
        a, b, depth = stack.pop()
        examined += 1
        if examined > 12000 or depth > 65:
            raise ProofGap(f"Root isolation unresolved on [{a}, {b}] for {terms}.")
        if sign(bounds(terms, a, b)) in (-1, 1):
            continue
        if sign(bounds(terms, a, b, derivative=True)) in (-1, 1):
            sa, sb = sign(bounds(terms, a, a)), sign(bounds(terms, b, b))
            if sa is not None and sb is not None:
                for p, s in ((a, sa), (b, sb)):
                    if s == 0 and ONE < p < TWO:
                        roots.add((p, p))
                if sa*sb >= 0:
                    continue
                if b-a <= ROOT_WIDTH:
                    roots.add((a, b))
                    continue
        mid = (a+b)/2
        stack.extend(((mid, b, depth+1), (a, mid, depth+1)))
    return sorted(roots), examined


def assess_root(eq, interval, endpoint, radii, curves):
    ties, ambiguous = [], []
    for i, curve in enumerate(curves):
        diff = difference(radii, curve, curves[endpoint])
        if not diff or canonical(diff) == eq:
            ties.append(i)
            continue
        cmp = sign(bounds(diff, *interval))
        if cmp == 1:
            return {"critical": False, "higher_vertex": i}
        if cmp == 0:
            ties.append(i)
        elif cmp is None:
            ambiguous.append(i)
    if ambiguous:
        raise ProofGap(f"Unresolved optimal face on {interval}, vertices {ambiguous}.")
    return {"critical": True, "optimal_vertices": ties}


def optimal_at(p, radii, curves):
    winners = [0]
    for i in range(1, len(curves)):
        diff = difference(radii, curves[i], curves[winners[0]])
        direction = sign(bounds(diff, p, p))
        if direction is None:
            raise ProofGap(f"Cannot order vertex payoffs at {p}.")
        if direction > 0:
            winners = [i]
        elif direction == 0:
            winners.append(i)
    return winners


def discover(x, mu, y, nu):
    report = {"domain": "(1,2)", "market": {k: list(map(str, v)) for k, v in
              (("x", x), ("mu", mu), ("y", y), ("nu", nu))}}
    try:
        cells, vertices, edges = geometry(x, mu, y, nu)
        lengths = [abs(x[i]-y[j]) for i, j in cells]
        radii = sorted(set(lengths) - {ZERO})
        curves = [tuple(sum(v[k] for k, d in enumerate(lengths) if d == r)
                        for r in radii) for v in vertices]
        groups = {}
        for i, j in edges:
            diff = difference(radii, curves[i], curves[j])
            if diff:
                groups.setdefault(canonical(diff), []).append((i, j))
        report.update(vertices=[list(map(str, v)) for v in vertices], edges=edges,
                      vertex_count=len(vertices), edge_count=len(edges), comparisons=[])
        events = []
        for eq, pairs in groups.items():
            roots, nodes = isolate(eq)
            record = {"terms": [[str(r), str(c)] for r, c in eq], "edges": pairs,
                      "root_bound": square_move_bound(eq), "intervals_checked": nodes, "roots": []}
            report["comparisons"].append(record)
            for bracket in roots:
                item = {"bracket": list(map(str, bracket)), "edge_checks": []}
                record["roots"].append(item)
                optimal = None
                for i, j in pairs:
                    result = assess_root(eq, bracket, i, radii, curves)
                    item["edge_checks"].append({"edge": [i, j], **result})
                    if result["critical"]:
                        optimal = result["optimal_vertices"]
                if optimal is not None:
                    events.append((bracket, optimal))
        events.sort()
        for (a, _), (b, _) in zip(events, events[1:]):
            if a[1] >= b[0]:
                raise ProofGap("Distinct critical-root certificates overlap.")
        # Between consecutive critical roots the whole optimal face is constant.
        probes = []
        left = ONE
        for right, following in [pair for pair, _ in events] + [(TWO, TWO)]:
            p = (left+right)/2
            if not left < p < right:
                raise ProofGap("No interior test point outside isolation brackets.")
            probes.append({"p": str(p), "optimal_vertices": optimal_at(p, radii, curves)})
            left = following
        report["open_regions_left_to_right"] = probes
        report.update(status="certified", critical_count=len(events), critical_points=[
            {"bracket": list(map(str, pair)), "approx": float(sum(pair)/2),
             "optimal_vertices": face} for pair, face in events])
    except ProofGap as exc:
        report.update(status="proof_needed", reason=str(exc))
    return report
