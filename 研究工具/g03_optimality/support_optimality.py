"""Test whether specified feasible plans share a global maximizing dual bound."""
from fractions import Fraction as Q

from g02_search.discover_exponents import ProofGap, reduce_rows
from g02_search.dual_exponents import at_root, payoff_terms, root_equation, simple_root_bracket


def validate_plans(x, mu, y, nu, plans):
    if not plans:
        raise ValueError("Expected at least one feasible model, flattened in row-major order.")
    used = [set() for _ in y]
    amplitudes = set()
    distances = [abs(xi-yj) for xi in x for yj in y]
    for raw in plans:
        v = [Q(str(z)) for z in raw]
        if len(v) != len(x)*len(y) or min(v) < 0:
            raise ValueError("Bad shape or negative entry in a supplied model.")
        for i, xi in enumerate(x):
            row = v[i*len(y):(i+1)*len(y)]
            if sum(row) != mu[i] or sum(w*(yj-xi) for w, yj in zip(row, y)) != 0:
                raise ValueError("A supplied model violates a row or martingale equation.")
            for j, w in enumerate(row):
                if w:
                    used[j].add(i)
        if [sum(v[j::len(y)]) for j in range(len(y))] != list(nu):
            raise ValueError("A supplied model violates a terminal marginal.")
        amplitudes.add(payoff_terms(zip(distances, v)))
    return used, len(amplitudes) > 1


def eliminate_free_variables(rows, count):
    """Rows store LHS coefficients followed by the RHS power coefficients, LHS >= RHS."""
    for remaining in range(count, 0, -1):
        # Choose the variable producing the fewest strictly opposite pairs.
        def pair_count(j):
            return sum(row[j] > 0 for row in rows)*sum(row[j] < 0 for row in rows)
        j = min(range(remaining), key=pair_count)
        if pair_count(j) > 12000:
            raise ProofGap("Residual inequalities exceed the elimination budget.")
        pos = [r for r in rows if r[j] > 0]
        neg = [r for r in rows if r[j] < 0]
        projected = {tuple(r[:j]+r[j+1:]) for r in rows if not r[j]}
        for p in pos:
            for n in neg:
                projected.add(tuple(u/p[j]-v/n[j] for k, (u, v) in enumerate(zip(p, n)) if k != j))
        rows = [list(r) for r in sorted(projected)]
    return rows


def check_support(x, mu, y, nu, interval, terms, plans):
    used, distinct = validate_plans(x, mu, y, nu, plans)
    equation = root_equation(terms)
    d = 2*(len(x)-1)
    report = dict(scope="all supplied models simultaneously maximize at the specified root",
                  potentials=d, support_by_column=[sorted(s) for s in used],
                  distinct_amplitudes=distinct)
    try:
        bracket = simple_root_bracket(equation, interval)
        radii = sorted({abs(xi-yj) for xi in x for yj in y}-{Q(0)})
        index = {r: i for i, r in enumerate(radii)}
        equal, weak = [], []
        for j, yj in enumerate(y):
            ref = min(used[j])
            for i, xi in enumerate(x):
                if i == ref:
                    continue
                row = [Q(0)]*(d+len(radii))
                for h, factor in ((i, 1), (ref, -1)):
                    if h < len(x)-1:
                        row[2*h] += factor
                        row[2*h+1] += factor*yj
                for r, factor in ((abs(xi-yj), 1), (abs(x[ref]-yj), -1)):
                    if r:
                        row[d+index[r]] += factor
                (equal if i in used[j] else weak).append(row)
        reduced, pivots = reduce_rows(equal, d)
        free = [i for i in range(d) if i not in pivots]
        report.update(support_rank=len(pivots), free_potentials=len(free),
                      equalities=len(equal), inequalities=len(weak), bracket=list(map(str, bracket)))
        constraints = []
        for row in weak:
            for k, pivot in enumerate(pivots):
                row = [u-row[pivot]*v for u, v in zip(row, reduced[k])]
            constraints.append([row[i] for i in free]+row[d:])
        conditions = [(r[d:], True) for r in reduced[len(pivots):]]
        conditions.extend((rhs, False) for rhs in eliminate_free_variables(constraints, len(free)))
        unknown = False
        for rhs, equality in conditions:
            f = tuple((r, c) for r, c in zip(radii, rhs) if c)
            s = at_root(f, equation, bracket)
            if s == 1 or (equality and s == -1):
                return dict(report, status="certified", globally_optimal=False,
                            failed_condition="zero = RHS" if equality else "zero >= RHS",
                            rhs=[[str(r), str(c)] for r, c in f], rhs_sign=s)
            unknown |= s is None
        if unknown:
            raise ProofGap("A residual power sum could not be signed at the specified root.")
        return dict(report, status="certified", globally_optimal=True, witnesses_critical=distinct,
                    scalar_conditions=len(conditions))
    except ProofGap as exc:
        return dict(report, status="proof_needed", reason=str(exc))
