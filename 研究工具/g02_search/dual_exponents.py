"""Optimal-face certificates for the finite martingale power-payoff problem."""

from collections import defaultdict
from fractions import Fraction as Q

import numpy as np
from scipy.optimize import linprog

from g02_search.discover_exponents import (ProofGap, bounds, canonical, isolate, market_equalities,
                                reduce_rows, sign)


def payoff_terms(pairs):
    grouped = defaultdict(Q)
    for radius, coefficient in pairs:
        if radius:
            grouped[radius] += coefficient
    return tuple(sorted((r, c) for r, c in grouped.items() if c))


def at_root(terms, equation, bracket):
    if not terms or (equation and canonical(terms) == equation):
        return 0
    return sign(bounds(terms, *bracket))


def dot(a, b):
    return sum(u*v for u, v in zip(a, b))


class FiniteMarket:
    def __init__(self, x, mu, y, nu):
        self.inputs = {key: list(map(str, values)) for key, values in
                       (("x", x), ("mu", mu), ("y", y), ("nu", nu))}
        cells, rows = market_equalities(x, mu, y, nu)
        self.a = [row[:-1] for row in rows]
        self.b = [row[-1] for row in rows]
        self.r = [abs(y[j]-x[i]) for i, j in cells]
        self.n = len(cells)
        self.lp_calls = 0

    def lp(self, costs, columns):
        self.lp_calls += 1
        a = [[row[j] for j in columns] for row in self.a]
        result = linprog(-np.array(costs, dtype=float), A_eq=np.asarray(a, dtype=float),
                         b_eq=np.asarray(self.b, dtype=float), method="highs-ds")
        if not result.success:
            raise ProofGap(f"HiGHS could not propose a certificate: {result.message}")
        return result

    def propose_basis(self, p):
        columns = range(self.n)
        scale = max(self.r) or Q(1)
        result = self.lp([float(r/scale)**float(p) for r in self.r], columns)
        # A positive primal variable is mandatory. Complete the basis with
        # nearly tight columns first. All decisions below are checked exactly.
        order = sorted(columns, key=lambda j: (result.x[j] <= 0,
                                               abs(result.lower.marginals[j]), -result.x[j]))
        _, pivots = reduce_rows([[row[j] for j in order] for row in self.a], self.n)
        basis = [order[i] for i in pivots]
        rows, _ = reduce_rows([[row[j] for j in basis]+row+[v]
                               for row, v in zip(self.a, self.b)], len(basis))
        vertex = [Q(0)]*self.n
        for j, row in zip(basis, rows):
            vertex[j] = row[-1]
        if min(vertex) < 0:
            raise ProofGap("Proposed basis failed exact primal feasibility.")
        slacks = []
        for j in columns:
            pairs = [(self.r[k], row[len(basis)+j]) for k, row in zip(basis, rows)]
            slacks.append(payoff_terms(pairs+[(self.r[j], -1)]))
        return basis, vertex, slacks

    def optimal_support(self, tight, vertex):
        active = {j for j in tight if vertex[j] > 0}
        excluded = {}
        witnesses = [list(map(str, vertex))]
        a = [[row[j] for j in tight] for row in self.a]
        for pos, j in enumerate(tight):
            if j in active:
                continue
            objective = [int(e == j) for e in tight]
            res = self.lp(objective, tight)
            primal = [Q(float(v)).limit_denominator(10**8) for v in res.x]
            if (primal[pos] > 0 and min(primal) >= 0
                    and all(dot(row, primal) == b for row, b in zip(a, self.b))):
                active.update(e for e, v in zip(tight, primal) if v)
                full = [Q(0)]*self.n
                for e, v in zip(tight, primal):
                    full[e] = v
                witnesses.append(list(map(str, full)))
                continue
            dual = [Q(-float(v)).limit_denominator(10**8) for v in res.eqlin.marginals]
            if dot(dual, self.b) == 0 and all(dot(dual, col) >= c
                                               for col, c in zip(zip(*a), objective)):
                excluded[str(j)] = list(map(str, dual))
                continue
            raise ProofGap(f"Could not reconstruct an exact support witness for cell {j}.")
        return sorted(active), witnesses, excluded

    def face(self, tight, vertex):
        active, witnesses, excluded = self.optimal_support(tight, vertex)
        a = [[row[j] for j in active] for row in self.a]
        rank = len(reduce_rows(a, len(active))[1])
        lengths = sorted({self.r[j] for j in active} - {Q(0)})
        groups = [[Q(self.r[j] == r) for j in active] for r in lengths]
        joint_rank = len(reduce_rows(a+groups, len(active))[1])
        return dict(tight=tight, active=active, rank=rank, rank_with_amplitudes=joint_rank,
                    face_dimension=len(active)-rank, critical=joint_rank > rank,
                    feasible_witnesses=witnesses, forced_zero_duals=excluded)


def basis_record(basis):
    cols, vertex, slacks = basis
    return dict(columns=cols, vertex=list(map(str, vertex)),
                dual_slacks=[[[str(r), str(c)] for r, c in terms] for terms in slacks])


def signs_at(basis, eq, bracket):
    return [at_root(f, eq, bracket) for f in basis[2]]


def make_face(market, basis, signs):
    if any(s not in (0, 1) for s in signs):
        raise ProofGap("The proposed dual bound could not be verified on every cell.")
    return market.face([j for j, s in enumerate(signs) if s == 0], basis[1])


def root_equation(terms):
    pairs = [(Q(str(r)), Q(str(c))) for r, c in terms]
    if any(r <= 0 for r, _ in pairs):
        raise ValueError("Expected positive radii in the root equation.")
    equation = canonical(payoff_terms(pairs))
    if not equation:
        raise ValueError("The candidate equation must be nonzero.")
    return equation


def simple_root_bracket(equation, interval):
    left, right = interval
    ends = [sign(bounds(equation, p, p)) for p in interval]
    if set(ends) != {-1, 1} or sign(bounds(equation, left, right, True)) not in (-1, 1):
        raise ProofGap("The supplied bracket did not certify exactly one simple interior root.")
    for _ in range(48):
        mid = (left+right)/2
        s = sign(bounds(equation, mid, mid))
        if s is None:
            break
        if s == 0:
            return mid, mid
        if s == ends[0]:
            left = mid
        else:
            right = mid
    return left, right


def judge(x, mu, y, nu, interval, terms):
    market = FiniteMarket(x, mu, y, nu)
    equation = root_equation(terms)
    report = dict(scope="specified root only", market=market.inputs, bracket=list(map(str, interval)),
                  equation=[[str(r), str(c)] for r, c in equation])
    try:
        left, right = simple_root_bracket(equation, interval)
        gap = "No proposed basis certified the entire face."
        for p in ((left+right)/2, *interval):
            try:
                basis = market.propose_basis(p)
                face = make_face(market, basis, signs_at(basis, equation, (left, right)))
                report.update(status="certified", isolated=list(map(str, (left, right))),
                              basis=basis_record(basis), **face)
                break
            except ProofGap as exc:
                gap = str(exc)
        else:
            raise ProofGap(gap)
    except ProofGap as exc:
        report.update(status="proof_needed", reason=str(exc))
    return dict(report, lp_calls=market.lp_calls)


def trace(x, mu, y, nu):
    """Cover (1,2) with certified optimal bases obtained on uncovered intervals."""
    market = FiniteMarket(x, mu, y, nu)
    bases, equations, roots = [], {}, []
    report = dict(scope="entire (1,2)", market=market.inputs, cells=market.n)
    try:
        sample = Q(3, 2)
        while True:
            basis = market.propose_basis(sample)
            if any(s not in (0, 1) for s in signs_at(basis, (), (sample, sample))):
                raise ProofGap(f"Could not certify the proposed basis at p={sample}.")
            if any(b[0] == basis[0] for b in bases):
                raise ProofGap("No new basis found for an uncovered interval.")
            bases.append(basis)
            for f in basis[2]:
                if not f or canonical(f) in equations:
                    continue
                eq = canonical(f)
                brackets, _ = isolate(eq)
                equations[eq] = brackets
                roots.extend((a, b, eq) for a, b in brackets)
            roots.sort()
            if any(r[1] >= s[0] for r, s in zip(roots, roots[1:])):
                raise ProofGap("Brackets of different slack roots overlap; common roots need a proof.")
            left = Q(1)
            regions = []
            for right, following in [(a, b) for a, b, _ in roots]+[(Q(2), Q(2))]:
                p = (left+right)/2
                if not left < p < right:
                    raise ProofGap("Missing interior representative between root brackets.")
                for i, b in enumerate(bases):
                    signs = signs_at(b, (), (p, p))
                    if all(s in (0, 1) for s in signs):
                        regions.append(dict(sample=str(p), basis=i,
                                            tight=[j for j, s in enumerate(signs) if s == 0]))
                        break
                else:
                    sample = p
                    break
                left = following
            else:
                break
            if len(bases) >= 128:
                raise ProofGap("Reached the covering budget of 128 proposed bases.")
        events = []
        for i, (left, right, eq) in enumerate(roots):
            for idx in dict.fromkeys((regions[i]["basis"], regions[i+1]["basis"])):
                b = bases[idx]
                signs = signs_at(b, eq, (left, right))
                if all(s in (0, 1) for s in signs):
                    face = make_face(market, b, signs)
                    events.append(dict(bracket=list(map(str, (left, right))), basis=idx,
                                       equation=[[str(r), str(c)] for r, c in eq], **face))
                    break
            else:
                raise ProofGap("An isolated root still has an undecided dual slack.")
        # Tight cells may be forced to zero. Compare the actual supports of
        # the certified optimal faces on both sides, including degenerate bases.
        if events:
            for region in regions:
                try:
                    active, _, _ = market.optimal_support(region["tight"], bases[region["basis"]][1])
                    region["active"] = active
                except ProofGap as exc:
                    region["support_gap"] = str(exc)
            for event, before, after in zip(events, regions, regions[1:]):
                left, right = before.get("active"), after.get("active")
                if left is None or right is None:
                    event["change"] = "proof_needed"
                elif left != right:
                    event["change"] = "switch"
                elif left != event["active"]:
                    event["change"] = "touch"
                else:
                    event["change"] = "stable"
        report.update(status="certified", critical_count=sum(e["critical"] for e in events),
                      regions=regions, candidate_points=events)
    except ProofGap as exc:
        report.update(status="proof_needed", reason=str(exc))
    return dict(report, bases=[basis_record(b) for b in bases],
                slack_equations_checked=len(equations), lp_calls=market.lp_calls)
