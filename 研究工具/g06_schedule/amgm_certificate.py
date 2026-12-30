"""Small rational AM/GM decompositions for a signomial on a positive exponent interval."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import sqrt

import numpy as np
from scipy.optimize import linprog

from g02_search.discover_exponents import ProofGap, log_range, power_bounds, product
from g02_search.dual_exponents import FiniteMarket, payoff_terms
from g05_first_loss.local_first_loss import extremum_bound, precise_point
from g05_first_loss.model_first_loss import feasible_directions, step_to_boundary
from g03_optimality.support_optimality import validate_plans


def min_power(base, low, high, divisor=1):
    p = low if base >= 1 else high
    return power_bounds(base, p/divisor)[0]


def coverage(target, donors, ratio, low, high):
    if len(donors) == 1:
        return min_power(donors[0]/target, low, high)
    a,b = donors
    return 2*ratio*min_power(a*b/target**2, low, high, divisor=2)


def verify_cover(terms, low, high, blocks):
    """Recompute the nonnegative remainder from the signed input, ignoring LP tolerances."""
    if not 0 < low <= high or any(r <= 0 for r,_ in terms):
        return False
    remaining = defaultdict(Q, payoff_terms(terms))
    for block in blocks:
        target, amount = Q(block["target"]), Q(block["multiplier"])
        donors = tuple(map(Q,block["donors"]))
        ratio = Q(block["ratio"])
        if len(donors) not in (1,2) or min((*donors,target,ratio,amount)) <= 0:
            return False
        remaining[donors[0]] -= amount
        if len(donors) == 2:
            remaining[donors[1]] -= amount*ratio**2
        remaining[target] += amount*coverage(target,donors,ratio,low,high)
    return all(c >= 0 for c in remaining.values())


def propose_cover(terms, low, high):
    supply = {r:c for r,c in terms if c > 0}
    demand = {r:-c for r,c in terms if c < 0}
    if not demand:
        return []
    if not supply:
        return None
    templates = []
    if len(supply)*len(demand)*(len(supply)+len(demand)) > 300000:
        return None
    for t in demand:
        for a in supply:
            templates.append((t,(a,),Q(1)))
        for a,b in combinations(supply,2):
            # Ratios only propose atoms. All allocations and inequalities below
            # are replayed in rational arithmetic with outward power bounds.
            guesses = [1, sqrt(float(supply[b]/supply[a])),
                       float(a/b)**(float((low+high)/2)/2)]
            ratios = {Q(g).limit_denominator(256) for g in guesses if np.isfinite(g)}
            templates.extend((t,(a,b),s) for s in sorted(ratios) if s > 0)
            if len(templates)*(len(supply)+len(demand)) > 300000:
                return None
    rows = {r:[] for r in supply}
    shares = {t:[] for t in demand}
    unit = []
    for t,donors,s in templates:
        amount = demand[t]/coverage(t,donors,s,low,high)
        unit.append(amount)
        for r in supply:
            cost = amount if r == donors[0] else Q(0)
            if len(donors) == 2 and r == donors[1]:
                cost = amount*s**2
            rows[r].append(float(cost/supply[r]))
        for k in demand:
            shares[k].append(int(k == t))
    n = len(templates)
    solution = linprog([0]*n+[1], A_ub=[row+[-1] for row in rows.values()],
                       b_ub=[0]*len(rows), A_eq=[row+[0] for row in shares.values()],
                       b_eq=[1]*len(shares),bounds=(0,None),method="highs")
    if not solution.success or solution.x[-1] > 1.000001:
        return None
    weights = [Q(float(max(0,v))).limit_denominator(10**8) for v in solution.x[:-1]]
    totals = defaultdict(Q)
    for (t,_,_),w in zip(templates,weights):
        totals[t] += w
    if any(not totals[t] for t in demand):
        return None
    blocks = [dict(target=str(t), donors=list(map(str,donors)), ratio=str(s),
                   multiplier=str(u*w/totals[t]))
              for (t,donors,s),u,w in zip(templates,unit,weights) if w]
    return blocks if verify_cover(terms,low,high,blocks) else None


def interval_cover(terms, low, high, max_depth=4):
    terms = payoff_terms(terms)
    if not 0 < low < high:
        raise ValueError("Expected a positive interval of nonzero width.")
    tiles = []
    todo = [(low,high,0)]
    while todo:
        a,b,depth = todo.pop()
        try:
            blocks = propose_cover(terms,a,b)
        except (OverflowError,FloatingPointError):
            blocks = None
        if blocks is not None:
            tiles.append(dict(interval=[str(a),str(b)], blocks=blocks))
        elif depth == max_depth:
            return dict(status="proof_needed", certified_tiles=tiles,
                        first_unresolved=[str(a),str(b)])
        else:
            mid = (a+b)/2
            todo.extend(((mid,b,depth+1),(a,mid,depth+1)))
    return dict(status="certified_nonnegative", tiles=tiles)


def lower_signomial(box_terms, order=0, orientation=1):
    """A uniform lower bound for every signomial in rational parameter boxes."""
    lower = []
    for radii,coefficients in box_terms:
        c = product(coefficients,(orientation,orientation))
        if order:
            logs = log_range(radii[0])[0], log_range(radii[1])[1]
            for _ in range(order):
                c = product(c,logs)
        lower.append((radii[0] if c[0] >= 0 else radii[1],c[0]))
    return payoff_terms(lower)


def negative_witness(terms, low, high):
    opposite = tuple((r,-c) for r,c in terms)
    for p in (low,(low+high)/2,high):
        hi = precise_point(terms,p)[0][1]
        if hi < 0:
            return dict(p=str(p),gain_upper=str(hi))
    # On a region of positive curvature, target a possible interior minimum.
    for i in range(16):
        a,b = low+(high-low)*i/16, low+(high-low)*(i+1)/16
        if precise_point(terms,a)[1][0] > 0 or precise_point(terms,b)[1][1] < 0:
            continue
        proposal = extremum_bound(opposite,a,b)
        if proposal:
            p,_ = proposal
            hi = precise_point(terms,p)[0][1]
            if hi < 0:
                return dict(p=str(p),gain_upper=str(hi))
    return None


def normalized_tangent(terms, s, third_margin):
    """Lower bound for H=D/(2-p) if D(2)=0 and -D''' >= third_margin on [1,2]."""
    gap = 2-s
    gain,slope = precise_point(terms,s)
    value_low = gain[0]/gap
    slope_lo = slope[0]/gap + gain[0]/gap**2
    slope_hi = slope[1]/gap + gain[1]/gap**2
    return value_low - 3*max(abs(slope_lo),abs(slope_hi))**2/(2*third_margin)


def endpoint_curvature(terms, low, high):
    if not terms or sum(c*r*r for r,c in terms) or not 1 <= low < high <= 2:
        return None
    boxed = [((r,r),(c,c)) for r,c in terms]
    margin = max(abs(c) for _,c in terms)/1024
    minorant = payoff_terms([*lower_signomial(boxed,3,-1),(Q(1),-margin)])
    curvature = interval_cover(minorant,Q(1),Q(2))
    if curvature["status"] != "certified_nonnegative":
        return None
    # Before looking for a minimum, test simple points. All tangent bounds
    # below are global, even when a probe comes from a small subinterval.
    def try_point(s):
        lb = normalized_tangent(terms,s,margin)
        if lb >= 0:
            return dict(status="certified_nonnegative",method="curvature_after_endpoint_zero",
                        third_margin=str(margin),derivative_cover=curvature,
                        probe=str(s),normalized_lower=str(lb),proved_interval=["1","2"])
        return None
    opposite = tuple((r,-c) for r,c in terms)
    for i in range(16):
        a,b = low+(high-low)*i/16, low+(high-low)*(i+1)/16
        result = try_point((a+b)/2)
        if result:
            return result
        if precise_point(terms,a)[1][0] > 0 or precise_point(terms,b)[1][1] < 0:
            continue
        proposal = extremum_bound(opposite,a,b)
        if proposal:
            result = try_point(proposal[0])
            if result:
                return result
    return None


def compare_plans(x,mu,y,nu,interval,plans):
    if len(plans) != 2:
        raise ValueError("Expected incumbent and competitor, flattened row by row.")
    validate_plans(x,mu,y,nu,plans)
    first,second = ([Q(str(v)) for v in plan] for plan in plans)
    radii = [abs(xi-yj) for xi in x for yj in y]
    terms = payoff_terms(zip(radii,(a-b for a,b in zip(first,second))))
    result = interval_cover(terms,*interval)
    result["method"] = "direct_amgm"
    if result["status"] == "proof_needed":
        witness = negative_witness(terms,*interval)
        if witness:
            result.update(status="refuted",negative_witness=witness)
        else:
            curved = endpoint_curvature(terms,*interval)
            if curved:
                result = dict(curved,direct_attempt=result)
    return dict(result, terms=[[str(r),str(c)] for r,c in terms],
                scope="first table minus second table on the specified closed interval")


def market_interval(x,mu,y,nu,interval,plans):
    if len(plans) != 1:
        return compare_plans(x,mu,y,nu,interval,plans)
    validate_plans(x,mu,y,nu,plans)
    table = [Q(str(v)) for v in plans[0]]
    checks = []
    record = dict(interval=list(map(str,interval)), table=list(map(str,table)),
                  scope="global optimality of supplied table on the closed interval",
                  direction_checks=checks)
    try:
        for d in feasible_directions(FiniteMarket(x,mu,y,nu),table):
            other = step_to_boundary(table,d)
            check = compare_plans(x,mu,y,nu,interval,[table,other])
            checks.append(dict(direction=list(map(str,d)),competitor=list(map(str,other)),check=check))
            if check["status"] == "refuted":
                return dict(record,status="refuted",negative_witness=check["negative_witness"])
    except ProofGap as exc:
        return dict(record,status="proof_needed",reason=str(exc))
    done = all(item["check"]["status"] == "certified_nonnegative" for item in checks)
    return dict(record,status="certified_optimal" if done else "proof_needed")
