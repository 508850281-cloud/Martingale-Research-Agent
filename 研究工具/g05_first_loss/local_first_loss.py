"""Certify the first loss on each requested side using a contiguous safe prefix."""
from fractions import Fraction as Q
from functools import lru_cache
from decimal import Decimal, localcontext

from g02_search.discover_exponents import ROOT_WIDTH, ProofGap, bounds, log_range, product
from g02_search.dual_exponents import payoff_terms
from g05_first_loss.model_first_loss import feasible_directions, odd_sign_terms, step_to_boundary


@lru_cache(maxsize=8192)
def value(eq, p):
    return bounds(eq, p, p)


def curvature_upper(eq, low, high):
    return sum(product(bounds(((r,c),), low, high, derivative=True),
                       log_range(r))[1] for r,c in eq)


def decimal_value(q):
    return Decimal(q.numerator) / Decimal(q.denominator)


@lru_cache(maxsize=1024)
def precise_log(r):
    if r == 1:
        return Q(0), Q(0)
    with localcontext() as ctx:
        ctx.prec = 128
        x = decimal_value(r)
        return Q(x.next_minus().ln().next_minus()), Q(x.next_plus().ln().next_plus())


@lru_cache(maxsize=2048)
def precise_point(eq, p):
    """Value and first derivative, using directed enclosures at a rational p>0."""
    value_lo = value_hi = slope_lo = slope_hi = Q(0)
    with localcontext() as ctx:
        ctx.prec = 128
        for r,c in eq:
            log = precise_log(r)
            if r == 1:
                powers = (Q(1), Q(1))
            else:
                powers = (Q(decimal_value(p*log[0]).next_minus().exp().next_minus()),
                          Q(decimal_value(p*log[1]).next_plus().exp().next_plus()))
            gain = product((c,c), powers)
            derivative = product(gain, log)
            value_lo += gain[0]
            value_hi += gain[1]
            slope_lo += derivative[0]
            slope_hi += derivative[1]
    return (value_lo,value_hi), (slope_lo,slope_hi)


def extremum_bound(eq, u, v):
    low, high = sorted((u,v))
    curvature = curvature_upper(eq, low, high)
    if curvature >= 0:
        return None
    # Newton only proposes a rational evaluation point. The certified bound
    # applies to every point of this tile for ANY proposal inside it.
    with localcontext() as ctx:
        ctx.prec = 128
        logs = [(decimal_value(c), decimal_value(r).ln()) for r,c in eq]
        p = decimal_value((u+v)/2)
        for _ in range(5):
            terms = [(c*(p*lg).exp()*lg, lg) for c,lg in logs]
            second = sum(d*lg for d,lg in terms)
            if not second:
                break
            proposed = min(decimal_value(high), max(decimal_value(low), p-sum(d for d,_ in terms)/second))
            if proposed == p:
                break
            p = proposed
    point = min(high,max(low,Q(p)))
    gain, slope = precise_point(eq, point)
    upper = gain[1] + max(map(abs,slope))**2/(-2*curvature)
    return point, upper


def safe_on_tile(eq, u, v):
    """Prove that the signed gain is nonpositive everywhere between u and v."""
    low, high = sorted((u, v))
    if bounds(eq, low, high)[1] <= 0:
        return True
    slope = bounds(eq, low, high, derivative=True)
    if slope[0] >= 0:
        return value(eq, high)[1] <= 0
    if slope[1] <= 0:
        return value(eq, low)[1] <= 0

    mid, half = (u+v)/2, abs(u-v)/2
    centre = value(eq, mid)[1]
    if centre + half*max(-slope[0], slope[1]) <= 0:
        return True
    # Taylor with a one-sided upper bound on the second derivative. Near a
    # nearly double root this keeps the error quadratic in the tile width.
    curvature_hi = curvature_upper(eq, low, high)
    if curvature_hi <= 0:
        # A concave function lies below either endpoint's tangent.
        left_slope = bounds(eq, low, low, derivative=True)
        right_slope = bounds(eq, high, high, derivative=True)
        if left_slope[1] <= 0 and value(eq, low)[1] <= 0:
            return True
        if right_slope[0] >= 0 and value(eq, high)[1] <= 0:
            return True
    centre_slope = bounds(eq, mid, mid, derivative=True)
    return centre + half*max(map(abs, centre_slope)) + half**2*max(0, curvature_hi)/2 <= 0


def search_side(groups, anchor, side, budget=4096, max_depth=64, precise_extrema=True):
    """Each group stores the original gain, its sign polynomial, and direction IDs."""
    travel = 1 if side == "right" else -1
    end = Q(2 if travel == 1 else 1)
    frontier = anchor
    examined = anchor
    count = 0
    evidence = []
    witness = None
    extrema = []

    def result(status, **fields):
        if status == "proof_needed" and witness:
            fields["boundary_enclosure"] = list(map(str, sorted((frontier,witness[0]))))
            fields["strict_gain_witness"] = dict(p=str(witness[0]), direction=witness[1],
                                                 normalized_gain_lower=str(witness[2]))
        return dict(status=status, safe_through=str(frontier), examined_to=str(examined),
                    tiles_examined=count, safe_tiles=evidence, extrema=extrema, **fields)

    def boundary(u, v, active, **proof):
        return result("certified", bracket=list(map(str,sorted((u,v)))), domain_end=False,
                      possible_first_improving_directions=[i for _,_,ids in active for i in ids],
                      **proof)

    while frontier != end:
        length = min(Q(1,16), abs(end-frontier))
        stack = [(frontier, frontier+travel*length, 0, groups)]
        while stack:
            u,v,depth,candidates = stack.pop()
            assert u == frontier
            if count >= budget:
                return result("proof_needed", unresolved_tile=[str(u),str(v)], reason="tile budget")
            examined = max(examined,v) if travel == 1 else min(examined,v)
            count += 1
            active = [g for g in candidates if not safe_on_tile(g[1], u, v)]
            if (precise_extrema and depth >= 30 and active
                    and (witness is None or abs(witness[0]-u) > ROOT_WIDTH)):
                remaining = []
                for raw,eq,ids in active:
                    cert = extremum_bound(eq, u, v)
                    if cert is not None:
                        point, upper = cert
                        if upper <= 0:
                            extrema.append(dict(tile=[str(u),str(v)], p=str(point),
                                                direction=ids[0], gain_upper=str(upper)))
                            continue
                        lower = precise_point(raw, point)[0][0]
                        if lower > 0 and (witness is None or travel*(point-witness[0]) < 0):
                            witness = (point,ids[0],lower)
                    remaining.append((raw,eq,ids))
                active = remaining
            if not active:
                frontier = v
                evidence.append(str(v))
                continue

            for raw, eq, ids in active:
                at_u = value(eq, u)
                if at_u[0] > 0:
                    # At the known-safe frontier a removed even factor vanishes.
                    # The raw gain is positive throughout a punctured neighbourhood.
                    return boundary(u, u, active, witness_direction=ids[0],
                                    witness_kind="positive_reduced_gain_at_safe_frontier")
                if at_u == (0, 0):
                    slope = bounds(eq, u, u, derivative=True)
                    if (slope[0] > 0 if travel == 1 else slope[1] < 0):
                        return boundary(u, u, active, witness_direction=ids[0],
                                        witness_kind="outgoing_derivative")
            mid = (u+v)/2
            for point in (mid,v):
                if witness and travel*(point-witness[0]) >= 0:
                    continue
                for raw, eq, ids in active:
                    gain = value(raw, point)[0]
                    if gain > 0:
                        witness = (point, ids[0], gain)
                        break
            if witness and abs(witness[0]-u) <= ROOT_WIDTH:
                point, idx, gain = witness
                # A witness inherited from a parent tile can lie beyond v.
                possible = [g for g in groups if not safe_on_tile(g[1], u, point)]
                return boundary(u, point, possible, witness_direction=idx,
                                witness_kind="strict_gain", witness_p=str(point),
                                normalized_gain_lower=str(gain))
            if depth >= max_depth:
                return result("proof_needed", unresolved_tile=[str(u),str(v)],
                              unresolved_directions=[i for _,_,ids in active for i in ids],
                              reason="could not certify nonpositivity or exhibit strict improvement")
            # Only test far half if the entire near half was certified safe.
            stack.extend(((mid,v,depth+1,active), (u,mid,depth+1,active)))
    return result("certified", bracket=[str(end)]*2, domain_end=True,
                  possible_first_improving_directions=[])


def assess_local(market, table, anchor, base, side, *, precise_extrema=True):
    report = dict(anchor=str(anchor), market=market.inputs, table=list(map(str,table)),
                  directions=[], strategy="contiguous_prefix", requested_side=side)
    by_equation = {}
    try:
        for d in feasible_directions(market, table):
            idx = len(report["directions"])
            report["directions"].append(list(map(str,d)))
            terms = payoff_terms(zip(market.r, d))
            if terms:
                raw = tuple((r,c/abs(terms[0][1])) for r,c in terms)
                by_equation.setdefault(raw, []).append(idx)
    except ProofGap as exc:
        return dict(report, status="proof_needed", reason=str(exc))

    groups = []
    unknown = []
    for raw, ids in by_equation.items():
        eq = odd_sign_terms(raw, base) or raw
        lo, hi = value(raw, anchor)
        if lo <= 0 < hi and precise_extrema:
            (lo, hi), _ = precise_point(raw, anchor)
        if lo > 0:
            i = ids[0]
            d = list(map(Q,report["directions"][i]))
            return dict(report, status="not_optimal_at_anchor", improving_direction=i,
                        strictly_better_table=list(map(str,step_to_boundary(table,d))))
        if hi > 0 and value(eq, anchor)[1] > 0:
            unknown.extend(ids)
        groups.append((raw,eq,ids))
    if unknown:
        return dict(report, status="proof_needed", reason="anchor optimality undecided",
                    unresolved_directions=unknown)
    sides = ("left","right") if side == "both" else (side,)
    intervals = {s: search_side(groups, anchor, s, precise_extrema=precise_extrema) for s in sides}
    complete = all(entry["status"] == "certified" for entry in intervals.values())
    return dict(report, status="certified" if complete else "proof_needed",
                interval=intervals, distinct_equations=len(groups))
