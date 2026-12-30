"""Enclose every possible simultaneous zero of a payoff difference and its p derivative."""
from fractions import Fraction as Q

from g02_search.discover_exponents import ROOT_WIDTH, bounds, log_range, product, sign


def stationary_cover(enclose, width=Q(1, 2**18), budget=4096):
    """enclose(a,b,j) bounds derivative j on [a,b], for orders 0,1,2."""
    stack = [(Q(1), Q(2))]
    leaves = []
    checked = 0
    while stack:
        a, b = stack.pop()
        mid = (a+b)/2
        slope = enclose(a, b, 1)
        checked += 1
        if sign(slope) in (-1, 1):
            continue
        value = enclose(mid, mid, 0)
        drift = product(slope, (a-mid, b-mid))
        if sign((value[0]+drift[0], value[1]+drift[1])) in (-1, 1):
            continue
        central_slope = enclose(mid, mid, 1)
        drift = product(enclose(a, b, 2), (a-mid, b-mid))
        if sign((central_slope[0]+drift[0], central_slope[1]+drift[1])) in (-1, 1):
            continue
        if b-a <= width or checked >= budget:
            leaves.append((a, b))
        else:
            stack.extend(((mid, b), (a, mid)))
    merged = []
    for a,b in sorted(leaves):
        if merged and merged[-1][1] == a:
            merged[-1] = merged[-1][0], b
        else:
            merged.append((a,b))
    return merged


def equation_cover(terms):
    def enclose(a, b, order):
        if order < 2:
            return bounds(terms, a, b, derivative=bool(order))
        lo = hi = Q(0)
        for r,c in terms:
            term = bounds(((r,c),), a, b, derivative=True)
            u,v = product(term, log_range(r))
            lo += u
            hi += v
        return lo, hi
    return stationary_cover(enclose)


def certify_split(terms, boxes, left_sign, right_sign):
    """With a separate multiplicity upper bound of 2, three alternating signs exhaust it."""
    if left_sign not in (-1, 1) or right_sign != left_sign:
        return None
    def value(p, derivative=False):
        return sign(bounds(terms, p, p, derivative=derivative))
    witness = None
    for a,b in boxes:
        slope = value(a, True)
        for _ in range(48):
            mid = (a+b)/2
            if value(mid) == -left_sign:
                witness = mid
                break
            at_mid = value(mid, True)
            if slope not in (-1,1) or at_mid not in (-1,1):
                break
            if at_mid == slope:
                a = mid
            else:
                b = mid
        if witness is not None:
            break
    if witness is None:
        return None
    brackets = []
    for a,b,s in ((Q(1),witness,left_sign), (witness,Q(2),-left_sign)):
        for _ in range(80):
            mid = (a+b)/2
            v = value(mid)
            if v is None:
                return None
            if v == 0:
                a = b = mid
            elif v == s:
                a = mid
            else:
                b = mid
            if b-a <= ROOT_WIDTH and 1 < a <= b < 2:
                break
        else:
            return None
        brackets.append((a,b))
    if brackets[0][1] >= brackets[1][0]:
        return None
    return brackets
