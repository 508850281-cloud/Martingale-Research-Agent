"""Certify a family of optimal contacts by the Poincare--Miranda rectangle test."""
import json
from fractions import Fraction as Q
from itertools import product as choices
from math import log

from scipy.optimize import root

from g02_search.discover_exponents import geometry, product
from g02_search.dual_exponents import payoff_terms
from g04_bounds.verify_optimal_tangency import add, hull, logarithm, neg, point, power, slabs, sub


A = point("-.1")
UNIT = point(1)


def absolute(v):
    if v[1] < 0:
        return neg(v)
    assert v[0] > 0
    return v


def moment(r, p, order):
    value = power(r, p)
    for _ in range(order):
        value = product(value, logarithm(r))
    return value


def g(z, p, order):
    return sub(moment(absolute(z), p, order), moment(absolute(sub(z, UNIT)), p, order))


def g_y(z, p, order):
    parts = []
    for i, r in enumerate((z, sub(z, UNIT))):
        v = absolute(r)
        term = power(v, sub(p, UNIT))
        factor = p if order == 0 else add(UNIT, product(p, logarithm(v)))
        term = product(term, factor)
        parts.append(neg(term) if (r[1] < 0) != (i == 1) else term)
    return add(*parts)


def difference(b, p, c, order=0):
    return sub(product(sub(c, A), g(b, p, order)),
               add(product(sub(c, b), g(A, p, order)), product(sub(b, A), g(c, p, order))))


def db(b, p, c, order=0):
    return add(product(sub(c, A), g_y(b, p, order)), sub(g(A, p, order), g(c, p, order)))


def dc(b, p, c, order=0):
    return sub(sub(g(b, p, order), g(A, p, order)), product(sub(b, A), g_y(c, p, order)))


def midpoint(box):
    return sum(box)/2


def candidate(c):
    # Floating point proposes the centre only. Every accepted sign is certified below.
    def equations(v):
        b, p = v
        def score(y, j):
            return abs(y)**p*log(abs(y))**j - abs(y-1)**p*log(abs(y-1))**j
        return [(c+.1)*score(b,j)-(c-b)*score(-.1,j)-(b+.1)*score(c,j) for j in (0,1)]
    approx = root(equations, [.145, 1.325])
    assert approx.success
    return [Q(format(z, ".10f")) for z in approx.x]


def certify_tile(c, rb=Q(".00017"), rp=Q(".028")):
    centre = point(midpoint(c))
    beta, exponent = candidate(float(centre[0]))
    b, p = (beta-rb, beta+rb), (exponent-rp, exponent+rp)
    dp = (-rp, rp)
    dc_box = sub(c, centre)
    curvature = hull([difference(b, s, c, 2) for s in slabs(p, 8)])
    assert curvature[0] > 0
    vertical = []
    for edge in b:
        e = point(edge)
        # Taylor expansion in p at the centre, mean value bound in c.
        value = add(difference(e, point(exponent), centre),
                    product(difference(e, point(exponent), centre, 1), dp),
                    product(curvature, (Q(0), rp*rp/2)),
                    product(dc(e, p, c), dc_box))
        vertical.append(value)
    horizontal = []
    for edge in p:
        e = point(edge)
        value = add(difference(point(beta), e, centre, 1),
                    product(db(b, e, c, 1), (-rb, rb)),
                    product(dc(b, e, c, 1), dc_box))
        horizontal.append(value)
    assert vertical[0][1] < 0 < vertical[1][0], (c, "vertical", vertical)
    assert horizontal[0][1] < 0 < horizontal[1][0], (c, "horizontal", horizontal)
    b_slopes, p_slopes = [], []
    for part in slabs(p, 4):
        u, v = db(b, part, c), dc(b, part, c)
        assert u[0] > 0
        b_prime = neg(product(v, (1/u[1], 1/u[0])))
        numerator = add(dc(b, part, c, 1), product(db(b, part, c, 1), b_prime))
        p_prime = neg(product(numerator, (1/curvature[1], 1/curvature[0])))
        b_slopes.append(b_prime)
        p_slopes.append(p_prime)
    assert hull(b_slopes)[1] < 0 and hull(p_slopes)[1] < 0
    return dict(c=c, b=b, p=p, D_left_right=vertical, Dp_bottom_top=horizontal,
                Dpp=curvature, b_slope=hull(b_slopes), p_slope=hull(p_slopes))


def variations(b, c):
    data = [(neg(A),sub(b,c)), (b,sub(c,A)), (sub(c,UNIT),sub(b,A)),
            (sub(UNIT,b),sub(A,c)), (sub(UNIT,A),sub(c,b)), (c,sub(A,b))]
    assert all(r[1]<s[0] for (r,_),(s,_) in zip(data,data[1:]))
    z = [product(r,r) for r,_ in data]
    heights = []
    for i in range(1,len(z)-1):
        # Both total coefficient and signed second moment vanish identically.
        lower_knots = add(*(product(data[j][1],sub(z[i],z[j])) for j in range(i)))
        upper_knots = add(*(product(data[j][1],sub(z[j],z[i])) for j in range(i+1,len(z))))
        enclosure = max(lower_knots[0], upper_knots[0]), min(lower_knots[1], upper_knots[1])
        assert enclosure[0] <= enclosure[1]
        heights.append(enclosure)
    assert heights[0][1]<0<heights[1][0] and heights[3][1]<0<heights[2][0]
    return heights


def square_check(beta, upper):
    # Relative prices (-.1, b, c) are translated by .1 in the base market.
    x = [Q(".1"), Q("1.1")]
    y = [Q(0), beta+Q(".1"), upper+Q(".1")]
    h = (midpoint(x)-y[1]/20)/y[2]
    nu = [Q(19,20)-h, Q(1,20), h]
    _, vertices, _ = geometry(x, [Q(1,2)]*2, y, nu)
    assert len(vertices) == 2
    high_x = [3+20*v for v in x]
    high_y = [3+20*v for v in y]
    assert max(x+y) < 2 < min(high_x+high_y)
    # The call-price equality at strike 2 forces every feasible table to stay in its block.
    strike = Q(2)
    assert sum((v-strike)/4 for v in high_x) == sum((v-strike)*n/2 for v,n in zip(high_y,nu))
    profiles = {}
    for i,j in choices(range(2), repeat=2):
        terms = []
        for xs,ys,plan in ((x,y,vertices[i]), (high_x,high_y,vertices[j])):
            for row,xi in enumerate(xs):
                v = plan[row*3:row*3+3]
                assert sum(v)==Q(1,2) and sum(n*z for n,z in zip(v,ys))==xi/2
                terms.extend((abs(z-xi),n/2) for n,z in zip(v,ys))
            assert all(sum(plan[k::3])==nu[k] for k in range(3))
        profiles[i,j] = payoff_terms(terms)
    def delta(key):
        return payoff_terms((*profiles[key], *((r,-v) for r,v in profiles[0,0])))
    d1, d2 = delta((1,0)), delta((0,1))
    assert d1 and d2 == tuple((20*r,v) for r,v in d1)
    assert {r for r,v in d1}.isdisjoint(r for r,v in d2)
    assert delta((1,1)) == payoff_terms((*d1,*d2))
    return dict(shape=[4,6], vertices=len(profiles), profile_dimension=2, separating_strike=strike,
                beta=beta, c=upper, edge1=d1, edge2=d2)


def verify():
    c = Q("1.59"), Q("1.61")
    tiles = [certify_tile(section) for section in slabs(c, 32)]
    b = hull([tile["b"] for tile in tiles])
    # D_b(2)=0; D_bp<0 implies D_b>0 everywhere on 1<p<2.
    mixed = hull([db(b, part, c, 1) for part in slabs((Q(1), Q(2)), 64)])
    assert mixed[1] < 0
    heights = variations(b,c)
    anchors = [certify_tile(point(v), Q("1e-9"), Q("1e-6")) for v in (*c,midpoint(c))]
    return dict(parameter_range=c, b_hull=b, exponent_hull=hull([t["p"] for t in tiles]),
                Dbp=mixed, square_heights=heights, tiles=tiles, anchors=anchors,
                rational_square_checks=[square_check(t["b"][0], t["c"][0]) for t in anchors])


if __name__ == "__main__":
    print(json.dumps(verify(), default=str, indent=2))
