"""Uniform interval certificate for a fold of the optimal face in a 2-by-3 market."""
import json
from fractions import Fraction as Q

from g02_search.discover_exponents import log_range, power_bounds, product
from g04_bounds.two_row_bound import two_row_bound


def point(x):
    return Q(x), Q(x)


def add(*terms):
    return sum(t[0] for t in terms), sum(t[1] for t in terms)


def neg(t):
    return -t[1], -t[0]


def sub(s, t):
    return add(s, neg(t))


def power(r, p):
    # exp(p log r) has its extreme values at corners for positive bases.
    corners = [power_bounds(v, w) for v in set(r) for w in set(p)]
    return min(lo for lo, _ in corners), max(hi for _, hi in corners)


def logarithm(r):
    return log_range(r[0])[0], log_range(r[1])[1]


def terms(b):
    # Ordered radii and coefficients of the oriented triple difference.
    return [(point(".1"), sub(b, point("1.6"))), (b, point("1.7")),
            (point(".6"), add(b, point(".1"))), (sub(point(1), b), point("-1.7")),
            (point("1.1"), sub(point("1.6"), b)), (point("1.6"), neg(add(b, point(".1"))))]


def payoff_difference(b, p, order=0):
    values = []
    for r, c in terms(b):
        value = product(c, power(r, p))
        for _ in range(order):
            value = product(value, logarithm(r))
        values.append(value)
    return add(*values)


def mixed_derivative(b, p):
    # D_b = 1.7 p [b^(p-1)+(1-b)^(p-1)] + g(-.1)-g(1.6).
    inner = []
    for r in (b, sub(point(1), b)):
        inner.append(product(power(r, sub(p, point(1))),
                             add(point(1), product(p, logarithm(r)))))
    end_terms = [(Q(".1"), 1), (Q("1.1"), -1), (Q("1.6"), -1), (Q(".6"), 1)]
    return add(product(point("1.7"), add(*inner)),
               *(product(point(s), product(power(point(r), p), logarithm(point(r))))
                 for r, s in end_terms))


def slabs(interval, pieces):
    low, high = interval
    step = (high-low)/pieces
    return [(low+i*step, low+(i+1)*step) for i in range(pieces)]


def hull(values):
    return min(v[0] for v in values), max(v[1] for v in values)


def square_heights(b):
    data = terms(b)
    assert all(r[1] < s[0] for (r, _), (s, _) in zip(data, data[1:]))
    squares = [product(r, r) for r, _ in data]
    return [add(*(product(data[j][1], sub(squares[j], squares[i]))
                  for j in range(i+1, len(data)))) for i in range(1, len(data)-1)]


def standard_market(b):
    x = [Q(".1"), Q("1.1")]
    y = [Q(0), b+Q(".1"), Q("1.7")]
    middle = Q(1, 20)
    high = [(xi-middle*y[1])/y[2] for xi in x]
    assert all(0 < h < 1-middle for h in high)
    h = sum(high)/2
    return x, [Q(1, 2)]*2, y, [1-middle-h, middle, h]


def verify():
    b = Q(".144911"), Q(".144912")
    window = Q("1.31"), Q("1.34")
    mid = sum(window)/2
    left, right = point(b[0]), point(b[1])
    heights = square_heights(b)
    assert heights[0][1] < 0 < heights[1][0] and heights[3][1] < 0 < heights[2][0]
    mixed = hull([mixed_derivative(b, p) for p in slabs((Q(1), Q(2)), 16)])
    assert mixed[1] < 0  # D_b(2)=0 identically, hence D_b(p)>0 for p<2.
    curvature = hull([payoff_difference(b, p, 2) for p in slabs(window, 16)])
    assert curvature[0] > 0
    ends = [payoff_difference(left, point(p)) for p in window]
    low_mid = payoff_difference(left, point(mid))
    assert min(t[0] for t in ends) > 0 > low_mid[1]
    high_mid = payoff_difference(right, point(mid))
    high_slope = payoff_difference(right, point(mid), 1)
    tangent_lower = high_mid[0] - max(map(abs, high_slope))*(window[1]-mid)
    assert tangent_lower > 0
    old_bounds = [two_row_bound(*standard_market(beta), bound_only=True)["refined_upper"]
                  for beta in b]
    return dict(parameter=b, exponent_window=window, square_heights=heights,
                mixed_derivative_range=mixed, local_second_derivative_range=curvature,
                low_parameter_window_end_values=ends, low_parameter_mid_value=low_mid,
                high_parameter_tangent_lower=tangent_lower, endpoint_line_upper=old_bounds)


if __name__ == "__main__":
    print(json.dumps(verify(), default=str, indent=2))
