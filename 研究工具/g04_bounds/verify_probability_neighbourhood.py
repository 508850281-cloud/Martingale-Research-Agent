"""Continuous marginal uncertainty at fixed prices: stable and disappearing touches."""
import json
from fractions import Fraction as Q

from g03_optimality.verify_market_face_fold import abs_interval, score_dp
from g04_bounds.verify_optimal_tangency import add, hull, neg, point, power, product, slabs, sub
from g04_bounds.verify_tangency_continuation import certify_tile, variations


H = Q("1.7")


def score(x, z, p):
    share = product(z, point(1/H))
    return add(power(abs_interval(sub(z, x)), p),
               neg(product(sub(point(1), share), power(x, p))),
               neg(product(share, power(sub(point(H), x), p))))


def verify():
    # The price parameter is the EXACT fold in this certified box.
    fold = certify_tile(point("1.6"), Q("1e-9"), Q("1e-6"))
    heights = variations(fold["b"], fold["c"])
    z = add(point(".1"), fold["b"])
    # The local uniqueness of the fold also follows directly from D_b>0 and D_pp>0
    # in certify_tile. The square-height bound excludes further roots at the fold.
    v = Q(".04"), Q(".06")
    mu_range = Q(".45"), Q(".55")
    lower_cell = Q(1)
    for x in (Q(".1"), Q("1.1")):
        high = product(sub(point(x), product(v,z)), point(1/H))
        low = sub(sub(point(1), v), high)
        lower_cell = min(lower_cell, mu_range[0]*min(v[0], high[0], low[0]))
    assert lower_cell >= Q(".018")
    # Third row: prove strict superiority everywhere; all scores coincide at p=2.
    order = []
    for x in (point(".1"), point("1.1")):
        third = point("1.5")
        gaps = hull([sub(score(third,z,p), score(x,z,p))
                     for p in slabs((Q(1), Q("1.5")), 64)])
        slopes = hull([sub(score_dp(third,z,p), score_dp(x,z,p))
                       for p in slabs((Q("1.5"), Q(2)), 64)])
        assert gaps[0] > 0 and slopes[1] < 0
        order.append(dict(row=x[0], gap=gaps, derivative=slopes))
    # For z<x3, the low-endpoint probability of the third row binds first.
    capacity = (Q(1,15)/(H-z[0]), Q(1,15)/(H-z[1]))
    delta = Q("0.01")
    nu_middle = add(capacity, (-delta, delta))
    mean = (Q(".1")+Q("1.1")+Q("1.5"))/3
    nu_high = product(sub(point(mean), product(z,nu_middle)),point(1/H))
    nu_low = sub(sub(point(1),nu_middle),nu_high)
    assert min(nu_middle[0],nu_high[0],nu_low[0]) > 0
    for xi in (Q(".1"), Q("1.1")):
        spare = min(xi/(3*z[1]), (H-xi)/(3*(H-z[0])))
        assert spare > delta
    d_mu, d_nu = Q(1,3), Q(5,14)
    left, right = 5*d_mu/7, 11*d_mu/7
    radius = min(d_nu-left, right-d_nu)
    assert radius == Q(5,42)
    return dict(price_middle=z, p_touch=fold["p"], heights=heights, first_row_mass=mu_range,
                middle_mass=v, uniform_joint_cell_lower=lower_cell, dominant_row_checks=order,
                middle_mass_threshold=capacity, allowed_deviation=delta,
                terminal_mass_enclosures=[nu_low,nu_middle,nu_high],
                D_fixed_first_marginal_radius=radius)


if __name__ == "__main__":
    print(json.dumps(verify(), default=str, indent=2))
