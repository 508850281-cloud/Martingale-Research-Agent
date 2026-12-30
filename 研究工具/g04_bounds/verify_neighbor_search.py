"""Benchmark the bound/neighbor/target pipeline and replay the two-touch challenge."""
import json
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from data_paths import EXAMPLES
from random import Random

from g04_bounds.audit_two_row_bounds import additional_cases, cases
from critical_agent_tool import load_market
from g02_search.discover_exponents import market_equalities, reduce_rows
from g02_search.dual_exponents import trace
from g04_bounds.stationary_cover import stationary_cover
from g04_bounds.two_row_bound import neighbor_search
from g03_optimality.verify_market_face_fold import abs_interval
from g04_bounds.verify_tangency_continuation import certify_tile, difference, variations
from g04_bounds.verify_optimal_tangency import add, hull, logarithm, point, power, product, slabs, standard_market, sub


def new_cases():
    rng = Random(41219)
    for _ in range(40):
        k = rng.randrange(6, 11)
        y = list(map(Q, [0, *sorted(rng.sample(range(1,14), k-2)), 15]))
        x = list(map(Q, sorted(rng.sample(range(1,7), 2))))
        weight = Q(rng.randint(2,5), 7)
        mu = [weight, 1-weight]
        nu = [Q(0)]*k
        for xi, mass in zip(x,mu):
            w = [rng.randint(1,9) for _ in y[1:-1]]
            high = sum(v*z for v,z in zip(w,y[1:-1]))
            low = sum(v*(y[-1]-z) for v,z in zip(w,y[1:-1]))
            unit = Q(rng.randint(2,8),10)*min(xi/high,(y[-1]-xi)/low)
            end = (xi-unit*high)/y[-1]
            conditional = [1-end-unit*sum(w), *(unit*v for v in w), end]
            nu = [a+mass*v for a,v in zip(nu,conditional)]
        yield x,mu,y,nu


def ordinary(markets):
    rows = []
    for args in markets:
        trial = neighbor_search(*args)
        ref = trace(*args)
        row = dict(market=trial["market"], upper=trial["refined_upper"],
                   status=trial["status"], reference_status=ref["status"],
                   reused=trial.get("reused_equations",0),
                   remaining=trial.get("remaining_multiplicity_upper"),
                   verified=trial.get("critical_brackets",[]))
        if ref["status"] == "certified":
            true = [v for v in ref["candidate_points"] if v["critical"]]
            row["reference_types"] = [v["change"] for v in true]
            if trial["status"] == "certified":
                # Same zero may be bracketed slightly differently by the two solvers.
                assert len(true) == len(row["verified"])
                for event,br in zip(true,row["verified"]):
                    lo,hi = map(Q,event["bracket"])
                    a,b = map(Q,br)
                    assert max(a,lo) <= min(b,hi)
        rows.append(row)
    return rows


def score(x,z,H,p,order):
    def term(r):
        value = power(r,p)
        return product(value,logarithm(r)) if order else value
    s = product(z,point(1/H))
    return sub(term(abs_interval(sub(z,x))),
               add(product(sub(point(1),s),term(x)),product(s,term(sub(point(H),x)))))


def contact_block(c):
    cp = point(c)
    # Fixture construction defines the price implicitly. Hide its p certificate
    # from the search routine; use the existence theorem separately after localization.
    fold = certify_tile(cp,Q("1e-9"),Q("1e-6"))
    b = fold["b"]
    def locate(price):
        return stationary_cover(lambda lo,hi,j: difference(price,(lo,hi),cp,j))
    found = locate(b)
    assert len(found) == 1
    left,right = found[0]
    assert max(left,fold["p"][0]) <= min(right,fold["p"][1])
    assert difference(b,(left,right),cp,2)[0]>0
    heights = variations(b,cp)  # root multiplicity upper 2
    controls = []
    for price in (b[0]-Q("1e-7"), b[1]+Q("1e-7")):
        boxes = locate(point(price))
        assert not boxes
        controls.append(dict(rational_price=price, possible_touches=boxes))
    H = Q(c)+Q(".1")
    z = add(point(".1"), b)
    # Confirm the entire market reduces to the identified one-dimensional edge
    # after the highest-scoring row fills its capacity.
    margins = []
    for x in (point(".1"), point("1.1")):
        third = point("1.5")
        gap = hull([sub(score(third,z,H,p,0), score(x,z,H,p,0))
                    for p in slabs((Q(1),Q("1.5")),64)])
        slope = hull([sub(score(third,z,H,p,1), score(x,z,H,p,1))
                      for p in slabs((Q("1.5"),Q(2)),64)])
        assert gap[0]>0 and slope[1]<0
        margins.append([gap[0],slope[1]])
    threshold = tuple((H-Q("1.5"))/(3*(H-u)) for u in z)
    # Specify the donor and target by rational market probabilities, not by the
    # known threshold plus a signed offset. The target decisions use enclosures.
    capacity_checks = []
    for v in map(Q, (".050",".049",".043")):
        remainder = sub(point(v),threshold)
        hi = product(sub(point(".9"),product(z,point(v))),point(1/H))
        assert hi[0]>0 and 1-v-hi[1]>0
        if remainder[1] <= 0:
            verdict = "inactive"
        elif remainder[0] > 0:
            verdict = "touch"
        else:
            raise AssertionError("Capacity comparison undecided")
        capacity_checks.append(dict(v=v, remaining_mass=remainder, verdict=verdict))
    for x in (Q(".1"),Q("1.1")):
        assert min(x/(3*z[1]),(H-x)/(3*(H-z[0]))) > max(t["remaining_mass"][1] for t in capacity_checks)
    assert [t["verdict"] for t in capacity_checks] == ["touch","touch","inactive"]
    return dict(c=c, b=b, candidate=found, variation_heights=heights, multiplicity=2,
                threshold=threshold, score_checks=margins, capacity_checks=capacity_checks,
                rational_controls=controls, upper=2)


def verify_midpoint_fiber(key):
    x,mu,y,nu = load_market((EXAMPLES / f"discovery_{key}.json"),False)
    j = max(range(1,len(y)-1),key=nu.__getitem__)
    d = [Q(0)]*len(y)
    d[j] = -nu[j]/100
    d[-1] = -d[j]*(y[j]-y[0])/(y[-1]-y[0])
    d[0] = -d[j]-d[-1]
    data = [market_equalities(x,mu,y,[v+t*dv for v,dv in zip(nu,d)])[1] for t in range(3)]
    a = [row[:-1] for row in data[0]]
    assert all([row[:-1] for row in mat] == a for mat in data)
    rank = len(a)
    tested = 0
    for cols in combinations(range(len(a[0])),rank):
        submatrix = [[row[j] for j in cols]+[mat[i][-1] for mat in data] for i,row in enumerate(a)]
        reduced, pivots = reduce_rows(submatrix,rank)
        if len(pivots) < rank or any(row[-2]<0 for row in reduced):
            continue
        tested += 1
        assert all(row[-3]>=0 and row[-1]>=0 and row[-3]+row[-1]==2*row[-2] for row in reduced)
    assert tested
    return dict(market=key, donor_feasible_bases=tested, column_sets=comb(len(a[0]),rank))


def verify():
    old = ordinary([*cases(), *additional_cases()])
    fresh = ordinary(new_cases())
    blocks = [contact_block(c) for c in ("1.593","1.604","1.609")]
    crossing = neighbor_search(*load_market((EXAMPLES / "discovery_A.json"),False))
    assert crossing["critical_count"] == crossing["refined_upper"] == 1
    br = tuple(map(Q,crossing["critical_brackets"][0]))
    selected = sorted([br,blocks[0]["candidate"][0],blocks[1]["candidate"][0]])
    assert all(a[1]<b[0] for a,b in zip(selected,selected[1:]))
    upper = crossing["refined_upper"]+sum(v["upper"] for v in blocks[:2])
    used = 1+sum(v["multiplicity"] for v in blocks[:2])
    assert upper == used == 5
    hard_price = Q(".1449114988797")
    hard = neighbor_search(*standard_market(hard_price))
    assert hard["status"] == "certified" and hard["critical_count"] == 2
    assert hard["certified_close_pairs"] == 1
    return dict(previous=old, new=fresh, fold_blocks=blocks,
                midpoint_checks=[verify_midpoint_fiber(k) for k in "AD"],
                near_split_rational=dict(price_parameter=hard_price, result=hard),
                composite=dict(blocks=["A","1.593","1.604"], shifts=[0,10,20],
                               weights=["1/3"]*3, roots=selected, multiplicity_upper=upper,
                               charged=used, remaining=upper-used))


if __name__ == "__main__":
    print(json.dumps(verify(), default=str, indent=2))
