"""Reproduce and replay interval AM/GM tests, including a continuous true-contact family."""
import argparse
import json
from fractions import Fraction as Q
from data_paths import EXAMPLES, RESULTS, output_file

from g06_schedule.amgm_certificate import (interval_cover, lower_signomial, market_interval, normalized_tangent,
                              verify_cover)
from critical_agent_tool import load_market
from g02_search.dual_exponents import FiniteMarket, payoff_terms
from g05_first_loss.local_first_loss import precise_point
from g05_first_loss.model_first_loss import feasible_directions, step_to_boundary
from g04_bounds.verify_optimal_tangency import hull, neg, point, slabs, standard_market, sub
from g04_bounds.verify_tangency_continuation import certify_tile

PATH = (RESULTS / "g06_schedule" / "amgm_results.json")
WINDOW = (Q("1.31"),Q("1.34"))
DOMAIN = (Q(1),Q(2))
RANGE = (Q("1.59"),Q("1.61"))
MARGIN = Q(1,32)


def box_terms(b,c):
    a,one = point("-.1"),point(1)
    return [(neg(a),sub(b,c)),(b,sub(c,a)),(sub(c,one),sub(b,a)),
            (sub(one,b),sub(a,c)),(sub(one,a),sub(c,b)),(c,neg(sub(b,a)))]


def third_minorant(box, margin):
    return payoff_terms([*lower_signomial(box,3,-1),(Q(1),-margin)])


def cover_replay(eq, interval, cert):
    assert cert["status"] == "certified_nonnegative"
    cursor = interval[0]
    for tile in cert["tiles"]:
        a,b = map(Q,tile["interval"])
        assert a == cursor < b <= interval[1] and verify_cover(eq,a,b,tile["blocks"])
        cursor = b
    assert cursor == interval[1]


def controls():
    stable = load_market((EXAMPLES / "first_loss_near_contact.json"),False)
    block = standard_market(stable[2][-2]-Q("10.1")-Q(1,10**76))
    base = load_market((EXAMPLES / "discovery_A.json"),False)
    flips = tuple(base[i]+[10+y for y in block[i]] if i in (0,2)
                  else [v/2 for v in base[i]+block[i]] for i in range(4))
    return stable,flips


def verify_family_tile(b,c):
    # Both choices for the one middle column are feasible for all prices in the box.
    for beta in b:
        for gamma in c:
            z,H = beta+Q(".1"),gamma+Q(".1")
            for x in (Q(".1"),Q("1.1")):
                for middle in (Q(0),Q(1,20)):
                    high_num = x/2-z*middle
                    low_num = H*(Q(1,2)-middle)-high_num
                    assert min(low_num,high_num) > 0


def build():
    family = []
    for c in slabs(RANGE,32):
        anchor = certify_tile(c)
        b = anchor["b"]
        verify_family_tile(b,c)
        cert = interval_cover(third_minorant(box_terms(b,c),MARGIN),*DOMAIN)
        cover_replay(third_minorant(box_terms(b,c),MARGIN),DOMAIN,cert)
        family.append(dict(anchor=anchor, derivative_cover=cert))
    b_hull = hull([t["anchor"]["b"] for t in family])
    pooled = interval_cover(third_minorant(box_terms(b_hull,RANGE),MARGIN),*DOMAIN)
    assert pooled["status"] == "proof_needed"
    # Probe the unsplit raw signomial on a tight implicit parameter box. A failed
    # numerical proposal alone is not the impossibility proof for the exact root.
    anchor = certify_tile(point("1.6"),Q("1e-9"),Q("1e-6"))
    raw = interval_cover(lower_signomial(box_terms(anchor["b"],anchor["c"])),*WINDOW,max_depth=0)
    assert raw["status"] == "proof_needed"
    markets = []
    for m in controls():
        # Starting table proposed outside the difficult window. No stationary
        # point, competing direction, or stored sign verdict is given to the tool.
        table = FiniteMarket(*m).propose_basis(Q("1.5"))[1]
        markets.append(market_interval(*m,WINDOW,[table]))
    return dict(family=family, margin=str(MARGIN), pooled_parameter_box=pooled,
                direct_implicit_box=dict(anchor=anchor, result=raw),markets=markets)


def replay(data):
    cursor = RANGE[0]
    for tile in data["family"]:
        anchor = tile["anchor"]
        b,c,p = [tuple(map(Q,anchor[k])) for k in ("b","c","p")]
        assert c[0] == cursor < c[1] and 1 < p[0] < p[1] < 2
        # Rebuild the existence certificate from market parameters, independently
        # of all stored LP allocations and of any lower bound for the gain.
        fresh = certify_tile(c)
        assert (fresh["b"],fresh["p"]) == (b,p)
        verify_family_tile(b,c)
        cover_replay(third_minorant(box_terms(b,c),MARGIN),DOMAIN,tile["derivative_cover"])
        cursor = c[1]
    assert cursor == RANGE[1] and Q(data["margin"]) == MARGIN
    for m,r,expected in zip(controls(),data["markets"],("certified_optimal","refuted"),strict=True):
        assert r["status"] == expected
        q = list(map(Q,r["table"]))
        fm = FiniteMarket(*m)
        directions = list(feasible_directions(fm,q))
        checks = r["direction_checks"]
        assert len(checks) == len(directions)
        for d,item in zip(directions,checks,strict=True):
            assert list(map(Q,item["direction"])) == d
            other = step_to_boundary(q,d)
            assert list(map(Q,item["competitor"])) == other
            f = payoff_terms(zip(fm.r,(x-y for x,y in zip(q,other))))
            cert = item["check"]
            assert tuple((Q(a),Q(b)) for a,b in cert["terms"]) == f
            if cert["status"] == "refuted":
                witness = cert["negative_witness"]
                p = Q(witness["p"])
                assert WINDOW[0] <= p <= WINDOW[1]
                assert precise_point(f,p)[0][1] <= Q(witness["gain_upper"]) < 0
            elif cert["method"] == "curvature_after_endpoint_zero":
                assert sum(c*r*r for r,c in f) == 0
                margin = Q(cert["third_margin"])
                assert margin > 0
                box = [(point(r),point(c)) for r,c in f]
                cover_replay(third_minorant(box,margin),DOMAIN,cert["derivative_cover"])
                s = Q(cert["probe"])
                assert 1 <= s < 2
                assert normalized_tangent(f,s,margin) == Q(cert["normalized_lower"]) > 0
            else:
                cover_replay(f,WINDOW,cert)
    # Reject a corrupted certificate, including at exact equality.
    f = ((Q(1),Q(9)),(Q(2),Q(-6)),(Q(4),Q(1)))
    example = interval_cover(f,*DOMAIN)
    cover_replay(f,DOMAIN,example)
    broken = [dict(block) for block in example["tiles"][0]["blocks"]]
    broken[0]["multiplier"] = str(Q(broken[0]["multiplier"])/2)
    assert not verify_cover(f,*DOMAIN,broken)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay",action="store_true")
    args = parser.parse_args()
    if args.replay:
        replay(json.loads(PATH.read_text(encoding="utf-8")))
    else:
        results = build()
        serialized = json.dumps(results,default=str,indent=2)
        replay(json.loads(serialized))
        output_file(PATH.name).write_text(serialized, encoding="utf-8")
    print("Verified the continuous contact family, both control markets, and the corrupted proof control.")
