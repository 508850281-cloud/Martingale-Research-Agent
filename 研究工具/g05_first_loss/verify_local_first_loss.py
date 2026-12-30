"""Check directional stop certificates against market-wide references and replay safe tiles."""
import json
from fractions import Fraction as Q
from data_paths import EXAMPLES, RESULTS, output_file

from critical_agent_tool import load_market
from g02_search.discover_exponents import ROOT_WIDTH, bounds
from g02_search.dual_exponents import FiniteMarket, payoff_terms
from g05_first_loss.local_first_loss import assess_local, curvature_upper, extremum_bound, precise_point, safe_on_tile, search_side
from g05_first_loss.model_first_loss import first_loss, odd_sign_terms
from g05_first_loss.verify_model_first_loss import market, overlaps
from g04_bounds.verify_optimal_tangency import standard_market


def check_report(report, expected):
    """Recheck each safe tile on all directions, and every strict witness on its raw gain."""
    x, y = (list(map(Q,report["market"][key])) for key in ("x","y"))
    radii = [abs(xi-yj) for xi in x for yj in y]
    raw = [payoff_terms(zip(radii, map(Q,d))) for d in report["directions"]]
    reduced = [odd_sign_terms(f, Q(2)) or f for f in raw if f]
    anchor = Q(report["anchor"])
    assert set(report["interval"]) == set(expected)
    for s,out in report["interval"].items():
        travel = 1 if s == "right" else -1
        cursor = anchor
        for v in map(Q,out["safe_tiles"]):
            assert travel*(v-cursor) > 0
            for f in reduced:
                if not safe_on_tile(f,cursor,v):
                    cert = extremum_bound(f,cursor,v)
                    assert cert is not None and cert[1] <= 0
            cursor = v
        assert cursor == Q(out["safe_through"])
        want = expected[s]
        if want is None:
            assert out["status"] == "proof_needed"
            assert Q(out["unresolved_tile"][0]) == cursor
            continue
        assert out["status"] == "certified"
        a,b = map(Q,out["bracket"])
        assert 0 <= b-a <= ROOT_WIDTH and overlaps((a,b), want)
        if out["domain_end"]:
            assert cursor == a == b == (2 if travel == 1 else 1)
        else:
            assert cursor == (a if travel == 1 else b)
            if out["witness_kind"] == "strict_gain":
                p = Q(out["witness_p"])
                idx = out["witness_direction"]
                assert p == (b if travel == 1 else a)
                assert bounds(raw[idx],p,p)[0] > 0 or precise_point(raw[idx],p)[0][0] > 0
                assert idx in out["possible_first_improving_directions"]


def verify():
    records = []
    one, two = (Q(1),Q(1)), (Q(2),Q(2))
    for key in "ABCDEF":
        ref = json.loads((RESULTS / "g02_search" / f"trace_{key}_result.json").read_text(encoding="utf-8-sig"))
        assert ref["status"] == "certified"
        cuts = [one]+[tuple(map(Q,e["bracket"])) for e in ref["candidate_points"] if e["critical"]]+[two]
        for lo,hi in zip(cuts,cuts[1:]):
            report = first_loss(*market(key), (lo[1]+hi[0])/2, local_side="both")
            check_report(report, {"left":lo, "right":hi})
            records.append(dict(market=key,report=report))
    old = json.loads((RESULTS / "g04_bounds" / "neighbor_search_results.json").read_text(encoding="utf-8"))
    pair = [tuple(map(Q,b)) for b in old["near_split_rational"]["result"]["critical_brackets"]]
    cuts = [one,*pair,two]
    narrow = []
    m = standard_market(Q(".1449114988797"))
    for i,p in enumerate(("1.2","1.32477969","1.5")):
        r = first_loss(*m,p,local_side="both")
        check_report(r, {"left":cuts[i], "right":cuts[i+1]})
        narrow.append(r)
    assert narrow[0]["table"] == narrow[2]["table"] != narrow[1]["table"]

    combined = load_market((EXAMPLES / "first_loss_near_contact.json"),False)
    alpha = tuple(map(Q,json.loads((RESULTS / "g02_search" / "discovery_A_result.json").read_text())["critical_points"][0]["bracket"]))
    legacy = first_loss(*combined,"1.9")
    assert legacy["status"] == "proof_needed" and "Root isolation unresolved" in legacy["reason"]
    above = first_loss(*combined,"1.9",local_side="both")
    check_report(above, {"left":alpha,"right":two})
    assert Q(above["interval"]["left"]["examined_to"]) > Q("1.34")
    below = first_loss(*combined,"1.5",local_side="both")
    check_report(below, {"left":one,"right":alpha})
    assert any(Q(e["gain_upper"]) < 0 for e in below["interval"]["left"]["extrema"])
    basic = assess_local(FiniteMarket(*combined), list(map(Q,below["table"])), Q("1.5"),
                         Q(2), "both", precise_extrema=False)
    check_report(basic, {"left":None,"right":alpha})
    assert Q("1.31") < Q(basic["interval"]["left"]["safe_through"]) < Q("1.34")
    right = first_loss(*combined,"1.5",below["table"],local_side="right")
    assert right["status"] == "certified" and right["interval"] == {"right":below["interval"]["right"]}

    # Perturb the difficult block's price by exactly 10^-76, recalibrating its marginals.
    block = standard_market(combined[2][-2]-Q("10.1")-Q(1,10**76))
    a_market = market("A")
    perturbed = tuple(a_market[i]+[10+y for y in block[i]] if i in (0,2)
                      else [v/2 for v in a_market[i]+block[i]] for i in range(4))
    flips = [first_loss(*perturbed,p,local_side=s) for p,s in (("1.2","right"),("1.5","left"))]
    fine_brackets = []
    for r,s in zip(flips,("right","left")):
        out = r["interval"][s]
        assert out["status"] == "certified" and out["witness_kind"] == "strict_gain"
        assert 0 < Q(out["normalized_gain_lower"]) < Q(1,10**70)
        check_report(r,{s:(Q("1.31"),Q("1.34"))})
        # On the already certified bracket, strict concavity and opposite signs
        # single out one crossing of this direction. Other directions stay safe
        # if the local certificate excludes them (or recheck them on this tile).
        u,v = Q(out["safe_through"]), Q(out["witness_p"])
        radii = [abs(x-y) for x in perturbed[0] for y in perturbed[2]]
        dirs = [payoff_terms(zip(radii,map(Q,d))) for d in r["directions"]]
        idx = out["witness_direction"]
        f = dirs[idx]
        assert all(not g or safe_on_tile(g,u,v) for j,g in enumerate(dirs) if j != idx)
        assert curvature_upper(f,min(u,v),max(u,v)) < 0 and precise_point(f,u)[0][1] < 0
        while abs(v-u) > Q(1,10**42):
            m = (u+v)/2
            low,high = precise_point(f,m)[0]
            if low > 0:
                v = m
            else:
                assert high < 0
                u = m
        fine_brackets.append(list(map(str,sorted((u,v)))))
    assert flips[0]["table"] == flips[1]["table"]
    assert Q(fine_brackets[0][1]) < Q(fine_brackets[1][0])
    # Same incumbent is optimal at both outside anchors and loses strictly in between.
    assert all(Q("1.31") < Q(r["interval"][s]["witness_p"]) < Q("1.34")
               for r,s in zip(flips,("right","left")))

    # z=2^p. A double zero of -(4-z)(z-3)^2 cannot end the interval.
    # A cubic zero of (4-z)(z-3)^3 must end it on increasing p.
    algebra = []
    for coeff in ((-36,33,-10,1),(-108,135,-63,13,-1)):
        raw = tuple((Q(2)**i,Q(c)) for i,c in enumerate(coeff))
        groups = [(raw,odd_sign_terms(raw,Q(2)),[0])]
        r = search_side(groups,Q("1.2"),"right")
        assert r["status"] == "certified"
        if coeff[0] == -36:
            assert r["domain_end"]
        else:
            assert not r["domain_end"]
            a,b = map(Q,r["bracket"])
            assert bounds(((Q(2),Q(1)),),a,a)[1] <= 3 <= bounds(((Q(2),Q(1)),),b,b)[0]
        algebra.append(r)
    return dict(historical=records, close_switches=narrow, geometric_controls=algebra,
                combined=dict(legacy={k:legacy[k] for k in ("status","reason")},
                              anchor_above=above,anchor_below=below,basic_arithmetic=basic,only_right=right),
                last_digit_perturbation=flips, refined_perturbation_brackets=fine_brackets)


if __name__ == "__main__":
    result = verify()
    path = output_file("local_first_loss_results.json")
    path.write_text(json.dumps(result,indent=2),encoding="utf-8")
    print(f"Passed: {len(result['historical'])} historical regions, three close-switch anchors, "
          f"two algebraic controls and the combined market. {path}")
