"""Reproduce first-loss checks using earlier global certificates and exact direction tests."""
import json
from fractions import Fraction as Q
from data_paths import EXAMPLES, RESULTS, output_file

from critical_agent_tool import load_market
from g02_search.discover_exponents import geometry
from g02_search.dual_exponents import FiniteMarket
from g05_first_loss.model_first_loss import feasible_directions, first_loss, sign_chart, step_to_boundary
from g04_bounds.verify_optimal_tangency import standard_market, verify as verify_fold


def market(key):
    return load_market((EXAMPLES / f"discovery_{key}.json"), False)


def bracket(report, side):
    return tuple(map(Q, report["interval"][side]["bracket"]))


def overlaps(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def verify():
    sample_results = []
    for key in "ABCDEF":
        reference = json.loads((RESULTS / "g02_search" / f"trace_{key}_result.json").read_text(encoding="utf-8-sig"))
        assert reference["status"] == "certified"
        cuts = [(Q(1), Q(1))]
        cuts += [tuple(map(Q, e["bracket"])) for e in reference["candidate_points"] if e["critical"]]
        cuts.append((Q(2), Q(2)))
        for left, right in zip(cuts, cuts[1:]):
            p = (left[1]+right[0])/2
            report = first_loss(*market(key), p)
            assert report["status"] == "certified", report
            assert overlaps(bracket(report, "left"), left) and overlaps(bracket(report, "right"), right)
            sample_results.append(dict(key=key, report=report))
    # Compare local rays against the entire graph in small, sometimes degenerate markets.
    checked_vertices = 0
    for key in "ABCD":
        data = market(key)
        fm = FiniteMarket(*data)
        _, vertices, edges = geometry(*data)
        for i, table in enumerate(vertices):
            actual = {tuple(step_to_boundary(table, d)) for d in feasible_directions(fm, table)}
            expected = {vertices[v if i==u else u] for u,v in edges if i in (u,v)}
            assert expected == actual
            checked_vertices += 1
    data = market("D")
    _, vertices, _ = geometry(*data)
    centre = [(a+b)/2 for a,b in zip(vertices[2], vertices[5])]
    rejected = first_loss(*data, "1.5", centre)
    assert rejected["status"] == "not_optimal_at_anchor"
    # Persistent ties: this nonvertex is optimal everywhere.
    data = list(map(lambda seq: list(map(Q,seq)), ([1,3],["1/2","1/2"],[0,2,4],["1/3"]*3)))
    _, vertices, _ = geometry(*data)
    centre = [sum(col)/len(vertices) for col in zip(*vertices)]
    tie = first_loss(*data, "1.5", centre)
    assert tie["status"] == "certified" and all(tie["interval"][s]["domain_end"] for s in ("left","right"))

    hard = standard_market(Q(".1449114988797"))
    old = json.loads((RESULTS / "g04_bounds" / "neighbor_search_results.json").read_text(encoding="utf-8-sig"))
    roots = [tuple(map(Q, v)) for v in old["near_split_rational"]["result"]["critical_brackets"]]
    narrow = [first_loss(*hard, p) for p in ("1.2","1.32477969","1.5")]
    assert all(r["status"] == "certified" for r in narrow)
    assert narrow[0]["table"] == narrow[2]["table"] != narrow[1]["table"]
    for i, r in enumerate(narrow):
        assert overlaps(bracket(r, "left"), ([(Q(1),Q(1))]+roots)[i])
        assert overlaps(bracket(r, "right"), (roots+[(Q(2),Q(2))])[i])
    explicitly_rejected = first_loss(*hard, "1.32477969", narrow[0]["table"])
    assert explicitly_rejected["status"] == "not_optimal_at_anchor"
    assert explicitly_rejected["strictly_better_table"] == narrow[1]["table"]

    # Recheck the implicit b* theorem, including its two-root bound for every b.
    # Its minimum at b* is exactly zero by the parameter argument, not by rounding.
    fold = verify_fold()
    assert fold["endpoint_line_upper"] == [2,2]
    # Exercise sign algebra: (4-z)(z-3)^2, and (4-z)(z-3)^3, z=2^p.
    algebra = []
    for coeff, expected in [((36,-33,10,-1),[1]), ((-108,135,-63,13,-1),[-1,1])]:
        bounds_, signs, method = sign_chart(tuple((Q(2)**i,Q(v)) for i,v in enumerate(coeff)), Q(2))
        assert signs == expected and method == "odd_polynomial"
        algebra.append(dict(coefficients=coeff,bounds=bounds_,signs=signs))
    return dict(markets=sample_results, exact_neighbour_sets=checked_vertices, persistent_tie=tie,
                nonvertex_rejection=rejected, close_switches=narrow, explicit_anchor_check=explicitly_rejected,
                polynomial_controls=algebra, implicit_contact=dict(parameter=fold["parameter"],
                strict_curvature=fold["local_second_derivative_range"],
                scope="Implicit fold theorem at b*: the same endpoint remains optimal on (1,2)."))


if __name__ == "__main__":
    path = output_file("model_first_loss_results.json")
    result = verify()
    path.write_text(json.dumps(result, default=str, indent=2), encoding="utf-8")
    print(f"{len(result['markets'])} market regions, {result['exact_neighbour_sets']} vertex neighbourhoods, "
          f"close switches, contact controls and nonvertex checks passed. {path}")
