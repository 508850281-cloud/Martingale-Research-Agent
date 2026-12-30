"""Compare the two global optimality certificates with independent market results."""
import json
from fractions import Fraction as Q
from data_paths import EXAMPLES, RESULTS

from critical_agent_tool import load_market
from g02_search.dual_exponents import trace
from g03_optimality.support_optimality import check_support
from g04_bounds.two_row_bound import two_row_bound


def market(key):
    return load_market((EXAMPLES / f"discovery_{key}.json"), False)


def check_lines():
    reports = {}
    for key in ("A", "B", "C", "G", "boundary"):
        args = market("A" if key == "boundary" else key)
        if key == "boundary":
            args = (*args[:3], list(map(Q, ["7/20", "1/4", "1/4", "3/20"])))
        lines = two_row_bound(*args)
        reference = trace(*args)
        assert lines["status"] == reference["status"] == "certified"
        brackets = [e["bracket"] for e in reference["candidate_points"] if e["critical"]]
        assert lines["critical_brackets"] == brackets
        reports[key] = lines
    assert reports["boundary"]["groups"][0]["pre_root_screens"][0]["feasible"]
    assert reports["boundary"]["critical_count"] == 0
    return reports


def check_models():
    checks = []
    for key in "ABCD":
        args = market(key)
        reference = json.loads((RESULTS / "g02_search" / f"discovery_{key}_result.json").read_text(encoding="utf-8-sig"))
        for eq in reference["comparisons"]:
            for root in eq["roots"]:
                for edge in root["edge_checks"]:
                    plans = [reference["vertices"][i] for i in edge["edge"]]
                    result = check_support(*args, list(map(Q, root["bracket"])), eq["terms"], plans)
                    assert result["status"] == "certified" and result["globally_optimal"] == edge["critical"]
                    assert result["distinct_amplitudes"]
                    checks.append(dict(market=key, edge=edge["edge"], **result))
    f = json.loads((RESULTS / "g02_search" / "trace_F_result.json").read_text(encoding="utf-8-sig"))
    event, = f["candidate_points"]
    result = check_support(*market("F"), list(map(Q, event["bracket"])), event["equation"],
                           [b["vertex"] for b in f["bases"]])
    assert result["witnesses_critical"] and result["free_potentials"] == 0
    checks.append(dict(market="F", **result))
    # Degenerate supports leave free dual coefficients after the support equalities.
    bracket = [Q("1.76"), Q("1.78")]
    terms = [[1, 9], [2, -4], [3, -1], [4, 1]]
    x, mu = list(map(Q, (1, 2))), [Q(1, 2)]*2
    identity = check_support(x, mu, x, mu, bracket, terms, [["1/2", 0, 0, "1/2"]])
    assert identity["free_potentials"] == 2 and identity["globally_optimal"]
    assert not identity["witnesses_critical"]
    ref = json.loads((RESULTS / "g02_search" / "discovery_A_result.json").read_text(encoding="utf-8-sig"))
    rejected = check_support(*market("A"), bracket, terms, [ref["vertices"][0]])
    assert rejected["free_potentials"] == 1 and not rejected["globally_optimal"]
    checks.extend((dict(market="identity", **identity), dict(market="A/vertex0", **rejected)))
    return checks


if __name__ == "__main__":
    print(json.dumps(dict(lines=check_lines(), supports=check_models()), indent=2))
