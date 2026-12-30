"""Recheck discovery output with exact constraints and a floating-point LP."""
import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from critical_agent_tool import load_market, solve_lp


def verify_trace(x, mu, y, nu, report):
    shape = (len(x), len(y))
    radii = abs(np.array(x, dtype=object)[:, None] - np.array(y, dtype=object))

    def feasible(raw):
        v = np.array(list(map(Q, raw)), dtype=object).reshape(shape)
        assert (v >= 0).all() and (v.sum(axis=1) == mu).all()
        assert (v.sum(axis=0) == nu).all() and (v @ np.array(y) == np.array(mu)*x).all()
        return v.astype(float)

    plans = [feasible(b["vertex"]) for b in report["bases"]]
    events = report["candidate_points"]
    assert report["critical_count"] == sum(e["critical"] for e in events)
    assert len(report["regions"]) == len(events)+1
    checks = [(Q(r["sample"]), [plans[r["basis"]]]) for r in report["regions"]]
    for e in events:
        witnesses = [feasible(v) for v in e["feasible_witnesses"]]
        supported = {j for v in e["feasible_witnesses"] for j, val in enumerate(v) if Q(val)}
        assert supported == set(e["active"]) and supported <= set(e["tight"])
        checks.append((sum(map(Q, e["bracket"]))/2, witnesses))
    for p, witnesses in checks:
        costs = radii.astype(float)**float(p)
        best = (solve_lp(x, mu, y, nu, p)*costs).sum()
        for w in witnesses:
            np.testing.assert_allclose((w*costs).sum(), best, atol=1e-8, rtol=0)
    return {"exact_feasible_bases": len(plans), "LP_checks": len(checks),
            "critical_count": report["critical_count"], "objective_tolerance": 1e-8}


def verify(input_file, result_file):
    x, mu, y, nu = load_market(input_file, require_interval=False)
    report = json.loads(result_file.read_text(encoding="utf-8-sig"))
    assert report["status"] == "certified"
    assert report["market"] == {k: list(map(str, v)) for k, v in
                                (("x", x), ("mu", mu), ("y", y), ("nu", nu))}
    if "bases" in report:
        return verify_trace(x, mu, y, nu, report)
    vertices = []
    for raw in report["vertices"]:
        v = np.array(list(map(Q, raw)), dtype=object).reshape(len(x), len(y))
        assert (v >= 0).all() and (v.sum(axis=1) == mu).all()
        assert (v.sum(axis=0) == nu).all()
        assert (v @ np.array(y) == [a*b for a, b in zip(mu, x)]).all()
        vertices.append(v.astype(float))
    distances = abs(np.array(x, dtype=float)[:, None] - np.array(y, dtype=float))
    probes = [Q("1.01"), Q("1.25"), Q("1.50"), Q("1.75"), Q("1.99")]
    regions = report["open_regions_left_to_right"]
    roots = report["critical_points"]
    assert len(roots) == report["critical_count"] == len(regions)-1
    brackets = [tuple(map(Q, root["bracket"])) for root in roots]
    checks = [(Q(region["p"]), region["optimal_vertices"]) for region in regions]
    for p in probes:
        if not any(a <= p <= b for a, b in brackets):
            checks.append((p, regions[sum(p > b for a, b in brackets)]["optimal_vertices"]))
    checks += [(sum(bracket)/2, root["optimal_vertices"]) for bracket, root in zip(brackets, roots)]
    for p, ids in checks:
        payoff = distances ** float(p)
        best = (solve_lp(x, mu, y, nu, p)*payoff).sum()
        for i in ids:
            np.testing.assert_allclose((vertices[i]*payoff).sum(), best, rtol=0, atol=1e-8)
    return {"exact_feasible_vertices": len(vertices), "LP_checks": len(checks),
            "near_root_objective_tolerance": 1e-8}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("result", type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.input, args.result)))
