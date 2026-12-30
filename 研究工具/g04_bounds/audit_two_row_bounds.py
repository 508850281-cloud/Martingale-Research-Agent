"""Compare pre-root upper bounds and certified counts on a fixed stress-test grid."""
import json
import argparse
from fractions import Fraction as Q
from itertools import combinations
from data_paths import RESULTS

from g04_bounds.two_row_bound import two_row_bound
from g02_search.dual_exponents import trace


def cases():
    for support in ((0, 1, 2, 4, 6, 9), (0, 1, 3, 5, 7, 10, 12), tuple(range(13))):
        y = list(map(Q, support))
        cap_high = sum(y[1:-1])
        cap_low = sum(y[-1]-j for j in y[1:-1])
        for first, second in combinations((1, 2, 4, 6), 2):
            x = list(map(Q, (first, second)))
            # Both conditional rows use the same interior masses. Their two
            # endpoint masses then enforce the row means first and second.
            limit = min(x[0]/cap_high, (y[-1]-x[1])/cap_low)
            for fraction in (Q(1, 4), Q(3, 4)):
                mass = fraction*limit
                last = (sum(x)/2-mass*cap_high)/y[-1]
                nu = [1-(len(y)-2)*mass-last, *([mass]*(len(y)-2)), last]
                yield x, [Q(1, 2)]*2, y, nu


def audit():
    rows = []
    for x, mu, y, nu in cases():
        result = two_row_bound(x, mu, y, nu)
        row = {k: result[k] for k in ("market", "before_mass_filter", "after_mass_filter", "status")}
        if result["status"] == "certified":
            row["count"] = result["critical_count"]
            row["gap"] = result["after_mass_filter"]-row["count"]
            assert row["gap"] >= 0
        else:
            row["reason"] = result["reason"]
        rows.append(row)
    return rows


def additional_cases():
    # Construct each conditional distribution first, so martingale compatibility is exact.
    for support in ((0, 1, 3, 6, 8, 10), (0, 2, 5, 7, 9, 11),
                    (0, 1, 2, 4, 6, 9), (0, 1, 2, 5, 7, 11)):
        y = list(map(Q, support))
        for first, second in ((1, 4), (2, 6), (4, 6), (1, 2)):
            x = list(map(Q, (first, second)))
            rows = []
            for i, xi in enumerate(x):
                weights = [Q(j if i == 0 else len(y)-1-j) for j in range(1, len(y)-1)]
                high = sum(w*z for w, z in zip(weights, y[1:-1]))
                low = sum(w*(y[-1]-z) for w, z in zip(weights, y[1:-1]))
                unit = min(xi/high, (y[-1]-xi)/low)/2
                last = (xi-unit*high)/y[-1]
                rows.append([1-last-unit*sum(weights), *(unit*w for w in weights), last])
            for mass in (Q(1, 3), Q(3, 5)):
                mu = [mass, 1-mass]
                nu = [mass*a+(1-mass)*b for a,b in zip(*rows)]
                yield x, mu, y, nu


def refined_audit():
    baseline = json.loads((RESULTS / "g04_bounds" / "two_row_bound_audit.json").read_text(
        encoding="utf-8-sig"))
    rows = []
    markets = list(cases())
    assert len(baseline) == len(markets)
    for n, market in enumerate(markets + list(additional_cases())):
        report = two_row_bound(*market, bound_only=True)
        row = {key: report[key] for key in ("market", "after_mass_filter",
                                             "after_monotonicity", "refined_upper")}
        assert report["root_equations_isolated"] == 0
        assert row["refined_upper"] <= row["after_monotonicity"] <= row["after_mass_filter"]
        historic = n < len(markets)
        if historic:
            old = baseline[n]
            assert row["market"] == old["market"] and row["after_mass_filter"] == old["after_mass_filter"]
            assert old["status"] == "certified"
            row["count"] = old["count"]
        if not historic or row["refined_upper"] < row["after_mass_filter"]:
            independent = trace(*market)
            row["trace_status"] = independent["status"]
            if independent["status"] == "certified":
                points = [p["bracket"] for p in independent["candidate_points"] if p["critical"]]
                row["trace_brackets"] = points
                if historic:
                    assert len(points) == row["count"]
                row["count"] = len(points)
            else:
                row["trace_reason"] = independent.get("reason")
        if "count" in row:
            assert row["count"] <= row["refined_upper"]
        if row["after_mass_filter"] > row["refined_upper"]:
            row["exclusions"] = [g for g in report["groups"] if "no_root_certificate" in g
                                 or ("refined_screens" in g and
                                     not any(s["interior"] for s in g["refined_screens"]))]
        rows.append(row)
    return dict(previous_grid=rows[:len(markets)], additional_grid=rows[len(markets):])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refined", action="store_true")
    print(json.dumps(refined_audit() if parser.parse_args().refined else audit(), indent=2))
