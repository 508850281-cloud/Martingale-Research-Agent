"""Check the complete marginal phase diagram on D's price supports."""
import json
from fractions import Fraction as Q
from itertools import combinations
from data_paths import EXAMPLES

from critical_agent_tool import load_market
from g02_search.discover_exponents import bounds, canonical, isolate, sign, square_move_bound
from g02_search.dual_exponents import payoff_terms, trace


def verify():
    x, mu, y, original_nu = load_market((EXAMPLES / "discovery_D.json"), False)
    assert x == [1, 2, 3] and y == [0, 1, 7]
    scores = [payoff_terms(((xi, 6), (abs(xi-1), -7), (7-xi, 1))) for xi in x]
    pairs = []
    roots = {}
    samples = list(map(Q, ("1.2", "1.5", "1.9")))
    for i, j in combinations(range(len(x)), 2):
        diff = payoff_terms((*scores[i], *((r, -c) for r, c in scores[j])))
        eq = canonical(diff)
        brackets, _ = isolate(eq)
        signs = [sign(bounds(diff, p, p)) for p in samples]
        pairs.append(dict(rows=[i+1, j+1], terms=diff, root_upper=square_move_bound(eq)["upper"],
                          signs=signs, brackets=brackets))
        roots[i, j] = brackets
    assert [v["root_upper"] for v in pairs] == [1, 1, 0]
    assert [v["signs"] for v in pairs] == [[1,-1,-1], [1,1,-1], [1,1,1]]
    first, = roots[0, 1]
    second, = roots[0, 2]
    assert samples[0] < first[0] <= first[1] < samples[1] < second[0] <= second[1] < samples[2]
    examples = []
    for weights in (mu, [Q(1, 7), Q(2, 7), Q(4, 7)]):
        cap = [m*(7-xi)/42 for xi, m in zip(x, weights)]
        total = sum(cap)
        low, high = cap[1], cap[0]+cap[1]
        residuals = [low/2, low, (low+high)/2, high, (high+total)/2]
        if weights == mu:
            residuals.append(original_nu[0]/6)
        for residual in residuals:
            nu = [6*residual, 7*(total-residual), 1-6*residual-7*(total-residual)]
            assert min(nu)>0 and sum(xi*m for xi,m in zip(x,weights)) == sum(v*p for v,p in zip(y,nu))
            expected = ([first] if residual < high else []) + ([second] if low < residual else [])
            result = trace(x, weights, y, nu)
            assert result["status"] == "certified"
            found = [tuple(map(Q, e["bracket"])) for e in result["candidate_points"] if e["critical"]]
            assert expected == found
            examples.append(dict(mu=weights, nu=nu, R=residual, thresholds=[low, high], roots=found))
    return dict(scores=pairs, samples=samples, trace_checks=examples)


if __name__ == "__main__":
    print(json.dumps(verify(), default=str, indent=2))
