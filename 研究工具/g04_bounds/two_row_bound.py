"""Global critical-point screening by residual mass and moment in a two-row market."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from g02_search.discover_exponents import ProofGap, bounds, canonical, isolate, sign, square_move_bound
from g02_search.dual_exponents import at_root, payoff_terms
from g04_bounds.stationary_cover import certify_split, equation_cover


def triple_difference(x, y, triple):
    i, j, l = triple
    weights = ((i, y[j]-y[l]), (j, y[l]-y[i]), (l, y[i]-y[j]))
    return payoff_terms((abs(y[k]-xi), weight*row_sign) for k, weight in weights
                        for xi, row_sign in zip(x, (1, -1)))


def fill_moment(y, nu, indices, mass):
    total = Q(0)
    for j in indices:
        take = min(mass, nu[j])
        total += take*y[j]
        mass -= take
        if not mass:
            break
    return total


def capacity(x1, mu1, y, nu, signs):
    # Unknown signs are relaxed as free. Failure still excludes this triple.
    above = [j for j, s in enumerate(signs) if s == 1]
    free = [j for j, s in enumerate(signs) if s in (0, None)]
    mass = mu1-sum(nu[j] for j in above)
    moment = mu1*x1-sum(nu[j]*y[j] for j in above)
    total = sum(nu[j] for j in free)
    lo = hi = None
    if 0 <= mass <= total:
        lo = fill_moment(y, nu, free, mass)
        hi = fill_moment(y, nu, reversed(free), mass)
    interior = lo is not None and 0 < mass < total and lo < moment < hi
    feasible = lo is not None and lo <= moment <= hi
    return dict(above=above, free_or_relaxed=free, unresolved=signs.count(None),
                mass=str(mass), moment=str(moment), capacity=str(total),
                min_moment=None if lo is None else str(lo),
                max_moment=None if hi is None else str(hi),
                feasible=feasible, interior=interior)


@lru_cache(maxsize=2048)
def monotonicity_certificate(eq):
    """All triple differences vanish at 2. A strictly monotone rescaling has no earlier zero."""
    scales = dict.fromkeys((eq[-2][0], eq[len(eq)//2][0]))
    for scale in scales:
        terms = tuple((r/scale, c) for r, c in eq)
        for pieces in (1, 2, 4, 8):
            slabs = [bounds(terms, 1+Q(i, pieces), 1+Q(i+1, pieces), derivative=True)
                     for i in range(pieces)]
            enclosure = min(lo for lo, _ in slabs), max(hi for _, hi in slabs)
            if sign(enclosure) in (-1, 1):
                return dict(scale=str(scale), pieces=pieces,
                            derivative_range=list(map(str, enclosure)))
    return None


@lru_cache(maxsize=4096)
def conditional_sign(terms, eq):
    """Certify the sign of terms on all zeros of eq by cancelling one shared amplitude."""
    coefficients = dict(terms)
    ratios = dict.fromkeys(coefficients[r]/c for r, c in eq if r in coefficients)
    for factor in ratios:
        remainder = payoff_terms((*terms, *((r, -factor*c) for r, c in eq)))
        if not remainder:
            return 0, dict(factor=str(factor), remainder=[])
        if square_move_bound(remainder)["upper"] == 0:
            s = sign(bounds(remainder, Q(3, 2), Q(3, 2)))
            if s in (-1, 1):
                return s, dict(factor=str(factor), sign=s,
                               remainder=[[str(r), str(c)] for r, c in remainder])
    return None, None


def two_row_bound(x, mu, y, nu, *, bound_only=False, known_roots=None):
    if len(x) != 2:
        return dict(status="proof_needed", reason="This capacity test requires two initial prices.")
    records = {}
    groups = defaultdict(list)
    upper = {}
    fixed_sign = {}
    for triple in combinations(range(len(y)), 3):
        terms = triple_difference(x, y, triple)
        eq = canonical(terms)
        records[triple] = (terms, eq)
        if eq:
            groups[eq].append(triple)
            if eq not in upper:
                upper[eq] = square_move_bound(eq)["upper"]
            if not upper[eq]:
                fixed_sign[triple] = sign(bounds(terms, Q(3, 2), Q(3, 2)))

    def test(triple, eq, bracket=None, conditional=False):
        i, _, l = triple
        signs = []
        proofs = []
        for j in range(len(y)):
            if j in (i, l):
                signs.append(0)
                continue
            key = tuple(sorted((i, j, l)))
            f, other = records[key]
            if not f or other == eq:
                s = 0
            elif key in fixed_sign and fixed_sign[key] in (-1, 1):
                s = fixed_sign[key]
            elif bracket is not None:
                s = at_root(f, eq, bracket)
            elif conditional:
                s, proof = conditional_sign(f, eq)
                if proof is not None:
                    proofs.append(dict(column=j, **proof))
            else:
                s = None
            signs.append(-s if s is not None and (j < i or j > l) else s)
        result = capacity(x[0], mu[0], y, nu, signs)
        if conditional:
            result["conditional_signs"] = proofs
        return result

    report = dict(market={k: list(map(str, v)) for k, v in
                         (("x", x), ("mu", mu), ("y", y), ("nu", nu))},
                  triples=len(records), equations=len(groups), before_mass_filter=sum(upper.values()),
                  groups=[], after_mass_filter=0, after_monotonicity=0,
                  refined_upper=0, root_equations_isolated=0)
    survivors = []
    for eq, triples in groups.items():
        if upper[eq] == 0:
            continue
        screens = [dict(triple=list(t), **test(t, eq)) for t in triples]
        rec = dict(equation=[[str(r), str(c)] for r, c in eq], root_upper=upper[eq],
                   pre_root_screens=screens, roots=[])
        report["groups"].append(rec)
        live = [t for t, s in zip(triples, screens) if s["interior"]]
        if not live:
            continue
        report["after_mass_filter"] += upper[eq]
        # Spend the derivative test on ambiguous multi-root counts.
        if upper[eq] >= 2:
            proof = monotonicity_certificate(eq)
            if proof is not None:
                rec["no_root_certificate"] = proof
                continue
        report["after_monotonicity"] += upper[eq]
        refined = [dict(triple=s["triple"], **test(tuple(s["triple"]), eq, conditional=True))
                   if s["unresolved"] else s for s in screens if s["interior"]]
        rec["refined_screens"] = refined
        live = [tuple(s["triple"]) for s in refined if s["interior"]]
        if live:
            report["refined_upper"] += upper[eq]
            rec["survives"] = True
            survivors.append((eq, live, rec))
    if bound_only:
        return dict(report, status="upper_bound_only")
    try:
        critical = []
        remaining = 0
        reused = 0
        for eq, live, rec in survivors:
            if known_roots is None:
                report["root_equations_isolated"] += 1
                brackets, _ = isolate(eq)
            elif eq in known_roots:
                brackets = known_roots[eq]
                reused += 1
            else:
                remaining += upper[eq]
                continue
            for bracket in brackets:
                screens = [dict(triple=list(t), **test(t, eq, bracket)) for t in live]
                active = any(s["interior"] and not s["unresolved"] for s in screens)
                if not active and any(s["interior"] for s in screens):
                    raise ProofGap("Undecided signs on a potentially active line.")
                rec["roots"].append(dict(bracket=list(map(str, bracket)), screens=screens,
                                         critical=active))
                if active:
                    critical.append(bracket)
        critical.sort()
        if any(a[1] >= b[0] for a, b in zip(critical, critical[1:])):
            raise ProofGap("Overlapping brackets from non-proportional candidate equations.")
        report.update(status="certified", critical_brackets=[list(map(str, z)) for z in critical])
        if known_roots is not None:
            report.update(reused_equations=reused, remaining_multiplicity_upper=remaining,
                          max_additional_pure_touches=remaining//2)
        if remaining:
            report.update(status="proof_needed", reason="Uncovered target equations.",
                          verified_count=len(critical))
        else:
            report["critical_count"] = len(critical)
    except ProofGap as exc:
        report.update(status="proof_needed", reason=str(exc))
    return report


def neighbor_search(x, mu, y, nu):
    """Transfer only complete root lists of identical equations from a compatible neighbour."""
    target = two_row_bound(x, mu, y, nu, bound_only=True)
    if target["status"] != "upper_bound_only":
        return target
    if not target["refined_upper"]:
        return two_row_bound(x, mu, y, nu, known_roots={})
    # Transfer mass from one interior price to a mean-preserving endpoint lottery.
    # Choose the largest interior mass. No exponent or target solution enters this choice.
    j = max(range(1, len(y)-1), key=lambda i: nu[i])
    delta = nu[j]/100
    high = (y[j]-y[0])/(y[-1]-y[0])
    nearby = list(nu)
    nearby[j] -= delta
    nearby[0] += (1-high)*delta
    nearby[-1] += high*delta
    donor = two_row_bound(x, mu, y, nearby, bound_only=True)
    known = {}
    covers = {}
    splits = 0
    isolated = 0
    failures = []
    def key(group):
        return tuple((Q(r), Q(c)) for r,c in group["equation"])
    target_live = {key(g): g["root_upper"] for g in target["groups"] if g.get("survives")}
    for group in donor["groups"]:
        eq = key(group)
        if not group.get("survives") or eq not in target_live:
            continue
        if group["root_upper"] >= 2:
            covers[eq] = equation_cover(eq)
            if covers[eq]:
                if group["root_upper"] == 2:
                    bound = square_move_bound(eq)
                    split = certify_split(eq, covers[eq], bound["left_sign"], bound["right_sign"])
                    if split is not None:
                        known[eq] = split
                        splits += 1
                        isolated += 1
                continue
        try:
            isolated += 1
            known[eq], _ = isolate(eq)
        except ProofGap as exc:
            failures.append(str(exc))
    result = two_row_bound(x, mu, y, nu, known_roots=known)
    contact_boxes = []
    for eq, upper in target_live.items():
        if eq in known or upper < 2:
            continue
        if eq not in covers:
            covers[eq] = equation_cover(eq)
        contact_boxes.extend(covers[eq])
    result.update(donor_nu=list(map(str, nearby)), donor_equations_isolated=isolated,
                  certified_close_pairs=splits,
                  donor_root_gaps=failures,
                  unresolved_equation_contact_boxes=[list(map(str,b)) for b in sorted(set(contact_boxes))])
    return result
