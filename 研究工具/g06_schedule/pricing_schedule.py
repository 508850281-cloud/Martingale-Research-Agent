"""Build a switch schedule from the certified optimal regions."""
from fractions import Fraction as Q

from g02_search.dual_exponents import trace


def pricing_schedule(x, mu, y, nu):
    """Keep the incumbent across a certified boundary whenever it remains optimal."""
    proof = trace(x, mu, y, nu)
    result = dict(status=proof["status"], certificate=proof)
    if proof["status"] != "certified":
        return dict(result, reason=proof["reason"])

    segments, switches = [], []
    for i, region in enumerate(proof["regions"]):
        tight = set(region["tight"])
        if segments:
            # Complementary slackness: a feasible table is optimal iff every
            # positive entry lies in a cell with zero dual slack on this region.
            lost = [j for j, value in enumerate(vertex) if Q(value) and j not in tight]
            if not lost:
                segments[-1]["through_region"] = i
                continue
            event = proof["candidate_points"][i - 1]
            name = f"p{len(switches) + 1}"
            switches.append(dict(name=name, event_index=i - 1, bracket=event["bracket"],
                                 equation=event["equation"], lost_cells=[
                                     list(divmod(j, len(y))) for j in lost]))
            segments[-1]["right"] = name
        else:
            name = "1"
        vertex = proof["bases"][region["basis"]]["vertex"]
        segments.append(dict(left=name, right="2", from_region=i, through_region=i,
                             table=[vertex[k:k + len(y)] for k in range(0, len(vertex), len(y))]))
    return dict(result, segments=segments, switches=switches)
