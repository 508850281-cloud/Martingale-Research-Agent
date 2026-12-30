"""Local research actions for the finite-market critical-exponent agent."""
import argparse
import json
from fractions import Fraction as F
from pathlib import Path

from g01_probe.probe import certify, probe, solve_lp


def load_market(path, require_interval=True):
    data = json.loads(path.read_text(encoding="utf-8-sig"), parse_float=str)
    x, mu, y, nu = (
        [F(str(v)) for v in data[key]]
        for key in ("x", "mu", "y", "nu")
    )
    for prices, masses in ((x, mu), (y, nu)):
        if not prices or prices != sorted(set(prices)) or prices[0] < 0:
            raise ValueError("Price supports must be nonnegative and strictly increasing.")
        if len(prices) != len(masses) or min(masses) <= 0 or sum(masses) != 1:
            raise ValueError("Each support needs positive masses summing to one.")
    if sum(v*m for v, m in zip(x, mu)) != sum(v*m for v, m in zip(y, nu)):
        raise ValueError("The two marginal means must agree.")
    for strike in set(x + y):
        first = sum(m * max(v-strike, 0) for v, m in zip(x, mu))
        last = sum(m * max(v-strike, 0) for v, m in zip(y, nu))
        if first > last:
            raise ValueError(f"Marginals fail convex order at strike {strike}.")
    if not require_interval:
        return x, mu, y, nu
    interval = [F(str(v)) for v in data["candidate_interval"]]
    if len(interval) != 2 or not 1 < interval[0] < interval[1] < 2:
        raise ValueError("Expected two ordered interior exponents.")
    return x, mu, y, nu, interval


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--action", choices=("probe", "certify", "discover", "judge", "trace",
                                             "line_bound", "line_upper", "neighbor_search",
                                             "check_support", "lock_face", "first_loss", "first_loss_local",
                                             "amgm_interval", "pricing_schedule"),
                        default="probe")
    parser.add_argument("--anchor", help="starting exponent for first_loss")
    parser.add_argument("--side", choices=("left","right","both"), help="side for first_loss_local")
    args = parser.parse_args()
    try:
        if args.side and args.action != "first_loss_local":
            parser.error("--side applies to first_loss_local")
        if args.action == "amgm_interval":
            from g06_schedule.amgm_certificate import market_interval
            data = json.loads(args.input.read_text(encoding="utf-8-sig"), parse_float=str)
            result = market_interval(*load_market(args.input), data["candidate_models"])
        elif args.action in ("first_loss", "first_loss_local"):
            from g05_first_loss.model_first_loss import first_loss
            data = json.loads(args.input.read_text(encoding="utf-8-sig"), parse_float=str)
            result = first_loss(*load_market(args.input, require_interval=False),
                                args.anchor or data["anchor"], data.get("model"), data.get("power_base", 2),
                                local_side=(args.side or "both") if args.action == "first_loss_local" else None)
        elif args.action == "neighbor_search":
            from g04_bounds.two_row_bound import neighbor_search
            result = neighbor_search(*load_market(args.input, require_interval=False))
        elif args.action == "lock_face":
            from g03_optimality.column_face import lock_face
            result = lock_face(*load_market(args.input, require_interval=False))
        elif args.action == "check_support":
            from g03_optimality.support_optimality import check_support
            data = json.loads(args.input.read_text(encoding="utf-8-sig"), parse_float=str)
            result = check_support(*load_market(args.input), data["candidate_equation"],
                                   data["candidate_models"])
        elif args.action in ("line_bound", "line_upper"):
            from g04_bounds.two_row_bound import two_row_bound
            result = two_row_bound(*load_market(args.input, require_interval=False),
                                   bound_only=args.action == "line_upper")
        elif args.action in ("trace", "pricing_schedule"):
            from g02_search.dual_exponents import trace
            from g06_schedule.pricing_schedule import pricing_schedule
            market = load_market(args.input, require_interval=False)
            result = pricing_schedule(*market) if args.action == "pricing_schedule" else trace(*market)
        elif args.action == "judge":
            from g02_search.dual_exponents import judge
            data = json.loads(args.input.read_text(encoding="utf-8-sig"), parse_float=str)
            result = judge(*load_market(args.input), data["candidate_equation"])
        elif args.action == "discover":
            from g02_search.discover_exponents import discover
            result = discover(*load_market(args.input, require_interval=False))
        else:
            action = probe if args.action == "probe" else certify
            result = action(*load_market(args.input))
        print(json.dumps(result, ensure_ascii=False))
    except (KeyError, ValueError, TypeError, ZeroDivisionError, RuntimeError, OSError) as exc:
        parser.exit(2, json.dumps(dict(status="error", reason=str(exc))) + "\n")
