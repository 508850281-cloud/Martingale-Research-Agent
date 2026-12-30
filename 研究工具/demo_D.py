"""Reproduce the two switches of market D (slide 22) without external data."""
from fractions import Fraction
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from critical_agent_tool import load_market
from g02_search.discover_exponents import discover
from g06_schedule.pricing_schedule import pricing_schedule


def main():
    market = {"x": [1, 2, 3], "mu": ["1/3"] * 3,
              "y": [0, 1, 7], "nu": ["5/14", "5/12", "19/84"]}
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "D.json"
        path.write_text(json.dumps(market), encoding="utf-8")
        args = load_market(path, require_interval=False)
    schedule = pricing_schedule(*args)
    reference = discover(*args)
    if schedule["status"] != "certified" or reference["status"] != "certified":
        raise RuntimeError("Incomplete coverage. Inspect trace and discover separately.")
    vertices = reference["vertices"]
    ids = [vertices.index([v for row in seg["table"] for v in row])
           for seg in schedule["segments"]]
    roots = [sum(map(Fraction, item["bracket"])) / 2 for item in schedule["switches"]]
    if ids != [5, 2, 1] or len(roots) != 2 or reference["critical_count"] != 2:
        raise RuntimeError("Market D does not match the slide 22 reference.")
    print("Market D:", " -> ".join(map(str, ids)))
    print("Switches:", ", ".join(f"{float(root):.6f}" for root in roots))


if __name__ == "__main__":
    main()
