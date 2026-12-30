"""Shared paths for verification scripts, independent of the working directory."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EXAMPLES = ROOT / "examples"
RESULTS = ROOT / "results"


def output_file(filename):
    """Keep newly computed files separate from the reference certificates."""
    target = RESULTS / "reruns"
    target.mkdir(exist_ok=True)
    return target / filename
