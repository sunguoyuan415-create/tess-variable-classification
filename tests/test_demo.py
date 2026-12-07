"""Smoke tests: the demo pipeline must recover the class of each synthetic curve.

Run with:  python -m pytest tests/ -q     (or simply: python tests/test_demo.py)
"""

from __future__ import annotations

import sys
from pathlib import Path
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts.run_pipeline import analyse, synthetic_curve  # noqa: E402


EXPECTED = {
    "delta_scuti": "delta_scuti_candidate",
    "eclipsing_binary": "eclipsing_binary",
    "gamma_doradus": "gamma_doradus_candidate",
}


def test_synthetic_classes_are_recovered() -> None:
    with TemporaryDirectory() as tmp:
        out = Path(tmp)
        for kind, expected in EXPECTED.items():
            row = analyse(synthetic_curve(kind), baseline_label="VAR", out_dir=out)
            assert row["proposed_class"] == expected, (
                f"{kind}: got {row['proposed_class']}, expected {expected}"
            )
            assert row["comparison"] == "refinement"
            assert Path(row["provenance_file"]).exists()


def test_eclipsing_binary_period_is_doubled() -> None:
    """The half-period alias must be resolved for a two-minima system."""
    with TemporaryDirectory() as tmp:
        row = analyse(synthetic_curve("eclipsing_binary"), baseline_label="VAR", out_dir=Path(tmp))
        assert abs(row["period_days"] - 1.5) < 0.05, row["period_days"]


if __name__ == "__main__":
    test_synthetic_classes_are_recovered()
    test_eclipsing_binary_period_is_doubled()
    print("ok")
