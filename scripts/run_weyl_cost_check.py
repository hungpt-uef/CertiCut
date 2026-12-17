"""Canonical reproduction entrypoint for the 50,049-occurrence Weyl-decomposition QPD oracle audit.

Cross-checks every evaluated two-qubit instruction occurrence across all 53 configurations
and four circuit variants against the optimal single-gate two-qubit QPD extent
gamma*(U) = 2 * (sum_i |u_i|)^2 - 1 computed via TwoQubitWeylDecomposition.
"""
from __future__ import annotations

import runpy
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))


def main() -> None:
    runpy.run_path(str(ROOT / "scripts" / "spike_gamma_oracle.py"), run_name="__main__")


if __name__ == "__main__":
    main()
