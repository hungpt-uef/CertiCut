"""Canonical benchmark reproduction entrypoint for CertiCut.

Runs the 96-record paired representation benchmark, generates the summary table,
and executes the canonical release regression checks.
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
    runpy.run_path(str(ROOT / "scripts" / "reproduce_e12.py"), run_name="__main__")


if __name__ == "__main__":
    main()
