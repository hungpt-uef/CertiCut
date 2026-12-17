"""Canonical reproduction entrypoint for the 53-configuration two-qubit block consolidation audit.

Wraps the deterministic consolidation pipeline (Collect2qBlocks + ConsolidateBlocks with
force_consolidate=True) and regenerates the compact GitHub-safe summary artifact
results/upgrade_2026/block_regrouping_summary.json.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))

import generate_block_regrouping_summary
import spike_block_regrouping


def main() -> None:
    # spike_block_regrouping.main() resumes from its (git-ignored) cache; a canonical rerun starts fresh.
    if spike_block_regrouping.OUT.exists():
        spike_block_regrouping.OUT.unlink()
    spike_block_regrouping.main()
    generate_block_regrouping_summary.main()


if __name__ == "__main__":
    main()
