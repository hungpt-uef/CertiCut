"""Create a compact, GitHub-safe summary of block_regrouping_spike.json.

The full 53-configuration raw JSON (~143 MB) stores all 126,126 enumerated
partition score vectors for n=14, K=3 circuits, exceeding GitHub's 100 MB
per-file limit. This script preserves every statistic, block count, edge graph,
optimal partition, verification record, and the SHA-256 of the raw JSON in a
compact ~150 KB artifact suitable for Git tracking and automated regression tests.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "results" / "upgrade_2026" / "block_regrouping_spike.json"
OUT = ROOT / "results" / "upgrade_2026" / "block_regrouping_summary.json"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    payload = json.loads(RAW.read_text(encoding="utf-8"))
    summary_records = []
    for r in payload["records"]:
        parts = r["partitions"]
        opt_indices = sorted(
            set(
                r["raw"]["argmin_a"]
                + r["raw"]["argmin_b"]
                + r["grouped"]["argmin_a"]
                + r["grouped"]["argmin_b"]
            )
        )
        details = {}
        for variant, info in r["details"].items():
            details[variant] = {
                "block_count": len(info["blocks"]),
                "edges": info["edges"],
            }
        summary_records.append(
            {
                "name": r["name"],
                "n": r["n"],
                "K": r["K"],
                "partition_count": len(parts),
                "optimal_partitions": {str(i): parts[i] for i in opt_indices},
                "raw": r["raw"],
                "grouped": r["grouped"],
                "nonincrease_violations": r["nonincrease_violations"],
                "verification": r["verification"],
                "details": details,
                "seconds": r["seconds"],
            }
        )
    out_payload = {
        "schema": "certicut-block-regrouping-summary-v1",
        "source_file": "results/upgrade_2026/block_regrouping_spike.json",
        "source_sha256": _sha256(RAW),
        "protocol": payload["protocol"],
        "tolerance": payload["tolerance"],
        "errors": payload["errors"],
        "records": summary_records,
    }
    OUT.write_text(json.dumps(out_payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Wrote {OUT} ({OUT.stat().st_size} bytes, {len(summary_records)} records)")


if __name__ == "__main__":
    main()
