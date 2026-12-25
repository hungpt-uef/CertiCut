"""When does choosing the decomposition matter? Controlled phases that have to span three fragments.

K strongly coupled pairs (one iSWAP each) are cut into K fragments of two qubits. CCP gates join three
different pairs, so a plan that keeps the pairs together spreads every gate over three fragments, where
the library has no ancilla-free direct cut for angles other than pi. The rule "keep every gate whole and
cut it directly" must then split pairs; RACF may lower the gates instead.

* ``chain``  : CCP(pi/4) on the pairs (i, i+1, i+2) for i = 0..K-3,
* ``random`` : K-2 gates on random triples of pairs, one random wire per pair, angles uniform in [pi/8, 7pi/8].

``infeasible_example`` has four CCP(3pi/4) gates whose supports share at most one qubit pairwise and cover
seven qubits. The rule needs two qubits of every gate in one fragment, that is four disjoint pairs, so it
has no plan at all.

Every partition is enumerated, and RACF's program is solved as a cross-check.
Output: results/racf/racf_fragment_family.json.
"""

from __future__ import annotations

import argparse
import json
import math
import statistics
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
from qiskit import QuantumCircuit

ROOT = Path(__file__).resolve().parents[1]
for entry in (ROOT, ROOT / "scripts"):
    if str(entry) not in sys.path:
        sys.path.insert(0, str(entry))

from certicut.costs.multi_qubit import extract_racf_structure  # noqa: E402
from certicut.optimization.racf import _iter_feasible_partitions, solve_racf  # noqa: E402
from run_racf_ablation import MODE, gate_cost  # noqa: E402

OUT_JSON = ROOT / "results" / "racf" / "racf_fragment_family.json"


def build(pairs: int, seed: int | None) -> QuantumCircuit:
    qc = QuantumCircuit(2 * pairs)
    for q in range(pairs):
        qc.iswap(q, q + pairs)
    if seed is None:
        for i in range(pairs - 2):
            qc.mcp(math.pi / 4, [i, i + 1], i + 2)
        return qc
    rng = np.random.default_rng([pairs, seed])
    for _ in range(pairs - 2):
        chosen = rng.choice(pairs, size=3, replace=False)
        a, b, c = (int(p + pairs * rng.integers(2)) for p in chosen)
        qc.mcp(float(rng.uniform(math.pi / 8, 7 * math.pi / 8)), [a, b], c)
    return qc


INFEASIBLE_SUPPORTS = ((10, 7, 4), (0, 4, 9), (4, 3, 1), (3, 0, 7))


def infeasible_example() -> QuantumCircuit:
    qc = QuantumCircuit(12)
    for q in range(0, 12, 2):
        qc.iswap(q, q + 1)
    for a, b, c in INFEASIBLE_SUPPORTS:
        qc.mcp(3 * math.pi / 4, [a, b], c)
    return qc


def evaluate(pairs: int, seed: int | None, mip_time: float, circuit: QuantumCircuit | None = None) -> dict[str, Any]:
    if circuit is None:
        circuit = build(pairs, seed)
    n, caps = 2 * pairs, (2,) * pairs
    structure = extract_racf_structure(circuit, direct_cut_mode=MODE, lift_lowered_3q=True, consolidate_background_2q=True)
    best = {"joint": math.inf, "direct_only": math.inf, "lowered_only": math.inf}
    lowered = 0
    partitions = _iter_feasible_partitions(n, pairs, caps, caps)
    for p in partitions:
        base = sum(w for (u, v), w in structure.background_edge_weights.items() if p[u] != p[v])
        for kinds in best:
            costs = [gate_cost(g, p, kinds) for g in structure.multi_qubit_gates]
            total = base + sum(c for c, _ in costs)
            if total < best[kinds] - 1e-9:
                best[kinds] = total
                if kinds == "joint":
                    lowered = sum(flag for _, flag in costs)
    started = time.perf_counter()
    mip = solve_racf(circuit, num_fragments=pairs, lower_capacities=caps, upper_capacities=caps, direct_cut_mode=MODE,
                     time_limit_s=mip_time, build_realized=False)
    seconds = time.perf_counter() - started
    if mip.status == "optimal" and abs(mip.objective_log_cost - best["joint"]) > 1e-6:
        raise RuntimeError("the program and the enumeration disagree")
    return {"K": pairs, "n": n, "seed": seed, "partitions": len(partitions), "gates": len(structure.multi_qubit_gates), "gates_lowered": lowered, "log_cost": {k: v if math.isfinite(v) else None for k, v in best.items()},
            "mip_status": mip.status, "mip_time_s": seconds}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUT_JSON)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--seeds", type=int, default=20)
    parser.add_argument("--max-pairs", type=int, default=6)
    parser.add_argument("--mip-time", type=float, default=60.0)
    args = parser.parse_args()
    jobs = [(k, s) for k in range(args.max_pairs, 2, -1) for s in (None, *range(args.seeds))]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        example = pool.submit(evaluate, 6, None, args.mip_time, infeasible_example())
        rows = [f.result() for f in [pool.submit(evaluate, k, s, args.mip_time) for k, s in jobs]]
        example = example.result()
    assert example["log_cost"]["direct_only"] is None and all(r["log_cost"]["direct_only"] is not None for r in rows)
    print("infeasible for the rule:", {m: v and f"{math.exp(v):.4g}" for m, v in example["log_cost"].items()})
    for k in range(3, args.max_pairs + 1):
        chain = next(r for r in rows if r["K"] == k and r["seed"] is None)
        gaps = [r["log_cost"]["direct_only"] - r["log_cost"]["joint"] for r in rows if r["K"] == k and r["seed"] is not None]
        print(f"K={k} chain " + " ".join(f"{m}={math.exp(v):.4g}" for m, v in chain["log_cost"].items())
              + f" lowered={chain['gates_lowered']}/{chain['gates']} | random: rule worse {sum(g > 1e-9 for g in gaps)}/{len(gaps)}"
              + f" median ratio {math.exp(statistics.median(gaps)):.3g} max {math.exp(max(gaps)):.3g}"
              + f" | program optimal {sum(r['mip_status'] == 'optimal' for r in rows if r['K'] == k)}, "
              + f"slowest {max(r['mip_time_s'] for r in rows if r['K'] == k):.1f} s")
    args.output.write_text(json.dumps({"circuits": rows, "infeasible_example": example}, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
