"""Three checks of the RACF cost figures.

``ccz_threshold``: for every benchmark of the hardware-gate-set table whose multi-qubit gates are all
three-qubit Toffoli or CCZ gates, the largest overhead g of one direct CCZ cut at which some balanced
bipartition stays within Gamma = 10^4. Every partition is enumerated.

``exhaustive``: for the circuits with at most eight qubits, read with their multi-qubit gates intact,
every combination of two-qubit candidates is built, consolidated again, and scored with Qiskit on every
balanced bipartition. This is the true optimum over the library after consolidation.

``tau_certificate``: for every benchmark gate whose chain cut needs the linear program, and for 60 further
cases, the relative gap between the cost used and a lower bound that holds over all rotation angles.

Output: results/racf/racf_cost_checks.json.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import islice, product
from pathlib import Path
from typing import Any

import numpy as np
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import Collect2qBlocks, ConsolidateBlocks

ROOT = Path(__file__).resolve().parents[1]
for entry in (ROOT, ROOT / "scripts"):
    if str(entry) not in sys.path:
        sys.path.insert(0, str(entry))

from certicut.costs.chain_cut import tau_bounds  # noqa: E402
from certicut.costs.multi_qubit import extract_racf_structure, two_qubit_qpd_log_cost  # noqa: E402
from certicut.optimization.racf import _iter_feasible_partitions, build_realized_circuit  # noqa: E402
from run_racf_ablation import SLACK_CIRCUITS, circuits  # noqa: E402
from run_racf_benchmark import balanced_caps  # noqa: E402

OUT_JSON = ROOT / "results" / "racf" / "racf_cost_checks.json"
LIMIT = math.log(1e4)
CHUNK = 400


def _partitions(n: int) -> list[tuple[int, ...]]:
    return _iter_feasible_partitions(n, 2, *balanced_caps(n, 2))


def ccz_threshold(circuit) -> dict[str, Any] | None:
    structure = extract_racf_structure(circuit, direct_cut_mode="ufrecht", lift_lowered_3q=True, consolidate_background_2q=True)
    gates = structure.multi_qubit_gates
    if any(len(g.qubits) != 3 or abs(abs(g.alpha) - math.pi) > 1e-9 for g in gates):
        return None
    best = (-math.inf, 0, 0.0)
    free = math.inf
    for p in _partitions(circuit.num_qubits):
        base = sum(w for (u, v), w in structure.background_edge_weights.items() if p[u] != p[v])
        cut = sum(len({p[q] for q in g.qubits}) > 1 for g in gates)
        if cut == 0:
            free = min(free, base)
        elif base <= LIMIT:
            best = max(best, ((LIMIT - base) / cut, cut, base))
    return {"max_ccz_overhead": None if math.isinf(best[0]) else math.exp(best[0]), "ccz_cuts": best[1],
            "other_overhead": math.exp(best[2]), "executable_without_ccz_cut": free <= LIMIT}


_BLOCK_COSTS: dict[bytes, float] = {}


def _block_cost(operation) -> float:
    """QPD cost of a two-qubit block; most blocks recur across combinations, so costs are kept by matrix."""
    key = (np.round(operation.to_matrix(), 9) + 0.0).tobytes()
    if key not in _BLOCK_COSTS:
        _BLOCK_COSTS[key] = two_qubit_qpd_log_cost(operation)
    return _BLOCK_COSTS[key]


def _scores(args: tuple[str, int, int]) -> tuple[str, float]:
    name, start, stop = args
    circuit = dict(circuits())[name]
    structure = extract_racf_structure(circuit, direct_cut_mode="none", lift_lowered_3q=True, consolidate_background_2q=True)
    n = circuit.num_qubits
    parts = np.array(_partitions(n))
    crosses = parts[:, :, None] != parts[:, None, :]
    passes = PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)])
    options = product(*(range(len(g.candidates)) for g in structure.multi_qubit_gates))
    best = math.inf
    for choice in islice(options, start, stop):
        merged = passes.run(build_realized_circuit(structure, choice))
        weight = np.zeros((n, n))
        for inst in merged.data:
            if len(inst.qubits) == 2:
                u, v = (merged.find_bit(q).index for q in inst.qubits)
                weight[u, v] += _block_cost(inst.operation)
        best = min(best, float((crosses * weight).sum(axis=(1, 2)).min()))
    return name, best


def tau_certificate(named: dict[str, Any]) -> dict[str, Any]:
    gates = set()
    for qc in named.values():
        for g in extract_racf_structure(qc, direct_cut_mode="none").multi_qubit_gates:
            k = len(g.qubits)
            gates |= {(round(abs(g.alpha), 12), max(m, k - m), min(m, k - m)) for m in range(2, k - 1)}
    extra = {(float(a), m, n) for a in np.linspace(0.05, math.pi, 20) for m, n in ((2, 2), (3, 2), (3, 3))}
    rows = []
    for kind, cases in (("benchmark", gates), ("further", extra)):
        for alpha, m, n in sorted(cases):
            lower, upper = tau_bounds(alpha, m, n)
            rows.append({"kind": kind, "alpha": alpha, "m": m, "n": n, "relative_gap": (upper - lower) / upper})
    return {"cases": rows, "max_relative_gap": max(r["relative_gap"] for r in rows)}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUT_JSON)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--max-combinations", type=int, default=50_000)
    parser.add_argument("--only", nargs="*", help="names of circuits for the exhaustive check")
    args = parser.parse_args()
    started = time.perf_counter()
    named = dict(circuits())
    thresholds = {name: t for name, qc in named.items()
                  if (name.startswith("hardware") or name in ("Cuccaro adder 2b", "Cuccaro adder 3b"))
                  and (t := ccz_threshold(qc)) is not None}
    for name, t in thresholds.items():
        print(name, t)
    counts, jobs = {}, []
    for name in args.only or SLACK_CIRCUITS:
        gates = extract_racf_structure(named[name], direct_cut_mode="none", lift_lowered_3q=True,
                                       consolidate_background_2q=True).multi_qubit_gates
        counts[name] = math.prod(len(g.candidates) for g in gates)
        if counts[name] <= args.max_combinations:
            jobs += [(name, i, i + CHUNK) for i in range(0, counts[name], CHUNK)]
    print(counts, len(jobs), "jobs", flush=True)
    best: dict[str, float] = {}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        certificate = pool.submit(tau_certificate, named)
        for name, value in pool.map(_scores, jobs):
            best[name] = min(best.get(name, math.inf), value)
        tau = certificate.result()
    print(len(tau["cases"]), "cases, largest relative gap of tau", tau["max_relative_gap"])
    exhaustive = {name: {"combinations": counts[name], "log_cost": best.get(name)} for name in counts}
    for name, row in exhaustive.items():
        print(f"{name:26s} {row['combinations']:7d} {row['log_cost'] and row['log_cost'] / math.log(10)}")
    print(f"{time.perf_counter() - started:.0f} s")
    args.output.write_text(json.dumps({"ccz_threshold": thresholds, "exhaustive": exhaustive, "tau_certificate": tau}, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
