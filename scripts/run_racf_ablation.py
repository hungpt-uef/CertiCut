"""What does the joint choice in RACF add over a fixed rule?

Every circuit is read with its multi-qubit gates intact, and every feasible balanced partition is
enumerated. For one partition the cheapest candidate of each gate is independent of the others, so
the enumeration gives the exact optimum of the RACF objective for each of these variants:

* ``joint``       all ancilla-free candidates (two-qubit lowerings and direct cuts),
* ``direct_only`` the rule "keep every gate whole and cut it directly in the cheapest way"; a
                  partition is feasible only if every gate it cuts has a direct cut,
* ``lowered_only`` two-qubit lowerings only,
* ``two_stage``   the partition is optimal for the level-3-compiled, consolidated circuit, and the
                  cheapest candidate of each gate is chosen afterwards (best case over tied optima;
                  ``two_stage_worst`` is the worst case).

``single_gate`` compares, for one gate and two fragments, the cheapest direct cut with the cheapest
two-qubit lowering of the library on a grid of angles.

Outputs: results/racf/racf_ablation.json.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from itertools import combinations, product
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import Collect2qBlocks, ConsolidateBlocks

ROOT = Path(__file__).resolve().parents[1]
for entry in (ROOT, ROOT / "scripts"):
    if str(entry) not in sys.path:
        sys.path.insert(0, str(entry))

from certicut.costs.multi_qubit import build_candidates_for_gate, extract_racf_structure, two_qubit_qpd_log_cost  # noqa: E402
from certicut.optimization.racf import _gate_counts, _iter_feasible_partitions, solve_racf  # noqa: E402
from run_racf_benchmark import (  # noqa: E402
    balanced_caps,
    build_c3_circuit,
    build_controlled_draper_core,
    build_cuccaro_adder,
    build_grover_1iter,
    build_modular_bridge,
    lower_to_2q_opt3_consolidated,
)
from run_racf_phase2_hardware_bases import benchmark_suite, multi_qubit_gate_histogram  # noqa: E402

OUT_JSON = ROOT / "results" / "racf" / "racf_ablation.json"
TOL = 1e-9
MODE = "ufrecht"  # every ancilla-free candidate: lowerings, chain cut, ZX cut


def circuits() -> list[tuple[str, QuantumCircuit]]:
    """RACF benchmark circuits up to n = 12 and the multi-qubit circuits of the hardware-gate-set table."""
    phases = []
    for angle in (math.pi / 4, math.pi / 2, math.pi):
        qc = QuantumCircuit(4)
        qc.mcp(angle, [0, 1], 2)
        qc.rzz(math.pi / 16, 2, 3)
        phases.append(qc)
    toffoli = QuantumCircuit(4)
    toffoli.ccx(0, 1, 2)
    toffoli.cx(2, 3)
    out = [*zip(("CCP(pi/4)*RZZ", "CCP(pi/2)*RZZ", "CCZ*RZZ"), phases), ("Toffoli carry-fanout", toffoli)]
    out += [(f"Modular {label} n=12", build_modular_bridge(12, kind, (0, 1, 2), native=True))
            for label, kind in (("CCP(pi/4)", "ccp_pi4"), ("Toffoli", "toffoli"))]
    out += [(f"C3P(pi/4) bridge n={n}", build_c3_circuit(n, "c3p_pi4")) for n in (6, 8)]
    out += [(f"C3X bridge n={n}", build_c3_circuit(n, "c3x")) for n in (6, 8)]
    out += [(f"Cuccaro adder {b}b", build_cuccaro_adder(b)) for b in (2, 3, 4, 5)]
    out += [(f"Controlled Draper {b}b", build_controlled_draper_core(b)) for b in (2, 3, 4)]
    out += [(f"Grover n={n}", build_grover_1iter(n)) for n in (4, 5, 6)]
    pairs = QuantumCircuit(6)  # three strongly coupled pairs joined by one CCP(pi/4)
    for q in range(3):
        pairs.iswap(q, q + 3)
    pairs.mcp(math.pi / 4, [0, 1], 2)
    out.append(("Constructed: three iSWAP pairs + CCP(pi/4)", pairs))
    for name, family, builder in benchmark_suite(False):
        if family not in ("toffoli_adder", "mqt_bench_ckx"):
            continue
        circuit, _ = builder()
        if multi_qubit_gate_histogram(circuit) and "cuccaro" not in name.lower():
            out.append((f"hardware: {name}", circuit))
    return out


def gate_cost(spec, partition, kinds: str) -> tuple[float, bool]:
    """Cheapest candidate of one gate on one partition; also whether a lowering strictly wins."""
    counts = _gate_counts(spec.qubits, partition)
    if len(counts) == 1:
        return 0.0, False
    lowered, direct = math.inf, math.inf
    for cand in spec.candidates:
        if cand.kind == "2q_lowering":
            lowered = min(lowered, sum(w for (u, v), w in cand.edge_log_weights if partition[u] != partition[v]))
        else:
            cost = cand.direct_log_cost(counts)
            direct = min(direct, math.inf if cost is None else cost)
    if kinds == "direct_only":
        return direct, False
    if kinds == "lowered_only":
        return lowered, False
    return min(lowered, direct), lowered < direct - TOL


def evaluate(circuit: QuantumCircuit, k: int) -> dict[str, Any]:
    n = circuit.num_qubits
    lower, upper = balanced_caps(n, k)
    partitions = _iter_feasible_partitions(n, k, lower, upper)
    structure = extract_racf_structure(
        circuit, direct_cut_mode=MODE, lift_lowered_3q=True, consolidate_background_2q=True
    )
    compiled = extract_racf_structure(
        lower_to_2q_opt3_consolidated(circuit), direct_cut_mode="none", lift_lowered_3q=False,
        consolidate_background_2q=True,
    ).background_edge_weights

    def background(weights: dict, partition) -> float:
        return sum(w for (u, v), w in weights.items() if partition[u] != partition[v])

    costs: dict[str, list[float]] = {"joint": [], "direct_only": [], "lowered_only": []}
    for partition in partitions:
        base = background(structure.background_edge_weights, partition)
        for kinds, values in costs.items():
            values.append(base + sum(gate_cost(s, partition, kinds)[0] for s in structure.multi_qubit_gates))
    best = {kinds: min(values) for kinds, values in costs.items()}
    chosen = partitions[int(np.argmin(costs["joint"]))]
    # The best plan that keeps every gate whole, scored again after one more two-qubit consolidation.
    whole = partitions[int(np.argmin(costs["direct_only"]))]
    again = PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]).run(circuit)
    recomputed = sum(gate_cost(s, whole, "direct_only")[0] for s in structure.multi_qubit_gates)
    for inst in again.data:
        wires = [again.find_bit(q).index for q in inst.qubits]
        if len(wires) == 2 and whole[wires[0]] != whole[wires[1]]:
            recomputed += two_qubit_qpd_log_cost(inst.operation)
    compiled_costs = [background(compiled, p) for p in partitions]
    ties = [i for i, c in enumerate(compiled_costs) if c <= min(compiled_costs) + TOL]
    mip = solve_racf(
        circuit, num_fragments=k, lower_capacities=lower, upper_capacities=upper, direct_cut_mode=MODE,
        time_limit_s=120.0, build_realized=False,
    )
    if abs(mip.objective_log_cost - best["joint"]) > 1e-6:
        raise RuntimeError(f"MIP {mip.objective_log_cost} != enumeration {best['joint']}")
    return {
        "n": n,
        "K": k,
        "multi_qubit_gates": len(structure.multi_qubit_gates),
        "log_cost": {**{key: (v if math.isfinite(v) else None) for key, v in best.items()},
                     "two_stage": min(costs["joint"][i] for i in ties),
                     "two_stage_worst": max(costs["joint"][i] for i in ties)},
        "whole_gates_recomputed": recomputed if math.isfinite(recomputed) else None,
        "gates_cut": sum(len(_gate_counts(s.qubits, chosen)) > 1 for s in structure.multi_qubit_gates),
        "gates_cut_by_lowering": sum(gate_cost(s, chosen, "joint")[1] for s in structure.multi_qubit_gates),
        "compiled_optima": len(ties),
    }


def single_gate() -> dict[str, Any]:
    """Smallest ratio log(cheapest lowering) / log(cheapest direct cut) over angles, per split."""
    out = {}
    for arity, kind in ((3, "ccp"), (4, "c3p")):
        for held in range(1, arity // 2 + 1):
            ratios = []
            for alpha in np.linspace(0.01, math.pi, 315):
                qubits = tuple(range(arity))
                cands = build_candidates_for_gate(kind, qubits, float(alpha), direct_cut_mode=MODE)
                partition = [1 if q < held else 0 for q in qubits]
                low = min(sum(w for (u, v), w in c.edge_log_weights if partition[u] != partition[v])
                          for c in cands if c.kind == "2q_lowering")
                direct = min(c.direct_log_cost([held, arity - held]) for c in cands if c.kind != "2q_lowering")
                ratios.append(low / direct)
            out[f"{arity - held}+{held}"] = {"min_ratio": min(ratios), "ratio_at_pi": ratios[-1], "angles": len(ratios)}
    return out


def larger_gates() -> dict[str, Any]:
    """Gates with five or more qubits: smallest overhead ratio (Qiskit lowering / chain cut) over all splits."""
    out: dict[str, Any] = {}
    for _, circuit in circuits():
        for spec in extract_racf_structure(circuit, direct_cut_mode=MODE).multi_qubit_gates:
            arity = len(spec.qubits)
            if arity < 5:
                continue
            chain = next(c for c in spec.candidates if c.kind == "direct_chain")
            entry = out.setdefault(str(arity), {"gates": 0, "min_overhead_ratio": math.inf})
            entry["gates"] += 1
            for held in range(1, arity // 2 + 1):
                for side in combinations(spec.qubits, held):
                    low = min(sum(w for (u, v), w in c.edge_log_weights if (u in side) != (v in side))
                              for c in spec.candidates if c.kind == "2q_lowering")
                    entry["min_overhead_ratio"] = min(entry["min_overhead_ratio"], math.exp(low - chain.split_log_costs[held - 1]))
    return out


SLACK_CIRCUITS = (
    "CCP(pi/4)*RZZ", "CCP(pi/2)*RZZ", "CCZ*RZZ", "Toffoli carry-fanout",
    "C3P(pi/4) bridge n=6", "C3P(pi/4) bridge n=8", "C3X bridge n=6", "C3X bridge n=8",
    "Cuccaro adder 2b", "Cuccaro adder 3b", "Controlled Draper 2b", "Controlled Draper 3b",
    "Grover n=4", "Grover n=5", "Grover n=6",
)


def consolidation_slack(circuit: QuantumCircuit, compiled: bool, seeds: int) -> dict[str, Any]:
    """MIP overhead divided by the overhead of the rebuilt, consolidated plan, for several solver seeds.

    Several plans often tie, and the seed changes which one the solver returns.
    """
    if compiled:
        circuit = transpile(circuit, basis_gates=["rz", "sx", "x", "cx"], optimization_level=3, seed_transpiler=0,
                            qubits_initially_zero=False)
    lower, upper = balanced_caps(circuit.num_qubits, 2)
    ratios, optima = [], []
    for seed in range(seeds):
        res = solve_racf(circuit, num_fragments=2, lower_capacities=lower, upper_capacities=upper,
                         direct_cut_mode="none", time_limit_s=120.0, build_realized=True, random_seed=seed)
        assert res.status == "optimal" and res.post_consolidation_log_cost is not None
        optima.append(res.objective_log_cost)
        ratios.append(math.exp(res.objective_log_cost - res.post_consolidation_log_cost))
    assert max(optima) - min(optima) < 1e-6 and min(ratios) > 1.0 - 1e-6
    return {"input": "compiled" if compiled else "logical", "log_cost": optima[0], "ratios": ratios}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUT_JSON)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--seeds", type=int, default=10, help="solver seeds for the consolidation check")
    args = parser.parse_args()
    # at least two qubits per device
    jobs = [(name, qc, k) for (name, qc), k in product(circuits(), (2, 3)) if qc.num_qubits >= 2 * k]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(evaluate, qc, k) for _, qc, k in jobs]
        slack_jobs = [(name, compiled, pool.submit(consolidation_slack, qc, compiled, args.seeds))
                      for name, qc in circuits() if name in SLACK_CIRCUITS for compiled in (False, True)]
        rows = [{"name": name, **future.result()} for (name, _, _), future in zip(jobs, futures)]
        slack = [{"name": name, **future.result()} for name, _, future in slack_jobs]
    assert len(slack) == 2 * len(SLACK_CIRCUITS)
    for row in rows:
        name, k = row["name"], row["K"]
        shown = {key: "infeasible" if v is None else f"{v / math.log(10):.2f}" for key, v in row["log_cost"].items()}
        print(f"{name:40s} n={row['n']:2d} K={k} log10 {shown} cut={row['gates_cut']} "
              f"lowered={row['gates_cut_by_lowering']} ties={row['compiled_optima']}", flush=True)
    data = {"single_gate": single_gate(), "larger_gates": larger_gates(), "consolidation_slack": slack, "benchmarks": rows}
    args.output.write_text(json.dumps(data, indent=2), encoding="utf-8")
    print(json.dumps(data["single_gate"], indent=2))


if __name__ == "__main__":
    main()
