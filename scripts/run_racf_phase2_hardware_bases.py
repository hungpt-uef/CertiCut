"""RACF Phase 2: executable natural benchmarks across hardware gate sets (manuscript Sec. 6.2).

For every natural benchmark circuit and every hardware gate set (IBM CZ, IBM ECR,
Google sqrt(iSWAP), continuous-angle RZZ) the *same* compiler recipe
(``transpile(optimization_level=3, seed_transpiler=0)``) is applied. We then report:

1. Primitive-gate optimum  Gamma*_prim(b): every native 2q gate scored separately.
2. Consolidated optimum    Gamma*_cons(b): after Collect2qBlocks + ConsolidateBlocks.
3. RACF on the pre-lowering logical circuit (SW-only / +Ufrecht / +Schumann).
4. RACF on each lowered circuit (certified 3q lifter, SW-only and +Schumann).
5. Exact set-level cross-representation regret (best-case R^min, worst-case R^max) between all
   ordered pairs of representations, from exhaustive balanced-bipartition enumeration (n <= 12),
   cross-checked against the SCIP MIP optimum.

Executable filter: an instance is flagged executable if its best RACF Gamma* <= 1e4.

Outputs:
- results/racf/racf_phase2_hardware_bases.json
- results/racf/RACF_PHASE2_REPORT.md
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from importlib.metadata import version
from pathlib import Path
from typing import Any, Callable

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from certicut.circuits.racf_natural import (  # noqa: E402
    cuccaro_adder,
    heisenberg_ladder_trotter,
    ising_grid_trotter,
    mqt_bench_algorithm,
    multi_qubit_gate_histogram,
    optimized_weighted_qaoa,
    vbe_adder,
)
from certicut.costs.hardware_bases import (  # noqa: E402
    HARDWARE_BASES,
    balanced_bipartitions,
    interaction_log_weights,
    log_to_gamma,
    lower_to_hardware_basis,
    pairwise_regrets,
    partition_cost_vector,
    two_qubit_gate_counts,
)
from certicut.costs.multi_qubit import extract_racf_structure  # noqa: E402
from certicut.optimization.racf import solve_racf  # noqa: E402

OUT_DIR = ROOT / "results" / "racf"
OUT_JSON = OUT_DIR / "racf_phase2_hardware_bases.json"
OUT_MD = OUT_DIR / "RACF_PHASE2_REPORT.md"
EXECUTABLE_GAMMA = 1e4
LOG_TOL = 1e-7
UNITARY_CHECK_MAX_N = 10


def racf_partition_costs(circuit: QuantumCircuit, partitions: np.ndarray, mode: str, *, lift: bool) -> np.ndarray:
    """Exact RACF objective for every enumerated partition (per-gate candidate minimum)."""
    structure = extract_racf_structure(
        circuit, direct_cut_mode=mode, lift_lowered_3q=lift, consolidate_background_2q=True
    )
    total = partition_cost_vector(partitions, structure.background_edge_weights)
    for spec in structure.multi_qubit_gates:
        cols = partitions[:, list(spec.qubits)]
        spanned = (cols.max(axis=1) != cols.min(axis=1)).astype(int) + 1  # K = 2
        best = np.full(partitions.shape[0], np.inf)
        for cand in spec.candidates:
            if cand.kind == "2q_lowering":
                c_cost = partition_cost_vector(partitions, cand.weight_map())
            elif cand.kind == "direct_chain":
                table = np.array([0.0, *cand.split_log_costs, 0.0])
                c_cost = table[cols.sum(axis=1)]  # gate qubits in fragment 1 (K = 2)
            else:
                c_cost = (spanned - 1) * cand.direct_bridge_log_cost
            best = np.minimum(best, c_cost)
        total = total + best
    return total


def solve_racf_summary(circuit: QuantumCircuit, mode: str, *, lift: bool, n: int, counted: bool = False) -> dict[str, Any]:
    lower, upper = (n // 2,) * 2, ((n + 1) // 2,) * 2
    res = solve_racf(
        circuit,
        num_fragments=2,
        lower_capacities=lower,
        upper_capacities=upper,
        direct_cut_mode=mode,
        lift_lowered_3q=lift,
        consolidate_background_2q=True,
        time_limit_s=120.0,
        build_realized=False,
        count_ancillas_in_capacity=counted,
    )
    return {
        "status": res.status,
        "log_cost": res.objective_log_cost,
        "gamma": res.gamma,
        "partition": list(res.partition) if res.partition else None,
        "num_mq_gates": res.num_multi_qubit_gates,
        "num_lifted_gates": res.num_lifted_gates,
        "num_direct_cuts": res.num_direct_cuts,
        "max_ancillas": res.max_ancillas_per_cut,
        "certified": res.certificate is not None and res.certificate.proven_optimal,
        "runtime_s": res.runtime_s,
        "nodes": res.nodes,
    }


def _regret_summary(costs: dict[str, np.ndarray]) -> dict[str, Any]:
    rows = pairwise_regrets(costs, tol=LOG_TOL)
    pairs = [
        {
            "source": r.source,
            "target": r.target,
            "num_source_optima": r.num_source_optima,
            "num_target_optima": r.num_target_optima,
            "log_r_min": r.log_r_min,
            "log_r_max": r.log_r_max,
            "r_min": r.r_min if r.log_r_min < 700 else None,
            "r_max": r.r_max if r.log_r_max < 700 else None,
        }
        for r in rows
    ]
    worst_min = max(pairs, key=lambda p: p["log_r_min"])
    worst_max = max(pairs, key=lambda p: p["log_r_max"])
    return {
        "pairs": pairs,
        "max_log_r_min": worst_min["log_r_min"],
        "max_log_r_min_pair": [worst_min["source"], worst_min["target"]],
        "max_log_r_max": worst_max["log_r_max"],
        "max_log_r_max_pair": [worst_max["source"], worst_max["target"]],
        "regime": (
            "I_strict_equivalence"
            if worst_max["log_r_max"] <= LOG_TOL
            else ("II_degeneracy_inflation" if worst_min["log_r_min"] <= LOG_TOL else "III_disjoint_optima")
        ),
    }


def run_instance(name: str, family: str, circuit: QuantumCircuit, meta: dict[str, Any] | None = None) -> dict[str, Any]:
    started = time.perf_counter()
    n = circuit.num_qubits
    partitions = balanced_bipartitions(n)
    entry: dict[str, Any] = {
        "name": name,
        "family": family,
        "n": n,
        "K": 2,
        "num_partitions_enumerated": int(partitions.shape[0]),
        "logical_2q_gates": two_qubit_gate_counts(circuit),
        "logical_mq_gates": multi_qubit_gate_histogram(circuit),
        "meta": meta or {},
        "bases": {},
    }
    has_mq = bool(entry["logical_mq_gates"])

    prim_costs: dict[str, np.ndarray] = {}
    cons_costs: dict[str, np.ndarray] = {}
    for basis in HARDWARE_BASES:
        lowered = lower_to_hardware_basis(circuit, basis, optimization_level=3, seed_transpiler=0)
        final_perm_trivial = lowered.layout is None or lowered.layout.final_index_layout() == list(range(n))
        unitary_ok = None
        if n <= UNITARY_CHECK_MAX_N:
            unitary_ok = bool(Operator.from_circuit(lowered).equiv(Operator(circuit), atol=1e-7))
            if not unitary_ok:
                raise AssertionError(f"{name}: lowering to {basis} is not unitary-equivalent")
        w_prim = interaction_log_weights(lowered, consolidated=False)
        w_cons = interaction_log_weights(lowered, consolidated=True)
        c_prim = partition_cost_vector(partitions, w_prim)
        c_cons = partition_cost_vector(partitions, w_cons)
        prim_costs[basis] = c_prim
        cons_costs[basis] = c_cons

        # MIP cross-check of the consolidated optimum (no lifting -> pure 2q partition MIP)
        mip_cons = solve_racf_summary(lowered, "none", lift=False, n=n)
        if mip_cons["log_cost"] is not None and abs(mip_cons["log_cost"] - float(c_cons.min())) > 1e-6:
            raise AssertionError(
                f"{name}/{basis}: MIP {mip_cons['log_cost']} != enumeration {float(c_cons.min())}"
            )
        lifted_none = solve_racf_summary(lowered, "none", lift=True, n=n)
        lifted_sch = solve_racf_summary(lowered, "schumann", lift=True, n=n)
        lifted_sch_cnt = solve_racf_summary(lowered, "schumann", lift=True, n=n, counted=True)
        entry["bases"][basis] = {
            "native_2q_gates": two_qubit_gate_counts(lowered),
            "final_permutation_trivial": bool(final_perm_trivial),
            "unitary_verified": unitary_ok,
            "prim_log_cost": float(c_prim.min()),
            "prim_gamma": log_to_gamma(float(c_prim.min())),
            "prim_num_optima": int(np.count_nonzero(c_prim <= c_prim.min() + LOG_TOL)),
            "cons_log_cost": float(c_cons.min()),
            "cons_gamma": log_to_gamma(float(c_cons.min())),
            "cons_num_optima": int(np.count_nonzero(c_cons <= c_cons.min() + LOG_TOL)),
            "cons_mip_runtime_s": mip_cons["runtime_s"],
            "racf_lifted_sw_only": lifted_none,
            "racf_lifted_schumann": lifted_sch,
            "racf_lifted_schumann_counted": lifted_sch_cnt,
        }

    racf_native = {
        key: solve_racf_summary(circuit, mode, lift=True, n=n)
        for key, mode in (("sw_only_0anc", "none"), ("ufrecht_0anc", "ufrecht"), ("schumann_1anc", "schumann"))
    }
    # Ancilla counted against fragment width (same maximum width as the ancilla-free baselines)
    racf_native["schumann_1anc_counted"] = solve_racf_summary(circuit, "schumann", lift=True, n=n, counted=True)
    entry["racf_native"] = racf_native
    racf_vec = racf_partition_costs(circuit, partitions, "none", lift=True)
    if abs(float(racf_vec.min()) - racf_native["sw_only_0anc"]["log_cost"]) > 1e-6:
        raise AssertionError(f"{name}: RACF enumeration {racf_vec.min()} != MIP {racf_native['sw_only_0anc']['log_cost']}")

    entry["regret_primitive"] = _regret_summary(prim_costs)
    entry["regret_consolidated"] = _regret_summary(cons_costs)
    entry["regret_consolidated_plus_racf"] = _regret_summary({**cons_costs, "racf_sw_only": racf_vec})

    cons_logs = [entry["bases"][b]["cons_log_cost"] for b in HARDWARE_BASES]
    prim_logs = [entry["bases"][b]["prim_log_cost"] for b in HARDWARE_BASES]
    lifted_sw = [entry["bases"][b]["racf_lifted_sw_only"]["log_cost"] for b in HARDWARE_BASES]
    lifted_sch = [entry["bases"][b]["racf_lifted_schumann"]["log_cost"] for b in HARDWARE_BASES]
    for b, lw in zip(HARDWARE_BASES, lifted_sw):
        # Monotone dominance on lowered inputs (as_lowered candidates): lifted RACF <= consolidated optimum
        if lw is None or lw > entry["bases"][b]["cons_log_cost"] + 1e-6:
            raise AssertionError(f"{name}/{b}: lifted RACF {lw} exceeds consolidated optimum")
    racf_2q_log = min([racf_native["sw_only_0anc"]["log_cost"], *lifted_sw])
    racf_best_log = min(
        [v["log_cost"] for v in racf_native.values() if v["log_cost"] is not None]
        + [x for x in lifted_sw + lifted_sch if x is not None]
    )
    lifted_sch_cnt = [entry["bases"][b]["racf_lifted_schumann_counted"]["log_cost"] for b in HARDWARE_BASES]
    racf_zero_anc_log = min(racf_2q_log, racf_native["ufrecht_0anc"]["log_cost"])
    racf_counted_log = min(
        [racf_zero_anc_log, racf_native["schumann_1anc_counted"]["log_cost"]]
        + [x for x in lifted_sch_cnt if x is not None]
    )
    entry["summary"] = {
        "has_multi_qubit_gates": has_mq,
        "prim_spread_log": max(prim_logs) - min(prim_logs),
        "cons_spread_log": max(cons_logs) - min(cons_logs),
        "best_cons_log": min(cons_logs),
        "best_cons_basis": HARDWARE_BASES[int(np.argmin(cons_logs))],
        "racf_sw_only_log": racf_native["sw_only_0anc"]["log_cost"],
        "racf_zero_ancilla_log": racf_zero_anc_log,
        "racf_best_log": racf_best_log,
        "racf_sw_only_vs_best_cons_log": racf_native["sw_only_0anc"]["log_cost"] - min(cons_logs),
        "racf_portfolio_2q_log": racf_2q_log,
        "racf_portfolio_2q_vs_best_cons_log": racf_2q_log - min(cons_logs),
        "racf_best_gamma": log_to_gamma(racf_best_log),
        "executable": racf_best_log <= math.log(EXECUTABLE_GAMMA) + 1e-12,
        "racf_counted_log": racf_counted_log,
        "executable_zero_ancilla": racf_zero_anc_log <= math.log(EXECUTABLE_GAMMA) + 1e-12,
        "executable_counted": racf_counted_log <= math.log(EXECUTABLE_GAMMA) + 1e-12,
        "executable_consolidated": min(cons_logs) <= math.log(EXECUTABLE_GAMMA) + 1e-12,
    }
    entry["runtime_s"] = time.perf_counter() - started
    return entry


def benchmark_suite(quick: bool) -> list[tuple[str, str, Callable[[], tuple[QuantumCircuit, dict[str, Any]]]]]:
    suite: list[tuple[str, str, Callable[[], tuple[QuantumCircuit, dict[str, Any]]]]] = []
    sizes = (8,) if quick else (8, 12)
    for n in sizes:
        suite.append((f"Heisenberg ladder n={n}", "trotter_heisenberg", lambda n=n: (heisenberg_ladder_trotter(n, dt=0.1, seed=n), {"steps": 2, "dt": 0.1, "seed": n})))
        suite.append((f"TFIM grid n={n}", "trotter_ising", lambda n=n: (ising_grid_trotter(n, seed=n), {"steps": 2, "dt": 0.3, "seed": n})))
    for n in ((8,) if quick else (8, 12)):
        for p in (2, 3):
            def _qaoa(n=n, p=p):
                q = optimized_weighted_qaoa(n, p, seed=n + p)
                return q.circuit, {"p": p, "seed": n + p, "graph": "two_community", "approx_ratio": q.approximation_ratio, "gammas": q.gammas, "betas": q.betas}
            suite.append((f"Weighted QAOA n={n} p={p}", "qaoa_weighted", _qaoa))
    for bits in ((2,) if quick else (2, 3)):
        suite.append((f"Cuccaro adder {bits}b", "toffoli_adder", lambda b=bits: (cuccaro_adder(b), {"bits": b})))
        suite.append((f"VBE adder {bits}b", "toffoli_adder", lambda b=bits: (vbe_adder(b), {"bits": b})))
    mqt = [("qwalk", 5), ("grover", 5)] if quick else [
        ("qwalk", 5), ("qwalk", 6), ("grover", 5), ("grover", 6),
        ("vbe_ripple_carry_adder", 7), ("full_adder", 8), ("half_adder", 7), ("hrs_cumulative_multiplier", 5),
    ]
    for bench, n in mqt:
        suite.append((f"MQT {bench} n={n}", "mqt_bench_ckx", lambda b=bench, n=n: (mqt_bench_algorithm(b, n), {"mqt_benchmark": b, "level": "alg"})))
    return suite


def _fmt(log_val: float | None) -> str:
    if log_val is None:
        return "N/A"
    if log_val > math.log(1e5):
        return f"10^{log_val / math.log(10):.1f}"
    return f"{math.exp(log_val):,.2f}"


def write_report(results: list[dict[str, Any]], path: Path) -> None:
    short = {"ibm_cz": "CZ", "ibm_ecr": "ECR", "google_siswap": "√iSWAP", "rzz_continuous": "RZZ(θ)"}
    lines = [
        "# RACF Phase 2: Natural Benchmarks Across Hardware Gate Sets",
        "",
        "Same compiler recipe for every basis: `transpile(optimization_level=3, seed_transpiler=0)`; "
        "√iSWAP = CX-basis lowering followed by a verified 2×√iSWAP CX template. K = 2, balanced capacities. "
        "All Γ* values are exact (exhaustive enumeration, cross-checked against SCIP).",
        "",
        "## Table 2a — Primitive vs. consolidated optimum per gate set, and RACF",
        "",
        "| Benchmark | n | Γ*prim CZ | ECR | √iSWAP | RZZ | Γ*cons CZ | ECR | √iSWAP | RZZ | RACF-native SW (0 anc) | RACF-2q portfolio (0 anc) | RACF Ufr (0 anc) | RACF Sch (1 anc) | Exec. |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|",
    ]
    for r in results:
        b = r["bases"]
        rn = r["racf_native"]
        lines.append(
            f"| {r['name']} | {r['n']} | "
            + " | ".join(_fmt(b[x]["prim_log_cost"]) for x in HARDWARE_BASES)
            + " | "
            + " | ".join(_fmt(b[x]["cons_log_cost"]) for x in HARDWARE_BASES)
            + f" | {_fmt(rn['sw_only_0anc']['log_cost'])} | {_fmt(r['summary']['racf_portfolio_2q_log'])} | {_fmt(rn['ufrecht_0anc']['log_cost'])} | {_fmt(rn['schumann_1anc']['log_cost'])}"
            + f" | {'✓' if r['summary']['executable'] else '—'} |"
        )
    lines += [
        "",
        "## Table 2b — Exact set-level cross-gate-set regret (max over ordered basis pairs)",
        "",
        "| Benchmark | Prim. R^min | Prim. R^max | Prim. regime | Cons. R^min | Cons. R^max | Cons. regime | RACF-lifted SW best (over bases) |",
        "|---|---:|---:|---|---:|---:|---|---:|",
    ]
    for r in results:
        rp, rc = r["regret_primitive"], r["regret_consolidated"]
        lifted = min(
            (r["bases"][x]["racf_lifted_sw_only"]["log_cost"] for x in HARDWARE_BASES
             if r["bases"][x]["racf_lifted_sw_only"]["log_cost"] is not None),
            default=None,
        )
        lines.append(
            f"| {r['name']} | {_fmt(rp['max_log_r_min'])} | {_fmt(rp['max_log_r_max'])} | {rp['regime']} | "
            f"{_fmt(rc['max_log_r_min'])} | {_fmt(rc['max_log_r_max'])} | {rc['regime']} | {_fmt(lifted)} |"
        )

    two_q = [r for r in results if not r["summary"]["has_multi_qubit_gates"]]
    mq = [r for r in results if r["summary"]["has_multi_qubit_gates"]]
    lines += ["", "## Aggregate findings", ""]
    lines.append(
        f"- 2q-only circuits ({len(two_q)}): primitive Γ* differs across gate sets on "
        f"{sum(1 for r in two_q if r['summary']['prim_spread_log'] > 1e-6)}/{len(two_q)}; "
        f"consolidated Γ* identical across all four gate sets on "
        f"{sum(1 for r in two_q if r['summary']['cons_spread_log'] <= 1e-6)}/{len(two_q)}."
    )
    lines.append(
        f"- 2q-only circuits: consolidated cross-basis regime I (strict equivalence) on "
        f"{sum(1 for r in two_q if r['regret_consolidated']['regime'].startswith('I_'))}/{len(two_q)}; "
        f"primitive regime III (disjoint optima) on "
        f"{sum(1 for r in two_q if r['regret_primitive']['regime'].startswith('III'))}/{len(two_q)}."
    )
    if mq:
        lines.append(
            f"- Multi-qubit circuits ({len(mq)}): consolidated Γ* still differs across gate sets on "
            f"{sum(1 for r in mq if r['summary']['cons_spread_log'] > 1e-6)}/{len(mq)}; "
            f"RACF-native SW-only (0 ancillas) ≤ best consolidated gate set on "
            f"{sum(1 for r in mq if r['summary']['racf_sw_only_vs_best_cons_log'] <= 1e-9)}/{len(mq)} "
            f"(strictly lower on {sum(1 for r in mq if r['summary']['racf_sw_only_vs_best_cons_log'] < -1e-9)}/{len(mq)}); "
            f"RACF-2q portfolio (native SW ∪ lifted-from-each-gate-set, still pure 2q gate-QPD) strictly lower on "
            f"{sum(1 for r in mq if r['summary']['racf_portfolio_2q_vs_best_cons_log'] < -1e-9)}/{len(mq)} and never higher (guaranteed by `as_lowered` candidates)."
        )
        ratios = [math.exp(-r["summary"]["racf_portfolio_2q_vs_best_cons_log"]) for r in mq]
        lines.append(
            f"- Multi-qubit circuits: Γ*(best consolidated gate set) / Γ*(RACF-2q portfolio) ranges "
            f"{min(ratios):.3g}–{max(ratios):.3g} (geometric mean {math.exp(np.mean(np.log(ratios))):.3g})."
        )
    lines.append(
        f"- Executable (best RACF Γ* ≤ 10^4): {sum(1 for r in results if r['summary']['executable'])}/{len(results)} instances."
    )
    lines += [
        "",
        "*Prim.* = every native 2q gate scored separately; *Cons.* = after `Collect2qBlocks + ConsolidateBlocks`. "
        "R^min / R^max = best-/worst-case tie-breaking set-level transfer regret (Sec. 3). "
        "Regimes: I strict equivalence, II degeneracy inflation, III disjoint optima.",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true", help="small smoke subset")
    parser.add_argument("--output", type=Path, default=OUT_JSON)
    parser.add_argument("--report", type=Path, default=OUT_MD)
    args = parser.parse_args()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    results = []
    for name, family, builder in benchmark_suite(args.quick):
        circuit, meta = builder()
        entry = run_instance(name, family, circuit, meta)
        results.append(entry)
        s = entry["summary"]
        print(
            f"{name:32s} n={entry['n']:2d} prim={[ _fmt(entry['bases'][b]['prim_log_cost']) for b in HARDWARE_BASES]} "
            f"cons={[ _fmt(entry['bases'][b]['cons_log_cost']) for b in HARDWARE_BASES]} "
            f"RACF-SW={_fmt(s['racf_sw_only_log'])} RACF-best={_fmt(s['racf_best_log'])} "
            f"regime(prim/cons)={entry['regret_primitive']['regime'][:3]}/{entry['regret_consolidated']['regime'][:3]} "
            f"({entry['runtime_s']:.1f}s)",
            flush=True,
        )

    payload = {
        "protocol": {
            "compiler": "qiskit.transpile(optimization_level=3, seed_transpiler=0) per gate set",
            "gate_sets": {
                "ibm_cz": ["rz", "sx", "x", "cz"],
                "ibm_ecr": ["rz", "sx", "x", "ecr"],
                "google_siswap": "['rz','sx','x','cx'] then CX -> 2 x sqrt(iSWAP) verified template",
                "rzz_continuous": ["rz", "sx", "x", "rzz"],
            },
            "cost_model": "independent-QPD (QPDBasis.from_instruction), log-additive",
            "partition": "K=2 balanced, exhaustive enumeration with qubit 0 fixed (orbitope representative)",
            "executable_threshold_gamma": EXECUTABLE_GAMMA,
            "log_tolerance": LOG_TOL,
        },
        "versions": {
            "python": sys.version.split()[0],
            "qiskit": version("qiskit"),
            "qiskit_addon_cutting": version("qiskit-addon-cutting"),
            "pyscipopt": version("pyscipopt"),
            "mqt.bench": version("mqt.bench"),
        },
        "benchmarks": results,
    }
    args.output.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    write_report(results, args.report)
    print(f"Saved {args.output} and {args.report}")


if __name__ == "__main__":
    main()
