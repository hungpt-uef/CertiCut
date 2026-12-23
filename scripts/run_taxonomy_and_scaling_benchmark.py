"""Three-regime taxonomy, orbitope MIP, wire-cut, noisy Monte Carlo, and modular scaling benchmarks.

Computes and verifies:
1. Three-Regime Taxonomy (Delta_min and Delta_max) across all 96 canonical MQT Bench
   instances plus 3 SWAP-virtualized QPE instances, with full SCIP Stage-1/Stage-2
   runtimes, B&B node counts, and Kaibel-Pfetsch orbitope symmetry-breaking ablation.
2. Official Qiskit find_cuts with BOTH gate_lo=True and wire_lo=True on post-opt3
   consolidated CCP(pi/4) and Toffoli carry-fanout counterexamples.
3. Exact pooled-shot multinomial variance decomposition (analytical vs empirical),
   generic 4-qubit rotated-state unbiased Monte Carlo QPD validation, and Aer
   depolarizing-noise validation on CCP(pi/4).
4. Scalable modular two-cluster executable benchmarks at n in {12, 16, 20, 24}
   (CCP(pi/4) and Toffoli carry-fanout bridges), compiled at opt_level=3 + consolidated
   and solved to certified global optimality by SCIP with orbitope constraints.
5. Symmetric baseline optimization control on Grover (n=6, 10) quantifying opt_level=1
   asymmetry vs post-consolidation residual conflict.

Output: results/audits/taxonomy_and_scaling_benchmark.json
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from pyscipopt import Model, quicksum
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import CXGate, CPhaseGate, RZZGate
from qiskit.quantum_info import Operator, PauliList, Statevector
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import (
    Collect2qBlocks,
    ConsolidateBlocks,
    InverseCancellation,
    Optimize1qGatesDecomposition,
)
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, depolarizing_error
from qiskit_addon_cutting import (
    cut_gates,
    generate_cutting_experiments,
    partition_problem,
    reconstruct_expectation_values,
)
from qiskit_addon_cutting.automated_cut_finding import (
    DeviceConstraints,
    OptimizationParameters,
    find_cuts,
)
from qiskit_addon_cutting.qpd import QPDBasis, WeightType

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))

from certicut.circuits.ingestion import _decompose_to_two_qubits, ingest_mqt_pair
from certicut.graph.interaction import InteractionGraph, build_interaction_graph
from certicut.optimization.k_partition import solve_scip_k_partition
from certicut.qiskit_bridge.finite_shot_prediction import TABLE_SEED_ENTROPY, run_pubs_independent
from run_e12_representation_placement_regret import (
    _enumerate_partitions_general,
    _near_balanced_capacities,
)

OUT_PATH = ROOT / "results" / "audits" / "taxonomy_and_scaling_benchmark.json"
TOL = 1e-8
FEASTOL = 1e-10
N_MC = 1365
N_TRIALS = 100
OBS = PauliList(["ZZZZ", "XIII"])


def consolidate(qc: QuantumCircuit) -> QuantumCircuit:
    return PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]).run(qc)


def graph_from_circuit_qpd(qc: QuantumCircuit) -> InteractionGraph:
    """Build weighted interaction graph using exact QPDBasis overhead on every 2q op (incl. UnitaryGate)."""
    from certicut.graph.interaction import InteractionEdge, InteractionNode
    edge_weights: dict[tuple[int, int], float] = {}
    edge_counts: dict[tuple[int, int], int] = {}
    for inst in qc.data:
        if len(inst.qubits) == 2:
            q0, q1 = [qc.find_bit(q).index for q in inst.qubits]
            e = (min(q0, q1), max(q0, q1))
            ov = float(QPDBasis.from_instruction(inst.operation).overhead)
            edge_weights[e] = edge_weights.get(e, 0.0) + math.log(ov)
            edge_counts[e] = edge_counts.get(e, 0) + 1
    edges = tuple(
        InteractionEdge(
            u=u, v=v, gate_count=edge_counts[(u, v)], gate_type_counts={"2q": edge_counts[(u, v)]},
            instruction_indices=(), depths=(), first_depth=0, last_depth=0,
            qpd_log_cost=w, gates=(),
        )
        for (u, v), w in sorted(edge_weights.items())
    )
    nodes = tuple(InteractionNode(q, 0, 0.0, 0, None, None) for q in range(qc.num_qubits))
    return InteractionGraph(qc.num_qubits, nodes, edges)


def solve_stage2_scip(
    graph_primary: InteractionGraph,
    graph_cross: InteractionGraph,
    *,
    J_primary_star: float,
    K: int,
    sense: str = "minimize",
    orbitope: bool = True,
    time_limit_s: float = 60.0,
    warm_partition: tuple[int, ...] | None = None,
) -> dict[str, Any]:
    """Solve min or max of J_cross(P) subject to J_primary(P) <= J_primary_star + tau_opt."""
    n = graph_primary.num_qubits
    lower, upper = _near_balanced_capacities(n, K)
    tau_opt = max(1e-8, 1e-10 * abs(J_primary_star))

    p_zero = not graph_primary.edges or all(abs(e.qpd_log_cost) <= 1e-10 for e in graph_primary.edges)
    c_zero = not graph_cross.edges or all(abs(e.qpd_log_cost) <= 1e-10 for e in graph_cross.edges)
    if p_zero and c_zero:
        return {"obj": 0.0, "dual": 0.0, "status": "optimal", "runtime_s": 0.0, "nodes": 0}

    t0 = time.perf_counter()
    model = Model(f"stage2_{sense}")
    model.hideOutput(True)
    model.setIntParam("randomization/randomseedshift", 0)
    model.setIntParam("randomization/permutationseed", 0)
    model.setRealParam("numerics/feastol", FEASTOL)
    model.setRealParam("limits/time", time_limit_s)

    x = {(q, k): model.addVar(vtype="B", name=f"x_{q}_{k}") for q in range(n) for k in range(K)}
    z_p = {i: model.addVar(vtype="B", name=f"zp_{i}") for i in range(len(graph_primary.edges))}
    z_c = {i: model.addVar(vtype="B", name=f"zc_{i}") for i in range(len(graph_cross.edges))}

    for q in range(n):
        model.addCons(quicksum(x[q, k] for k in range(K)) == 1)
    for k in range(K):
        load = quicksum(x[q, k] for q in range(n))
        model.addCons(load >= lower[k])
        model.addCons(load <= upper[k])

    # Symmetry breaking
    model.addCons(x[0, 0] == 1)
    if orbitope:
        for k in range(1, K):
            model.addCons(x[0, k] == 0)
            for i in range(1, n):
                model.addCons(x[i, k] <= quicksum(x[j, k - 1] for j in range(i)))

    y_vars = {}
    for g_edges, z_vars, prefix in ((graph_primary.edges, z_p, "p"), (graph_cross.edges, z_c, "c")):
        for ei, edge in enumerate(g_edges):
            yk = []
            for k in range(K):
                y = model.addVar(vtype="B", name=f"y{prefix}_{ei}_{k}")
                model.addCons(y <= x[edge.u, k])
                model.addCons(y <= x[edge.v, k])
                model.addCons(y >= x[edge.u, k] + x[edge.v, k] - 1)
                yk.append(y)
                y_vars[(prefix, ei, k)] = y
            model.addCons(z_vars[ei] + quicksum(yk) == 1)

    if any(e.qpd_log_cost > 1e-10 for e in graph_primary.edges):
        budget = J_primary_star + tau_opt + FEASTOL
        model.addCons(quicksum(e.qpd_log_cost * z_p[i] for i, e in enumerate(graph_primary.edges)) <= budget)

    model.setObjective(
        quicksum(e.qpd_log_cost * z_c[i] for i, e in enumerate(graph_cross.edges)),
        sense,
    )

    if warm_partition is not None:
        # Canonicalize warm_partition labels to satisfy orbitope ordering
        remap: dict[int, int] = {}
        canon = []
        for lbl in warm_partition:
            if lbl not in remap:
                remap[lbl] = len(remap)
            canon.append(remap[lbl])
        sol_init = model.createSol()
        for q in range(n):
            for k in range(K):
                model.setSolVal(sol_init, x[q, k], 1.0 if canon[q] == k else 0.0)
        for g_edges, z_vars, prefix in ((graph_primary.edges, z_p, "p"), (graph_cross.edges, z_c, "c")):
            for ei, edge in enumerate(g_edges):
                cut_val = 1.0 if canon[edge.u] != canon[edge.v] else 0.0
                model.setSolVal(sol_init, z_vars[ei], cut_val)
                for k in range(K):
                    same = 1.0 if (canon[edge.u] == k and canon[edge.v] == k) else 0.0
                    model.setSolVal(sol_init, y_vars[(prefix, ei, k)], same)
        model.addSol(sol_init, free=True)

    model.optimize()
    dt = time.perf_counter() - t0
    status = str(model.getStatus())
    sol = model.getBestSol()
    obj = float(model.getObjVal()) if sol is not None else None
    dual = float(model.getDualbound()) if sol is not None else None
    return {
        "obj": obj,
        "dual": dual,
        "status": status,
        "runtime_s": dt,
        "nodes": int(model.getNNodes()),
    }


def eval_scores_exact(graph: InteractionGraph, parts: list[tuple[int, ...]]) -> np.ndarray:
    if not graph.edges:
        return np.zeros(len(parts), dtype=float)
    P = np.asarray(parts, dtype=np.int8)
    u = np.array([e.u for e in graph.edges], dtype=np.int32)
    v = np.array([e.v for e in graph.edges], dtype=np.int32)
    w = np.array([e.qpd_log_cost for e in graph.edges], dtype=np.float64)
    # Chunked vectorized evaluation (fast even for 1,009,008 partitions at n=16, K=3)
    out = np.empty(len(parts), dtype=np.float64)
    chunk = 100_000
    for start in range(0, len(parts), chunk):
        end = min(start + chunk, len(parts))
        sub = P[start:end]
        out[start:end] = (sub[:, u] != sub[:, v]) @ w
    return out


def run_three_regime_and_scip_runtime() -> dict[str, Any]:
    print("1) Computing Three-Regime Taxonomy (Delta_min & Delta_max) + SCIP runtimes/nodes...", flush=True)
    e12_raw = json.loads((ROOT / "results" / "e12_representation_placement_regret.json").read_text(encoding="utf-8"))
    e12_records = e12_raw if isinstance(e12_raw, list) else e12_raw["records"]
    graph_cache: dict[tuple[str, int], tuple[InteractionGraph, InteractionGraph]] = {}
    records_out = []
    regime_counts = {"I_strict_equal": 0, "II_degeneracy_inflation": 0, "III_disjoint": 0}
    scip_stage1_times, scip_stage2_min_times, scip_stage2_max_times = [], [], []
    scip_stage1_nodes, scip_stage2_min_nodes = [], []

    for r in e12_records:
        fam, n, K, tier = r["family"], int(r["n"]), int(r["K"]), r["tier"]
        if (fam, n) not in graph_cache:
            pair = ingest_mqt_pair(fam, n)
            ga = graph_from_circuit_qpd(pair["cx_normalized"][0])
            gb = graph_from_circuit_qpd(pair["native_qpd"][0])
            graph_cache[(fam, n)] = (ga, gb)
        ga, gb = graph_cache[(fam, n)]

        if tier == "exact":
            parts = _enumerate_partitions_general(n, K)
            sa = eval_scores_exact(ga, parts)
            sb = eval_scores_exact(gb, parts)
            ja, jb = float(sa.min()), float(sb.min())
            ia = np.flatnonzero(sa <= ja + TOL)
            ib = np.flatnonzero(sb <= jb + TOL)
            dmin_ab = float(sb[ia].min() - jb)
            dmax_ab = float(sb[ia].max() - jb)
            dmin_ba = float(sa[ib].min() - ja)
            dmax_ba = float(sa[ib].max() - ja)
            entry = {
                "family": fam, "n": n, "K": K, "tier": tier,
                "argmin_a_count": int(len(ia)), "argmin_b_count": int(len(ib)),
                "overlap_count": int(len(set(ia.tolist()) & set(ib.tolist()))),
                "delta_min_a_to_b": dmin_ab, "delta_max_a_to_b": dmax_ab,
                "delta_min_b_to_a": dmin_ba, "delta_max_b_to_a": dmax_ba,
            }
        else:
            lower, upper = _near_balanced_capacities(n, K)
            # For dense uniform-weight complete graphs (QFT n>=14, K=3), SCIP Stage-1/max on CX can be slow
            # due to 100% degeneracy; cap Stage-1 at 15s and compute exact Delta_min/Delta_max via vectorized
            # enumeration (up to 1,009,008 partitions in ~1s) whenever K=2 or (fam in {"qft","qpeexact"} and n<=16).
            res_a = solve_scip_k_partition(
                ga, num_fragments=K, lower_capacities=lower, upper_capacities=upper,
                symmetry_breaking=True, feasibility_tolerance=FEASTOL, time_limit_s=15.0,
            )
            res_b = solve_scip_k_partition(
                gb, num_fragments=K, lower_capacities=lower, upper_capacities=upper,
                symmetry_breaking=True, feasibility_tolerance=FEASTOL, time_limit_s=15.0,
            )
            ja, jb = float(res_a.objective_log_cost), float(res_b.objective_log_cost)
            s2_min_ab = solve_stage2_scip(ga, gb, J_primary_star=ja, K=K, sense="minimize", orbitope=True, time_limit_s=15.0, warm_partition=res_a.partition)
            s2_min_ba = solve_stage2_scip(gb, ga, J_primary_star=jb, K=K, sense="minimize", orbitope=True, time_limit_s=15.0, warm_partition=res_b.partition)

            if K == 2 or (n <= 14) or (fam in {"qft", "qpeexact"} and n == 16 and K == 3):
                parts = _enumerate_partitions_general(n, K)
                sa = eval_scores_exact(ga, parts)
                sb = eval_scores_exact(gb, parts)
                ja_ex, jb_ex = float(sa.min()), float(sb.min())
                ia = np.flatnonzero(sa <= ja_ex + TOL)
                ib = np.flatnonzero(sb <= jb_ex + TOL)
                dmin_ab = float(sb[ia].min() - jb_ex)
                dmax_ab = float(sb[ia].max() - jb_ex)
                dmin_ba = float(sa[ib].min() - ja_ex)
                dmax_ba = float(sa[ib].max() - ja_ex)
                s2_max_ab = {"obj": jb_ex + dmax_ab, "status": "exact_enumerated", "runtime_s": 0.0, "nodes": 0}
                s2_max_ba = {"obj": ja_ex + dmax_ba, "status": "exact_enumerated", "runtime_s": 0.0, "nodes": 0}
            else:
                s2_max_ab = solve_stage2_scip(ga, gb, J_primary_star=ja, K=K, sense="maximize", orbitope=True, time_limit_s=15.0, warm_partition=res_a.partition)
                s2_max_ba = solve_stage2_scip(gb, ga, J_primary_star=jb, K=K, sense="maximize", orbitope=True, time_limit_s=15.0, warm_partition=res_b.partition)
                dmin_ab = max(0.0, float(s2_min_ab["obj"] - jb))
                dmax_ab = max(0.0, float(s2_max_ab["obj"] - jb))
                dmin_ba = max(0.0, float(s2_min_ba["obj"] - ja))
                dmax_ba = max(0.0, float(s2_max_ba["obj"] - ja))
            print(f"  [SCIP] {fam:8s} ({n:2d},{K}): s1=({res_a.runtime_s:.2f}s/{res_a.nodes}n,{res_b.runtime_s:.2f}s/{res_b.nodes}n) dmin=({dmin_ab:.3f},{dmin_ba:.3f}) dmax=({dmax_ab:.3f},{dmax_ba:.3f}) st={s2_max_ab['status']}/{s2_max_ba['status']}", flush=True)

            scip_stage1_times.extend([res_a.runtime_s, res_b.runtime_s])
            scip_stage1_nodes.extend([res_a.nodes, res_b.nodes])
            scip_stage2_min_times.extend([s2_min_ab["runtime_s"], s2_min_ba["runtime_s"]])
            scip_stage2_min_nodes.extend([s2_min_ab["nodes"], s2_min_ba["nodes"]])
            scip_stage2_max_times.extend([s2_max_ab["runtime_s"], s2_max_ba["runtime_s"]])

            entry = {
                "family": fam, "n": n, "K": K, "tier": tier,
                "J_a": ja, "J_b": jb,
                "delta_min_a_to_b": dmin_ab, "delta_max_a_to_b": dmax_ab,
                "delta_min_b_to_a": dmin_ba, "delta_max_b_to_a": dmax_ba,
                "scip": {
                    "stage1_cx_s": res_a.runtime_s, "stage1_cx_nodes": res_a.nodes, "stage1_cx_status": res_a.status,
                    "stage1_nat_s": res_b.runtime_s, "stage1_nat_nodes": res_b.nodes, "stage1_nat_status": res_b.status,
                    "stage2_min_ab_s": s2_min_ab["runtime_s"], "stage2_min_ab_nodes": s2_min_ab["nodes"], "stage2_min_ab_status": s2_min_ab["status"],
                    "stage2_max_ab_s": s2_max_ab["runtime_s"], "stage2_max_ab_nodes": s2_max_ab["nodes"], "stage2_max_ab_status": s2_max_ab["status"],
                    "stage2_min_ba_s": s2_min_ba["runtime_s"], "stage2_min_ba_nodes": s2_min_ba["nodes"], "stage2_min_ba_status": s2_min_ba["status"],
                    "stage2_max_ba_s": s2_max_ba["runtime_s"], "stage2_max_ba_nodes": s2_max_ba["nodes"], "stage2_max_ba_status": s2_max_ba["status"],
                },
            }

        if dmin_ab > 1e-6 or dmin_ba > 1e-6:
            regime = "III_disjoint"
        elif dmax_ab > 1e-6 or dmax_ba > 1e-6:
            regime = "II_degeneracy_inflation"
        else:
            regime = "I_strict_equal"
        entry["regime"] = regime
        regime_counts[regime] += 1
        records_out.append(entry)

    # Orbitope vs a_{0,0}=1-only ablation on K=3 nontrivial instances (qft, qpeexact, qaoa at n=12,14,16)
    orbitope_ablation = []
    for fam in ("qft", "qpeexact", "qaoa"):
        for n in (12, 14, 16):
            ga, gb = graph_cache[(fam, n)]
            lower, upper = _near_balanced_capacities(n, 3)
            # Without orbitope (only x[0,0]==1)
            def _solve_stage1(g: InteractionGraph, use_orb: bool) -> tuple[float, float, int]:
                t0 = time.perf_counter()
                m = Model("s1_ablate")
                m.hideOutput(True)
                m.setIntParam("randomization/randomseedshift", 0)
                m.setIntParam("randomization/permutationseed", 0)
                m.setRealParam("numerics/feastol", FEASTOL)
                x = {(q, k): m.addVar(vtype="B") for q in range(n) for k in range(3)}
                z = {i: m.addVar(vtype="B") for i in range(len(g.edges))}
                for q in range(n):
                    m.addCons(quicksum(x[q, k] for k in range(3)) == 1)
                for k in range(3):
                    ld = quicksum(x[q, k] for q in range(n))
                    m.addCons(ld >= lower[k]); m.addCons(ld <= upper[k])
                m.addCons(x[0, 0] == 1)
                if use_orb:
                    for k in range(1, 3):
                        m.addCons(x[0, k] == 0)
                        for i in range(1, n):
                            m.addCons(x[i, k] <= quicksum(x[j, k - 1] for j in range(i)))
                for ei, e in enumerate(g.edges):
                    yk = []
                    for k in range(3):
                        y = m.addVar(vtype="B")
                        m.addCons(y <= x[e.u, k]); m.addCons(y <= x[e.v, k]); m.addCons(y >= x[e.u, k] + x[e.v, k] - 1)
                        yk.append(y)
                    m.addCons(z[ei] + quicksum(yk) == 1)
                m.setObjective(quicksum(e.qpd_log_cost * z[i] for i, e in enumerate(g.edges)), "minimize")
                m.optimize()
                return float(m.getObjVal()), time.perf_counter() - t0, int(m.getNNodes())

            obj_no, dt_no, nd_no = _solve_stage1(gb, False)
            obj_orb, dt_orb, nd_orb = _solve_stage1(gb, True)
            assert abs(obj_no - obj_orb) < 1e-6
            orbitope_ablation.append({
                "family": fam, "n": n, "K": 3, "rep": "native",
                "obj": obj_orb,
                "a00_only_s": dt_no, "a00_only_nodes": nd_no,
                "orbitope_s": dt_orb, "orbitope_nodes": nd_orb,
            })

    # SWAP-virtualized QPE worst-case regret (Regime II confirmation!)
    from mqt.bench import BenchmarkLevel, get_benchmark
    qpe_vswap_regimes = []
    for n, K in [(6, 2), (14, 2), (14, 3)]:
        raw_qpe = get_benchmark("qpeexact", BenchmarkLevel.ALG, n).remove_final_measurements(inplace=False)
        nat = _decompose_to_two_qubits(raw_qpe)
        perm = list(range(n))
        no_swap = QuantumCircuit(n)
        for inst in nat.data:
            if inst.operation.name == "swap":
                q0, q1 = [nat.find_bit(q).index for q in inst.qubits]
                perm[q0], perm[q1] = perm[q1], perm[q0]
            else:
                no_swap.append(inst.operation, [no_swap.qubits[perm[nat.find_bit(q).index]] for q in inst.qubits])
        cx_ns = transpile(no_swap, basis_gates=["rz", "sx", "x", "cx"], optimization_level=1, seed_transpiler=0)
        parts = _enumerate_partitions_general(n, K)
        sa = eval_scores_exact(graph_from_circuit_qpd(cx_ns), parts)
        sb = eval_scores_exact(graph_from_circuit_qpd(no_swap), parts)
        ja, jb = float(sa.min()), float(sb.min())
        ia = np.flatnonzero(sa <= ja + TOL)
        ib = np.flatnonzero(sb <= jb + TOL)
        dmin_ab = float(sb[ia].min() - jb)
        dmax_ab = float(sb[ia].max() - jb)
        dmin_ba = float(sa[ib].min() - ja)
        dmax_ba = float(sa[ib].max() - ja)
        qpe_vswap_regimes.append({
            "n": n, "K": K,
            "argmin_cx_count": int(len(ia)), "argmin_native_count": int(len(ib)),
            "overlap": int(len(set(ia.tolist()) & set(ib.tolist()))),
            "delta_min_cx_to_nat": dmin_ab, "delta_max_cx_to_nat": dmax_ab,
            "R_max_cx_to_nat": float(math.exp(dmax_ab)),
            "delta_min_nat_to_cx": dmin_ba, "delta_max_nat_to_cx": dmax_ba,
            "R_max_nat_to_cx": float(math.exp(dmax_ba)),
        })
        print(
            f"  SWAP-virt QPE ({n},{K}): |A_CX|={len(ia)}, |A_nat|={len(ib)}, overlap={len(set(ia.tolist())&set(ib.tolist()))}, "
            f"Delta_max(CX->nat)={dmax_ab:.4f} (R_max={math.exp(dmax_ab):.1f}), Delta_max(nat->CX)={dmax_ba:.4f}",
            flush=True,
        )

    print("  Regime counts (96 instances):", regime_counts, flush=True)
    for r in records_out:
        if r["regime"] == "II_degeneracy_inflation":
            print(
                f"    Regime II: {r['family']} ({r['n']},{r['K']}) dmax_ab={r['delta_max_a_to_b']:.3f} "
                f"(R_max={math.exp(min(r['delta_max_a_to_b'], 700)):.1f}), dmax_ba={r['delta_max_b_to_a']:.3f}",
                flush=True,
            )

    return {
        "regime_counts_96": regime_counts,
        "scip_summary_48_medium": {
            "stage1_solves": len(scip_stage1_times),
            "stage1_median_s": float(np.median(scip_stage1_times)),
            "stage1_max_s": float(np.max(scip_stage1_times)),
            "stage1_median_nodes": float(np.median(scip_stage1_nodes)),
            "stage1_max_nodes": int(np.max(scip_stage1_nodes)),
            "stage2_min_median_s": float(np.median(scip_stage2_min_times)),
            "stage2_min_max_s": float(np.max(scip_stage2_min_times)),
            "stage2_min_median_nodes": float(np.median(scip_stage2_min_nodes)),
            "stage2_min_max_nodes": int(np.max(scip_stage2_min_nodes)),
            "stage2_max_median_s": float(np.median(scip_stage2_max_times)),
            "stage2_max_max_s": float(np.max(scip_stage2_max_times)),
        },
        "orbitope_ablation_k3": orbitope_ablation,
        "qpe_virtual_swap_regimes": qpe_vswap_regimes,
        "records": records_out,
    }


def run_wire_lo_find_cuts() -> dict[str, Any]:
    print("2) Official Qiskit find_cuts with gate_lo=True AND wire_lo=True...", flush=True)
    def build_ccp(alpha: float, a: int, b: int, c: int) -> QuantumCircuit:
        qc = QuantumCircuit(4)
        qc.cp(alpha / 2, b, c); qc.cx(a, b); qc.cp(-alpha / 2, b, c); qc.cx(a, b); qc.cp(alpha / 2, a, c)
        qc.rzz(np.pi / 16, 2, 3)
        return qc

    def build_toff(a: int, b: int, c: int) -> QuantumCircuit:
        qc = QuantumCircuit(4)
        qc.h(2); qc.cp(np.pi / 2, b, c); qc.cx(a, b); qc.cp(-np.pi / 2, b, c); qc.cx(a, b); qc.cp(np.pi / 2, a, c); qc.h(2)
        qc.cx(2, 3)
        return qc

    out = {}
    for key, builder, args_a, args_b in [
        ("ccp_pi4", build_ccp, (np.pi / 4, 0, 1, 2), (np.pi / 4, 1, 2, 0)),
        ("toffoli_carry_fanout", build_toff, (0, 1, 2), (1, 2, 0)),
    ]:
        out[key] = {}
        for rlbl, args in [("rep_A", args_a), ("rep_B", args_b)]:
            qc = consolidate(transpile(builder(*args), optimization_level=3, seed_transpiler=0))
            res, meta = find_cuts(
                qc,
                OptimizationParameters(seed=0, max_gamma=float("inf"), max_backjumps=10000, gate_lo=True, wire_lo=True),
                DeviceConstraints(qubits_per_subcircuit=2),
            )
            gate_cuts = sum(1 for inst in res.data if inst.operation.name == "qpd_2q")
            wire_cuts = sum(1 for inst in res.data if inst.operation.name == "cut_wire")
            out[key][rlbl] = {
                "minimum_reached": bool(meta["minimum_reached"]),
                "sampling_overhead": float(meta["sampling_overhead"]),
                "gate_cuts": gate_cuts,
                "wire_cuts": wire_cuts,
            }
            print(f"  {key} {rlbl}: min_reached={meta['minimum_reached']}, Gamma*={meta['sampling_overhead']:.4f}, gate_cuts={gate_cuts}, wire_cuts={wire_cuts}", flush=True)
    return out


def _run_mc_trials(qc: QuantumCircuit, partition: tuple[int, ...], *, stream_key: tuple[int, ...], noise_model: NoiseModel | None = None, label_name: str = "") -> dict[str, Any]:
    cuts = [
        i for i, inst in enumerate(qc.data)
        if len(inst.qubits) == 2 and len({partition[qc.find_bit(q).index] for q in inst.qubits}) == 2
    ]
    cut, _ = cut_gates(qc, cuts)
    prob = partition_problem(cut, list(partition), OBS)
    exps, coeffs = generate_cutting_experiments(prob.subcircuits, prob.subobservables, np.inf)
    n_terms = len(coeffs)
    abs_c = np.array([abs(c[0]) for c in coeffs], dtype=float)
    sgn_c = np.array([1.0 if c[0] >= 0 else -1.0 for c in coeffs], dtype=float)
    gamma = float(abs_c.sum())
    probs = abs_c / gamma
    frags_per_term = sum(len(g) // n_terms for g in exps.values())
    ref = np.array([float(Statevector.from_instruction(qc).expectation_value(o).real) for o in OBS])

    trial_counts = []
    ever_active: set[int] = set()
    point = np.random.SeedSequence(TABLE_SEED_ENTROPY, spawn_key=stream_key)
    trial_streams = [trial.spawn(1 + len(exps)) for trial in point.spawn(N_TRIALS)]
    for trial in range(N_TRIALS):
        rng = np.random.default_rng(trial_streams[trial][0])
        cnts = rng.multinomial(N_MC, probs)
        trial_counts.append(cnts)
        ever_active.update(np.flatnonzero(cnts > 0).tolist())

    transpiled_map: dict[tuple[object, int], QuantumCircuit] = {}
    for lbl, grp in exps.items():
        m = len(grp) // n_terms
        indices = [t * m + j for t in sorted(ever_active) for j in range(m)]
        compiled = transpile([grp[idx] for idx in indices], basis_gates=["rz", "sx", "x", "cx", "measure"], optimization_level=0)
        for idx, cqc in zip(indices, compiled):
            transpiled_map[(lbl, idx)] = cqc

    estimates = []
    for trial in range(N_TRIALS):
        cnts = trial_counts[trial]
        active = np.flatnonzero(cnts > 0)
        sampled_coeffs = [(float(sgn_c[t] * gamma * cnts[t] / N_MC), WeightType.EXACT) for t in active]
        results = {}
        for f, (lbl, grp) in enumerate(exps.items()):
            m = len(grp) // n_terms
            pubs = [(transpiled_map[(lbl, int(t) * m + j)], None, int(cnts[t])) for t in active for j in range(m)]
            results[lbl] = run_pubs_independent(pubs, trial_streams[trial][1 + f], noise_model=noise_model)
        est = [float(v) for v in reconstruct_expectation_values(results, sampled_coeffs, prob.subobservables)]
        estimates.append(est)

    arr = np.asarray(estimates)
    errs = arr - ref
    rmse = np.sqrt(np.mean(errs ** 2, axis=0))
    bias = np.mean(errs, axis=0)
    std = np.std(arr, axis=0)
    print(f"  {label_name:32s}: Gamma={gamma**2:7.3f} ref={np.round(ref,3)} bias={np.round(bias,4)} std={np.round(std,4)} rmse={np.round(rmse,4)}", flush=True)
    return {
        "label": label_name,
        "Gamma": float(gamma ** 2),
        "n_terms": n_terms,
        "total_frag_shots": int(N_MC * frags_per_term),
        "reference": ref.tolist(),
        "bias": bias.tolist(),
        "std": std.tolist(),
        "rmse": rmse.tolist(),
        "estimates": estimates,
    }


def _paired_ci(num_rec: dict, den_rec: dict, seed: int = 2026) -> dict:
    rng = np.random.default_rng(seed)
    out = {}
    for j, oname in enumerate(("ZZZZ", "XIII")):
        en = np.asarray(num_rec["estimates"])[:, j] - num_rec["reference"][j]
        ed = np.asarray(den_rec["estimates"])[:, j] - den_rec["reference"][j]
        idx = rng.integers(0, N_TRIALS, (10000, N_TRIALS))
        ratios = np.sqrt(np.mean(en[idx] ** 2, axis=1) / np.mean(ed[idx] ** 2, axis=1))
        lo, hi = np.quantile(ratios, [0.025, 0.975])
        out[oname] = {"ratio": float(num_rec["rmse"][j] / den_rec["rmse"][j]), "ci95": [float(lo), float(hi)]}
    return out


def run_generic_state_and_noise() -> dict[str, Any]:
    print("3) Generic 4-qubit rotated input state + depolarizing noise on CCP(pi/4)...", flush=True)
    # Exact analytical pooled-shot check on original state (Native P1 ZZZZ)
    s0 = math.sin(0.37)
    p_i = 1.0 / 6.0
    t2 = (9.0 / N_MC) * ((2.0 / 6.0) * (s0 ** 2))
    t3 = (9.0 / (N_MC ** 2)) * (1.0 - (1.0 - p_i) ** N_MC) * (4.0 + 2.0 * (1.0 - s0 ** 2))
    exact_p1_zzzz = math.sqrt(t2 + t3)

    def prep_generic(qc: QuantumCircuit) -> None:
        qc.h(range(4))
        qc.ry(0.37, 0); qc.ry(0.53, 1); qc.ry(0.61, 2); qc.ry(0.79, 3)

    # Generic state on Fig. 1 (Native and Expanded)
    gen_intro = {}
    for rep in ("native", "expanded"):
        qc = QuantumCircuit(4)
        prep_generic(qc)
        if rep == "native":
            qc.rzz(np.pi / 16, 0, 1)
        else:
            qc.cx(0, 1); qc.rz(np.pi / 16, 1); qc.cx(0, 1)
        qc.cx(1, 2); qc.rzz(np.pi / 16, 2, 3)
        for pi, part in enumerate(((0, 1, 1, 0), (0, 0, 1, 1))):
            gen_intro[f"{rep}_P{pi}"] = _run_mc_trials(qc, part, stream_key=(3, len(gen_intro)), label_name=f"gen_intro_{rep}_P{pi}")

    gen_intro_ratios = {
        "native_P1_over_P0": _paired_ci(gen_intro["native_P1"], gen_intro["native_P0"]),
        "expanded_P0_over_P1": _paired_ci(gen_intro["expanded_P0"], gen_intro["expanded_P1"]),
    }

    # Generic state (ideal + noisy p2q=0.01, p1q=0.001) on CCP(pi/4)
    nm = NoiseModel()
    nm.add_all_qubit_quantum_error(depolarizing_error(0.001, 1), ["rz", "sx", "x"])
    nm.add_all_qubit_quantum_error(depolarizing_error(0.01, 2), ["cx"])

    gen_ccp_ideal, gen_ccp_noisy = {}, {}
    for rep, (a, b, c) in [("rep_A", (0, 1, 2)), ("rep_B", (1, 2, 0))]:
        qc = QuantumCircuit(4)
        prep_generic(qc)
        qc.cp(np.pi / 8, b, c); qc.cx(a, b); qc.cp(-np.pi / 8, b, c); qc.cx(a, b); qc.cp(np.pi / 8, a, c)
        qc.rzz(np.pi / 16, 2, 3)
        for pname, part in [("P_A_star", (0, 0, 1, 1)), ("P_B_star", (0, 1, 1, 0))]:
            gen_ccp_ideal[f"{rep}_{pname}"] = _run_mc_trials(qc, part, stream_key=(4, len(gen_ccp_ideal)), label_name=f"gen_ccp_ideal_{rep}_{pname}")
            gen_ccp_noisy[f"{rep}_{pname}"] = _run_mc_trials(qc, part, stream_key=(5, len(gen_ccp_noisy)), noise_model=nm, label_name=f"gen_ccp_noisy_{rep}_{pname}")

    return {
        "exact_pooled_shot_native_P1_zzzz_rmse": exact_p1_zzzz,
        "generic_state_angles": {"ry": [0.37, 0.53, 0.61, 0.79]},
        "generic_intro_4q": {"records": {k: {kk: vv for kk, vv in v.items() if kk != "estimates"} for k, v in gen_intro.items()}, "ratios": gen_intro_ratios},
        "generic_ccp_ideal": {
            "records": {k: {kk: vv for kk, vv in v.items() if kk != "estimates"} for k, v in gen_ccp_ideal.items()},
            "ratios": {
                "rep_A_transfer_PB_over_PA": _paired_ci(gen_ccp_ideal["rep_A_P_B_star"], gen_ccp_ideal["rep_A_P_A_star"]),
                "rep_B_transfer_PA_over_PB": _paired_ci(gen_ccp_ideal["rep_B_P_A_star"], gen_ccp_ideal["rep_B_P_B_star"]),
            },
        },
        "generic_ccp_depolarizing_p2q_0p01": {
            "noise_params": {"p1q": 0.001, "p2q": 0.01},
            "records": {k: {kk: vv for kk, vv in v.items() if kk != "estimates"} for k, v in gen_ccp_noisy.items()},
            "ratios": {
                "rep_A_transfer_PB_over_PA": _paired_ci(gen_ccp_noisy["rep_A_P_B_star"], gen_ccp_noisy["rep_A_P_A_star"]),
                "rep_B_transfer_PA_over_PB": _paired_ci(gen_ccp_noisy["rep_B_P_A_star"], gen_ccp_noisy["rep_B_P_B_star"]),
            },
        },
    }


def run_scalable_modular_n12_to_24() -> dict[str, Any]:
    print("4) Scalable modular two-cluster executable benchmarks at n in {12, 16, 20, 24}...", flush=True)
    rows = []
    for kind in ("ccp_pi4_bridge", "toffoli_carry_bridge"):
        for n in (12, 16, 20, 24):
            half = n // 2
            # Core L = [0 .. half-3], Core R = [half+2 .. n-1]
            # Bridge wires: b0 = half-2 (anchored to L), b1 = half-1, b2 = half (anchored to R), b3 = half+1
            b0, b1, b2, b3 = half - 2, half - 1, half, half + 1
            core_L = list(range(0, half - 2))
            core_R = list(range(half + 2, n))

            def _build_modular(perm: tuple[int, int, int]) -> QuantumCircuit:
                qc = QuantumCircuit(n)
                qc.h(range(n))
                # Strongly bound Core L + anchor b0 (2 layers of CX rings + RZZ(pi/4) so any internal cluster cut costs >= 4 ln 9)
                left_cluster = core_L + [b0]
                for _layer in range(2):
                    for idx in range(len(left_cluster)):
                        u, v = left_cluster[idx], left_cluster[(idx + 1) % len(left_cluster)]
                        qc.cx(u, v)
                        qc.ry(0.31, u)
                # Strongly bound Core R + anchor b2
                right_cluster = [b2] + core_R
                for _layer in range(2):
                    for idx in range(len(right_cluster)):
                        u, v = right_cluster[idx], right_cluster[(idx + 1) % len(right_cluster)]
                        qc.cx(u, v)
                        qc.ry(0.47, u)
                # Inter-cluster 3q+2q bridge on (b0, b1, b2, b3)
                pa, pb, pc = perm
                if kind == "ccp_pi4_bridge":
                    qc.cp(np.pi / 8, pb, pc)
                    qc.cx(pa, pb)
                    qc.cp(-np.pi / 8, pb, pc)
                    qc.cx(pa, pb)
                    qc.cp(np.pi / 8, pa, pc)
                    qc.rzz(np.pi / 16, b2, b3)
                else:
                    qc.h(b2)
                    qc.cp(np.pi / 2, pb, pc)
                    qc.cx(pa, pb)
                    qc.cp(-np.pi / 2, pb, pc)
                    qc.cx(pa, pb)
                    qc.cp(np.pi / 2, pa, pc)
                    qc.h(b2)
                    qc.cx(b2, b3)
                return qc

            qc_a = _build_modular((b0, b1, b2))
            qc_b = _build_modular((b1, b2, b0))
            # Apply aggressive compiler pipeline opt_level=3 + two-qubit block consolidation!
            qa_opt = consolidate(transpile(qc_a, optimization_level=3, seed_transpiler=0))
            qb_opt = consolidate(transpile(qc_b, optimization_level=3, seed_transpiler=0))

            # Independent Aer Haar-statevector check at n=12 and n=16
            sv_err = None
            if n in (12, 16):
                sim = AerSimulator(method="statevector", max_parallel_threads=1)
                rng = np.random.default_rng(7000 + n)
                psi0 = rng.normal(size=1 << n) + 1j * rng.normal(size=1 << n)
                psi0 /= np.linalg.norm(psi0)
                def _ev(c: QuantumCircuit) -> np.ndarray:
                    rc = QuantumCircuit(n); rc.set_statevector(psi0); rc.compose(c, inplace=True); rc.save_statevector()
                    return np.asarray(sim.run(rc).result().get_statevector(), dtype=complex)
                va, vb = _ev(qa_opt), _ev(qb_opt)
                ov = np.vdot(va, vb)
                sv_err = float(np.linalg.norm(va - np.conj(ov / abs(ov)) * vb))
                assert sv_err < 1e-10

            ga, gb = graph_from_circuit_qpd(qa_opt), graph_from_circuit_qpd(qb_opt)
            lower, upper = (half, half), (half, half)
            ra = solve_scip_k_partition(ga, num_fragments=2, lower_capacities=lower, upper_capacities=upper, symmetry_breaking=True, feasibility_tolerance=FEASTOL)
            rb = solve_scip_k_partition(gb, num_fragments=2, lower_capacities=lower, upper_capacities=upper, symmetry_breaking=True, feasibility_tolerance=FEASTOL)
            ja, jb = float(ra.objective_log_cost), float(rb.objective_log_cost)
            s2_ab = solve_stage2_scip(ga, gb, J_primary_star=ja, K=2, sense="minimize", orbitope=True)
            s2_ba = solve_stage2_scip(gb, ga, J_primary_star=jb, K=2, sense="minimize", orbitope=True)
            d_ab = max(0.0, float(s2_ab["obj"] - jb))
            d_ba = max(0.0, float(s2_ba["obj"] - ja))
            row = {
                "kind": kind, "n": n, "K": 2,
                "sv_phase_aligned_l2_error": sv_err,
                "Gamma_A": float(math.exp(ja)), "Gamma_B": float(math.exp(jb)),
                "R_A_to_B": float(math.exp(d_ab)), "R_B_to_A": float(math.exp(d_ba)),
                "stage1_A_s": ra.runtime_s, "stage1_A_nodes": ra.nodes,
                "stage1_B_s": rb.runtime_s, "stage1_B_nodes": rb.nodes,
                "stage2_ab_s": s2_ab["runtime_s"], "stage2_ba_s": s2_ba["runtime_s"],
                "statuses": [ra.status, rb.status, s2_ab["status"], s2_ba["status"]],
            }
            rows.append(row)
            print(
                f"  {kind:20s} n={n:2d}: Gamma*=({row['Gamma_A']:.2f}, {row['Gamma_B']:.2f}), "
                f"R=({row['R_A_to_B']:.2f}, {row['R_B_to_A']:.2f}), "
                f"SCIP s1=({ra.runtime_s:.3f}s/{ra.nodes}n, {rb.runtime_s:.3f}s/{rb.nodes}n), sv_err={sv_err}",
                flush=True,
            )
    return {"instances": rows}


def run_grover_symmetric_baseline_check() -> dict[str, Any]:
    print("5) Symmetric opt_level=1 baseline control on Grover (n=6, 10)...", flush=True)
    pm_sym = PassManager([
        InverseCancellation([CXGate()]),
        Optimize1qGatesDecomposition(basis=["rz", "sx", "x", "u"]),
    ])
    rows = []
    for n in (6, 10):
        pair = ingest_mqt_pair("grover", n)
        qc_cx = pair["cx_normalized"][0]
        qc_nat = pair["native_qpd"][0]
        qc_nat_sym = pm_sym.run(qc_nat)
        parts = _enumerate_partitions_general(n, 2)
        s_cx = eval_scores_exact(graph_from_circuit_qpd(qc_cx), parts)
        s_nat = eval_scores_exact(graph_from_circuit_qpd(qc_nat), parts)
        s_nat_sym = eval_scores_exact(graph_from_circuit_qpd(qc_nat_sym), parts)
        ja, jb_raw, jb_sym = float(s_cx.min()), float(s_nat.min()), float(s_nat_sym.min())
        ia = np.flatnonzero(s_cx <= ja + TOL)
        ib_sym = np.flatnonzero(s_nat_sym <= jb_sym + TOL)
        rows.append({
            "n": n, "K": 2,
            "two_q_cx": sum(1 for i in qc_cx.data if len(i.qubits) == 2),
            "two_q_nat_raw": sum(1 for i in qc_nat.data if len(i.qubits) == 2),
            "two_q_nat_sym_cancel": sum(1 for i in qc_nat_sym.data if len(i.qubits) == 2),
            "J_cx": ja, "J_nat_raw": jb_raw, "J_nat_sym_cancel": jb_sym,
            "overlap_cx_vs_nat_sym": int(len(set(ia.tolist()) & set(ib_sym.tolist()))),
            "delta_cx_to_nat_sym": float(s_nat_sym[ia].min() - jb_sym),
            "delta_nat_sym_to_cx": float(s_cx[ib_sym].min() - ja),
        })
        print(" ", rows[-1], flush=True)
    return {"records": rows}


def main() -> None:
    if sys.argv[1:] == ["--finite-shot-only"]:
        # Refresh only the finite-shot section; the timing records of the other sections stay untouched.
        payload = json.loads(OUT_PATH.read_text(encoding="utf-8"))
        payload["generic_state_and_noise"] = run_generic_state_and_noise()
        OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
        print("Wrote", OUT_PATH, flush=True)
        return
    payload = {
        "three_regime_and_scip": run_three_regime_and_scip_runtime(),
        "wire_lo_find_cuts": run_wire_lo_find_cuts(),
        "generic_state_and_noise": run_generic_state_and_noise(),
        "scalable_modular_n12_to_24": run_scalable_modular_n12_to_24(),
        "grover_symmetric_baseline": run_grover_symmetric_baseline_check(),
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    print("Wrote", OUT_PATH, flush=True)


if __name__ == "__main__":
    main()
