"""Extended representation-sensitivity audits:
1. Exact scale-invariant regret and stability bounds across all 96 canonical records
   (inf_{beta>0} ||w^(b) - beta w^(a)||_1 and kappa_scale = inf_{alpha>0} ||alpha w^(b) - w^(a)||_1 / m_a).
2. Virtual-SWAP ablation on all three audited QPE reversal records: (6,2), (14,2), (14,3).
3. Non-uniform weighted QAOA audit (30 seeded p=1,2 instances across n in {6,8,10}, plus
   a deterministic executable 6-qubit p=1 weighted-MaxCut witness).
4. Relative-tolerance SCIP Stage-2 verification (tau_opt = max(1e-8, 1e-11 * |J*|))
   across all six medium-tier Grover records.

Output: results/audits/scale_swap_qaoa_audit.json
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))

from mqt.bench import BenchmarkLevel, get_benchmark
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import Operator
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import Collect2qBlocks, ConsolidateBlocks
from qiskit_addon_cutting.qpd import QPDBasis

from certicut.circuits.ingestion import _decompose_to_two_qubits, ingest_mqt_pair
from certicut.graph.interaction import build_interaction_graph
from run_e12_representation_placement_regret import (
    SCIP_FEASIBILITY_TOLERANCE,
    _enumerate_partitions_general,
    _near_balanced_capacities,
    _solve_cross_representation_mip,
)

OUT_PATH = ROOT / "results" / "audits" / "scale_swap_qaoa_audit.json"
TOL = 1e-8


def consolidate_only(qc: QuantumCircuit) -> QuantumCircuit:
    return PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]).run(qc)


def min_scaled_l1(wa: np.ndarray, wb: np.ndarray) -> tuple[float, float]:
    """Exact inf_{alpha > 0} ||alpha * wb - wa||_1 via weighted median."""
    wa = np.asarray(wa, dtype=float)
    wb = np.asarray(wb, dtype=float)
    mask = wb > 0
    if not np.any(mask):
        return float(np.sum(np.abs(wa))), 0.0
    ratios = wa[mask] / wb[mask]
    weights = wb[mask]
    order = np.argsort(ratios)
    ratios_s = ratios[order]
    weights_s = weights[order]
    cum = np.cumsum(weights_s)
    idx = int(np.searchsorted(cum, 0.5 * weights_s.sum()))
    alpha_med = float(ratios_s[min(idx, len(ratios_s) - 1)])
    candidates = []
    if alpha_med > 0:
        candidates.append(alpha_med)
    pos = ratios_s[ratios_s > 0]
    if len(pos) > 0:
        candidates.append(float(pos[0]))
    best_val = float(np.sum(np.abs(wa)))
    best_alpha = 0.0
    for a in candidates:
        val = float(np.sum(np.abs(a * wb - wa)))
        if val < best_val:
            best_val = val
            best_alpha = a
    return best_val, best_alpha


def eval_circuit_partitions(qc: QuantumCircuit, parts) -> np.ndarray:
    edges: dict[tuple[int, int], float] = {}
    for inst in qc.data:
        if len(inst.qubits) == 2:
            q0, q1 = [qc.find_bit(q).index for q in inst.qubits]
            e = (min(q0, q1), max(q0, q1))
            edges[e] = edges.get(e, 0.0) + math.log(float(QPDBasis.from_instruction(inst.operation).overhead))
    return np.array([sum(w for (u, v), w in edges.items() if p[u] != p[v]) for p in parts], dtype=float)


def compare_scores(sa: np.ndarray, sb: np.ndarray) -> dict:
    ia = np.flatnonzero(sa <= sa.min() + TOL)
    ib = np.flatnonzero(sb <= sb.min() + TOL)
    d_ab = float(sb[ia].min() - sb.min())
    d_ba = float(sa[ib].min() - sa.min())
    return {
        "J_a": float(sa.min()),
        "J_b": float(sb.min()),
        "Gamma_a": float(math.exp(sa.min())) if sa.min() < 700 else None,
        "Gamma_b": float(math.exp(sb.min())) if sb.min() < 700 else None,
        "argmin_a_count": len(ia),
        "argmin_b_count": len(ib),
        "overlap": len(set(ia) & set(ib)),
        "delta_a_to_b": d_ab,
        "delta_b_to_a": d_ba,
        "R_a_to_b": float(math.exp(d_ab)) if d_ab < 700 else None,
        "R_b_to_a": float(math.exp(d_ba)) if d_ba < 700 else None,
        "edge_objectives_equal": bool(np.max(np.abs(sa - sb)) < TOL),
    }


def audit_scale_bounds_96() -> dict:
    recs = json.loads((ROOT / "results/e12_representation_placement_regret.json").read_text(encoding="utf-8"))
    graph_cache = {}
    rows = []
    old_exh = {"a_to_b": 0, "b_to_a": 0, "either": 0}
    new_exh = {"a_to_b": 0, "b_to_a": 0, "either": 0}
    for r in recs:
        fam, n, K = r["family"], r["n"], r["K"]
        if (fam, n) not in graph_cache:
            pair = ingest_mqt_pair(fam, n)
            ga = build_interaction_graph(pair["cx_normalized"][0], cost_model="qiskit_qpd")
            gb = build_interaction_graph(pair["native_qpd"][0], cost_model="qiskit_qpd")
            ea = {(min(e.u, e.v), max(e.u, e.v)): e.qpd_log_cost for e in ga.edges}
            eb = {(min(e.u, e.v), max(e.u, e.v)): e.qpd_log_cost for e in gb.edges}
            all_e = sorted(set(ea) | set(eb))
            wa = np.array([ea.get(e, 0.0) for e in all_e], dtype=float)
            wb = np.array([eb.get(e, 0.0) for e in all_e], dtype=float)
            graph_cache[(fam, n)] = (wa, wb)
        wa, wb = graph_cache[(fam, n)]
        raw_l1 = float(np.sum(np.abs(wb - wa)))
        assert abs(raw_l1 - r["weight_perturbation_l1"]) < 1e-6

        stab_ab, alpha_ab = min_scaled_l1(wa, wb)
        stab_ba, alpha_ba = min_scaled_l1(wb, wa)
        reg_ab = stab_ba  # inf_{beta>0} ||wb - beta*wa||_1
        reg_ba = stab_ab  # inf_{beta>0} ||wa - beta*wb||_1
        assert r["delta_a_to_b"] <= reg_ab + 1e-7
        assert r["delta_b_to_a"] <= reg_ba + 1e-7

        ma, mb = r["margin_a"], r["margin_b"]
        kappa_old_a = (0.0 if ma == float("inf") else raw_l1 / ma) if (ma is not None and ma > 0) else None
        kappa_old_b = (0.0 if mb == float("inf") else raw_l1 / mb) if (mb is not None and mb > 0) else None
        kappa_new_a = (0.0 if ma == float("inf") else stab_ab / ma) if (ma is not None and ma > 0) else None
        kappa_new_b = (0.0 if mb == float("inf") else stab_ba / mb) if (mb is not None and mb > 0) else None

        if r["tier"] == "exact":
            oa = kappa_old_a is not None and kappa_old_a < 1.0
            ob = kappa_old_b is not None and kappa_old_b < 1.0
            na = kappa_new_a is not None and kappa_new_a < 1.0
            nb = kappa_new_b is not None and kappa_new_b < 1.0
            old_exh["a_to_b"] += int(oa); old_exh["b_to_a"] += int(ob); old_exh["either"] += int(oa or ob)
            new_exh["a_to_b"] += int(na); new_exh["b_to_a"] += int(nb); new_exh["either"] += int(na or nb)
            if na or nb:
                assert r["has_shared_optimum"] is True

        rows.append({
            "family": fam,
            "n": n,
            "K": K,
            "tier": r["tier"],
            "raw_l1": raw_l1,
            "scale_regret_bound_a_to_b": reg_ab,
            "scale_regret_bound_b_to_a": reg_ba,
            "scale_stability_mismatch_a_to_b": stab_ab,
            "scale_stability_mismatch_b_to_a": stab_ba,
            "alpha_star_a_to_b": alpha_ab,
            "alpha_star_b_to_a": alpha_ba,
            "kappa_old_a_to_b": kappa_old_a,
            "kappa_old_b_to_a": kappa_old_b,
            "kappa_scale_a_to_b": kappa_new_a,
            "kappa_scale_b_to_a": kappa_new_b,
            "delta_a_to_b": r["delta_a_to_b"],
            "delta_b_to_a": r["delta_b_to_a"],
        })
    return {
        "total_records": len(rows),
        "exact_tier_count": sum(1 for r in rows if r["tier"] == "exact"),
        "exact_certified_raw_l1": old_exh,
        "exact_certified_scale_invariant": new_exh,
        "records": rows,
    }


def audit_qpe_virtual_swap() -> list[dict]:
    rows = []
    for n, k in [(6, 2), (14, 2), (14, 3)]:
        raw_qpe = get_benchmark("qpeexact", BenchmarkLevel.ALG, n).remove_final_measurements(inplace=False)
        nat = _decompose_to_two_qubits(raw_qpe)
        perm = list(range(n))
        no_swap = QuantumCircuit(n)
        swap_count = 0
        for inst in nat.data:
            if inst.operation.name == "swap":
                swap_count += 1
                q0, q1 = [nat.find_bit(q).index for q in inst.qubits]
                perm[q0], perm[q1] = perm[q1], perm[q0]
            else:
                mapped = [no_swap.qubits[perm[nat.find_bit(q).index]] for q in inst.qubits]
                no_swap.append(inst.operation, mapped)
        cx_ns = transpile(no_swap, basis_gates=["rz", "sx", "x", "cx"], optimization_level=1, seed_transpiler=0)
        parts = _enumerate_partitions_general(n, k)
        s_cx = eval_circuit_partitions(cx_ns, parts)
        s_nat = eval_circuit_partitions(no_swap, parts)
        s_cx_g = eval_circuit_partitions(consolidate_only(cx_ns), parts)
        s_nat_g = eval_circuit_partitions(consolidate_only(no_swap), parts)
        rows.append({
            "family": "qpeexact",
            "n": n,
            "K": k,
            "swaps_absorbed": swap_count,
            "two_qubit_counts_raw": {
                "cx": sum(1 for inst in cx_ns.data if len(inst.qubits) == 2),
                "native": sum(1 for inst in no_swap.data if len(inst.qubits) == 2),
            },
            "raw": compare_scores(s_cx, s_nat),
            "grouped": compare_scores(s_cx_g, s_nat_g),
        })
    return rows


def audit_nonuniform_qaoa() -> dict:
    # 1. Deterministic 6-qubit p=1 weighted MaxCut executable witness
    edges_p1 = [
        (0, 3, np.pi / 4), (1, 4, np.pi / 4),
        (0, 1, np.pi / 16), (1, 2, np.pi / 16), (2, 0, np.pi / 16),
        (3, 4, np.pi / 16), (4, 5, np.pi / 16), (5, 3, np.pi / 16),
    ]
    qc_nat_p1 = QuantumCircuit(6)
    qc_nat_p1.h(range(6))
    for u, v, ang in edges_p1:
        qc_nat_p1.rzz(ang, u, v)
    for q in range(6):
        qc_nat_p1.rx(0.4, q)
    qc_cx_p1 = transpile(qc_nat_p1, basis_gates=["rz", "sx", "x", "cx"], optimization_level=1, seed_transpiler=0)
    assert Operator(qc_nat_p1).equiv(Operator(qc_cx_p1))
    parts6 = _enumerate_partitions_general(6, 2)
    p1_raw = compare_scores(eval_circuit_partitions(qc_cx_p1, parts6), eval_circuit_partitions(qc_nat_p1, parts6))
    p1_grp = compare_scores(
        eval_circuit_partitions(consolidate_only(qc_cx_p1), parts6),
        eval_circuit_partitions(consolidate_only(qc_nat_p1), parts6),
    )

    # 2. Seeded 30-instance sweep across n in {6,8,10}, p in {1,2}, 5 seeds
    angles_palette = [np.pi / 16, np.pi / 8, np.pi / 4]
    sweep = []
    for n in (6, 8, 10):
        parts = _enumerate_partitions_general(n, 2)
        for seed in range(5):
            r = np.random.default_rng(1000 * n + seed)
            edges_list = [(i, (i + 1) % n, float(angles_palette[r.integers(0, 3)])) for i in range(n)]
            for _ in range(n // 2):
                u, v = sorted(r.choice(n, size=2, replace=False).tolist())
                if not any(a == u and b == v for a, b, _ in edges_list):
                    edges_list.append((u, v, float(angles_palette[r.integers(0, 3)])))
            for p_layers in (1, 2):
                qc_nat = QuantumCircuit(n)
                qc_nat.h(range(n))
                layer_scales = [1.0] if p_layers == 1 else [0.5, 1.0]
                for lscale in layer_scales:
                    for u, v, ang in edges_list:
                        qc_nat.rzz(ang * lscale, u, v)
                    for q in range(n):
                        qc_nat.rx(0.35 * lscale, q)
                qc_cx = transpile(qc_nat, basis_gates=["rz", "sx", "x", "cx"], optimization_level=1, seed_transpiler=0)
                if n <= 8:
                    assert Operator(qc_nat).equiv(Operator(qc_cx))
                raw_cmp = compare_scores(eval_circuit_partitions(qc_cx, parts), eval_circuit_partitions(qc_nat, parts))
                grp_cmp = compare_scores(
                    eval_circuit_partitions(consolidate_only(qc_cx), parts),
                    eval_circuit_partitions(consolidate_only(qc_nat), parts),
                )
                sweep.append({"n": n, "seed": seed, "p_layers": p_layers, "raw": raw_cmp, "grouped": grp_cmp})

    return {
        "p1_weighted_6q_witness": {
            "n": 6,
            "K": 2,
            "dense_operator_equiv": True,
            "raw": p1_raw,
            "grouped": p1_grp,
        },
        "seeded_sweep_summary": {
            "total": len(sweep),
            "raw_disjoint_count": sum(int(x["raw"]["overlap"] == 0) for x in sweep),
            "grouped_disjoint_count": sum(int(x["grouped"]["overlap"] == 0) for x in sweep),
            "grouped_objectives_equal_count": sum(int(x["grouped"]["edge_objectives_equal"]) for x in sweep),
        },
        "seeded_sweep": sweep,
    }


def audit_grover_relative_tolerance() -> list[dict]:
    recs = json.loads((ROOT / "results/e12_representation_placement_regret.json").read_text(encoding="utf-8"))
    grover_med = [r for r in recs if r["family"] == "grover" and r["n"] in (12, 14, 16)]
    out = []
    for r in grover_med:
        n, K = r["n"], r["K"]
        pair = ingest_mqt_pair("grover", n)
        ga = build_interaction_graph(pair["cx_normalized"][0], cost_model="qiskit_qpd")
        gb = build_interaction_graph(pair["native_qpd"][0], cost_model="qiskit_qpd")
        lo, hi = _near_balanced_capacities(n, K)
        tau_a = max(1e-8, 1e-11 * abs(r["J_a_star"]))
        tau_b = max(1e-8, 1e-11 * abs(r["J_b_star"]))
        cb_a, _, st_ab = _solve_cross_representation_mip(
            ga, gb, J_primary_star=r["J_a_star"], num_fragments=K,
            lower_capacities=lo, upper_capacities=hi, tau_opt=tau_a,
            feasibility_tolerance=SCIP_FEASIBILITY_TOLERANCE, time_limit_s=60.0,
        )
        ca_b, _, st_ba = _solve_cross_representation_mip(
            gb, ga, J_primary_star=r["J_b_star"], num_fragments=K,
            lower_capacities=lo, upper_capacities=hi, tau_opt=tau_b,
            feasibility_tolerance=SCIP_FEASIBILITY_TOLERANCE, time_limit_s=60.0,
        )
        d_ab_new = float(cb_a - r["J_b_star"])
        d_ba_new = float(ca_b - r["J_a_star"])
        assert abs(d_ab_new - r["delta_a_to_b"]) < 1e-5
        assert abs(d_ba_new - r["delta_b_to_a"]) < 1e-5
        out.append({
            "n": n,
            "K": K,
            "tau_a": tau_a,
            "tau_b": tau_b,
            "old_delta_a_to_b": r["delta_a_to_b"],
            "old_delta_b_to_a": r["delta_b_to_a"],
            "reltol_delta_a_to_b": d_ab_new,
            "reltol_delta_b_to_a": d_ba_new,
            "statuses": [st_ab, st_ba],
        })
    return out


def main() -> None:
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    print("Running scale-invariant bounds audit across 96 records...", flush=True)
    scale_res = audit_scale_bounds_96()
    print("  Exact certified raw vs scale:", scale_res["exact_certified_raw_l1"], "->", scale_res["exact_certified_scale_invariant"], flush=True)

    print("Running QPE virtual-SWAP ablation...", flush=True)
    swap_res = audit_qpe_virtual_swap()
    for s in swap_res:
        print(f"  QPE ({s['n']},{s['K']}): swaps={s['swaps_absorbed']} raw_overlap={s['raw']['overlap']} raw_R_ba={s['raw']['R_b_to_a']:.3f}", flush=True)

    print("Running non-uniform weighted QAOA audit...", flush=True)
    qaoa_res = audit_nonuniform_qaoa()
    print("  p=1 6q witness:", qaoa_res["p1_weighted_6q_witness"]["raw"], flush=True)
    print("  30-instance sweep:", qaoa_res["seeded_sweep_summary"], flush=True)

    print("Running Grover relative-tolerance SCIP audit...", flush=True)
    grover_res = audit_grover_relative_tolerance()
    print(f"  Verified {len(grover_res)} medium Grover records.", flush=True)

    payload = {
        "scale_invariant_bounds_96": scale_res,
        "qpe_virtual_swap_ablation": swap_res,
        "nonuniform_qaoa_audit": qaoa_res,
        "grover_relative_tolerance_audit": grover_res,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    print("Wrote", OUT_PATH, flush=True)


if __name__ == "__main__":
    main()
