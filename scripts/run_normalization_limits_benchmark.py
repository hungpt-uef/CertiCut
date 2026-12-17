"""Comprehensive post-consolidation limits audit for CertiCut.

Evaluates:
1. Commuting four-qubit witness across theta = t*pi/32 (t=1..15) under four compiler pipelines.
2. Executable four-qubit Sleator-Weinfurter multi-qubit witness CCP(alpha)_{0,1,2} * RZZ(pi/16)_{2,3}
   for alpha in {pi/4, pi/2, pi} across eight compiler pipelines, with dense-operator equivalence
   and Weyl-oracle verification.
3. Algorithmic four-qubit reversible Toffoli carry-fanout witness CCX(0,1,2) * CX(2,3) across the
   same eight compiler pipelines (no synthetic small-angle gates).
4. Official Qiskit Addon Cutting find_cuts (qubits_per_subcircuit=2) on post-opt3+consolidated
   CCP(pi/4) and Toffoli carry-fanout representations, verifying minimum_reached=True.
5. Exact operator discrepancy and post-consolidation placement audit of the three seed-8 level-3
   local-resynthesis pairs excluded under Operator.equiv's default 1e-8 tolerance.

Output: results/audits/normalization_limits_extended.json
"""
from __future__ import annotations

import json
import math
import sys
from importlib.metadata import version
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))

from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import UnitaryGate
from qiskit.quantum_info import Operator, random_unitary
from qiskit.synthesis import TwoQubitWeylDecomposition
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import (
    Collect2qBlocks,
    CommutativeCancellation,
    CommutativeInverseCancellation,
    ConsolidateBlocks,
)
from qiskit_addon_cutting.automated_cut_finding import (
    DeviceConstraints,
    OptimizationParameters,
    find_cuts,
)
from qiskit_addon_cutting.qpd import QPDBasis

OUT_PATH = ROOT / "results" / "audits" / "normalization_limits_extended.json"
BALANCED_4 = ((0, 0, 1, 1), (0, 1, 0, 1), (0, 1, 1, 0))
TOL = 1e-8


def weyl_gamma_star(operation) -> float:
    """Optimal single-gate two-qubit QPD one-norm extent via Weyl decomposition."""
    w = TwoQubitWeylDecomposition(Operator(operation).data, fidelity=None)
    a, b, c = w.a, w.b, w.c
    ca, cb, cc = np.cos([a, b, c])
    sa, sb, sc = np.sin([a, b, c])
    u = np.array([
        ca * cb * cc + 1j * sa * sb * sc,
        ca * sb * sc + 1j * sa * cb * cc,
        sa * cb * sc + 1j * ca * sb * cc,
        sa * sb * cc + 1j * ca * cb * sc,
    ])
    assert np.isclose(np.sum(np.abs(u) ** 2), 1.0, atol=1e-12)
    return float(2.0 * np.sum(np.abs(u)) ** 2 - 1.0)


def consolidate_only(qc: QuantumCircuit) -> QuantumCircuit:
    return PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]).run(qc)


def comm_cancel_then_consolidate(qc: QuantumCircuit) -> QuantumCircuit:
    return PassManager([
        CommutativeCancellation(),
        Collect2qBlocks(),
        ConsolidateBlocks(force_consolidate=True),
    ]).run(qc)


def comm_inv_then_consolidate(qc: QuantumCircuit) -> QuantumCircuit:
    return PassManager([
        CommutativeInverseCancellation(),
        Collect2qBlocks(),
        ConsolidateBlocks(force_consolidate=True),
    ]).run(qc)


def _eight_pipelines():
    return {
        "raw": lambda c: c,
        "consolidate": consolidate_only,
        "commutative_cancellation_then_consolidate": comm_cancel_then_consolidate,
        "commutative_inverse_cancellation_then_consolidate": comm_inv_then_consolidate,
        "opt3_unrestricted_then_consolidate": lambda c: consolidate_only(
            transpile(c, optimization_level=3, seed_transpiler=0)
        ),
        "opt3_cx_then_consolidate": lambda c: consolidate_only(
            transpile(c, basis_gates=["rz", "sx", "x", "cx"], optimization_level=3, seed_transpiler=0)
        ),
        "opt3_cz_then_consolidate": lambda c: consolidate_only(
            transpile(c, basis_gates=["rz", "ry", "rx", "cz"], optimization_level=3, seed_transpiler=0)
        ),
        "opt3_rxx_then_consolidate": lambda c: consolidate_only(
            transpile(c, basis_gates=["rz", "ry", "rx", "rxx"], optimization_level=3, seed_transpiler=0)
        ),
    }


def score_4q(qc: QuantumCircuit) -> dict:
    edges: dict[tuple[int, int], float] = {}
    blocks = []
    max_weyl_err = 0.0
    for inst in qc.data:
        if len(inst.qubits) == 2:
            q0, q1 = [qc.find_bit(q).index for q in inst.qubits]
            e = (min(q0, q1), max(q0, q1))
            basis = QPDBasis.from_instruction(inst.operation)
            ov = float(basis.overhead)
            w_err = abs(float(basis.kappa) - weyl_gamma_star(inst.operation))
            max_weyl_err = max(max_weyl_err, w_err)
            edges[e] = edges.get(e, 0.0) + math.log(ov)
            blocks.append({"name": inst.operation.name, "wires": [q0, q1], "overhead": ov})
    scores = [
        float(sum(w for (u, v), w in edges.items() if p[u] != p[v]))
        for p in BALANCED_4
    ]
    return {
        "scores": scores,
        "edges": [[u, v, w] for (u, v), w in sorted(edges.items())],
        "block_count": len(blocks),
        "max_weyl_err": max_weyl_err,
    }


def compare_scores(sa: list[float], sb: list[float]) -> dict:
    a = np.asarray(sa, dtype=float)
    b = np.asarray(sb, dtype=float)
    ia = np.flatnonzero(a <= a.min() + TOL)
    ib = np.flatnonzero(b <= b.min() + TOL)
    d_ab = float(b[ia].min() - b.min())
    d_ba = float(a[ib].min() - a.min())
    return {
        "J_a": float(a.min()),
        "J_b": float(b.min()),
        "Gamma_a": float(math.exp(a.min())),
        "Gamma_b": float(math.exp(b.min())),
        "argmin_a": ia.tolist(),
        "argmin_b": ib.tolist(),
        "overlap": len(set(ia) & set(ib)),
        "delta_a_to_b": d_ab,
        "delta_b_to_a": d_ba,
        "R_a_to_b": float(math.exp(d_ab)),
        "R_b_to_a": float(math.exp(d_ba)),
        "edge_objectives_equal": bool(np.max(np.abs(a - b)) < TOL),
    }


def run_commuting_pass_comparison() -> dict:
    pipelines = {
        "consolidate": consolidate_only,
        "commutative_cancellation_then_consolidate": comm_cancel_then_consolidate,
        "commutative_inverse_cancellation_then_consolidate": comm_inv_then_consolidate,
        "opt_level_3_then_consolidate": lambda c: consolidate_only(
            transpile(c, optimization_level=3, seed_transpiler=0)
        ),
    }
    records = []
    for t in range(1, 16):
        theta = t * np.pi / 32
        a = QuantumCircuit(4)
        a.rzz(theta, 0, 1); a.rzz(np.pi / 4, 1, 2); a.rzz(-theta, 0, 1); a.rzz(np.pi / 16, 2, 3)
        b = QuantumCircuit(4)
        b.rzz(theta, 0, 1); b.rzz(-theta, 0, 1); b.rzz(np.pi / 4, 1, 2); b.rzz(np.pi / 16, 2, 3)
        assert Operator(a).equiv(Operator(b))
        row = {"theta_multiple_pi_over_32": t, "pipelines": {}}
        for pname, pfn in pipelines.items():
            ga, gb = pfn(a), pfn(b)
            assert Operator(a).equiv(Operator(ga)) and Operator(b).equiv(Operator(gb))
            da, db = score_4q(ga), score_4q(gb)
            row["pipelines"][pname] = {
                "comparison": compare_scores(da["scores"], db["scores"]),
                "blocks_a": da["block_count"],
                "blocks_b": db["block_count"],
                "max_weyl_err": max(da["max_weyl_err"], db["max_weyl_err"]),
            }
        records.append(row)
    summary = {}
    for pname in pipelines:
        summary[pname] = {
            "objectives_equal_count": sum(
                int(r["pipelines"][pname]["comparison"]["edge_objectives_equal"]) for r in records
            ),
            "disjoint_count": sum(
                int(r["pipelines"][pname]["comparison"]["overlap"] == 0) for r in records
            ),
            "max_weyl_err": max(r["pipelines"][pname]["max_weyl_err"] for r in records),
        }
    return {"summary": summary, "records": records}


def build_sleator_weinfurter_ccp(alpha: float, a: int, b: int, c: int, phi_23: float = np.pi / 16) -> QuantumCircuit:
    qc = QuantumCircuit(4)
    qc.cp(alpha / 2.0, b, c)
    qc.cx(a, b)
    qc.cp(-alpha / 2.0, b, c)
    qc.cx(a, b)
    qc.cp(alpha / 2.0, a, c)
    qc.rzz(phi_23, 2, 3)
    return qc


def build_toffoli_carry_fanout(a: int, b: int, c: int) -> QuantumCircuit:
    """Four-qubit reversible Toffoli carry-fanout circuit: CCX(0,1,2) followed by CX(2,3)."""
    qc = QuantumCircuit(4)
    qc.h(2)
    qc.cp(np.pi / 2.0, b, c)
    qc.cx(a, b)
    qc.cp(-np.pi / 2.0, b, c)
    qc.cx(a, b)
    qc.cp(np.pi / 2.0, a, c)
    qc.h(2)
    qc.cx(2, 3)
    return qc


def _audit_pair_across_8_pipelines(qc_a: QuantumCircuit, qc_b: QuantumCircuit) -> dict:
    assert Operator(qc_a).equiv(Operator(qc_b))
    ga_fp, gb_fp = consolidate_only(qc_a), consolidate_only(qc_b)
    base_a, base_b = score_4q(ga_fp)["scores"], score_4q(gb_fp)["scores"]
    for _ in range(3):
        ga_fp, gb_fp = consolidate_only(ga_fp), consolidate_only(gb_fp)
        assert np.allclose(score_4q(ga_fp)["scores"], base_a, atol=1e-12)
        assert np.allclose(score_4q(gb_fp)["scores"], base_b, atol=1e-12)

    pipe_results = {}
    for pname, pfn in _eight_pipelines().items():
        ga, gb = pfn(qc_a), pfn(qc_b)
        assert Operator(qc_a).equiv(Operator(ga))
        assert Operator(qc_b).equiv(Operator(gb))
        da, db = score_4q(ga), score_4q(gb)
        pipe_results[pname] = {
            "comparison": compare_scores(da["scores"], db["scores"]),
            "a": da,
            "b": db,
            "max_weyl_err": max(da["max_weyl_err"], db["max_weyl_err"]),
        }
    return pipe_results


def run_multiqubit_ccp_witness() -> dict:
    cases = []
    for label, alpha in [("pi/4", np.pi / 4), ("pi/2", np.pi / 2), ("pi", np.pi)]:
        qc_a = build_sleator_weinfurter_ccp(alpha, 0, 1, 2)
        qc_b = build_sleator_weinfurter_ccp(alpha, 1, 2, 0)
        cases.append({
            "alpha_label": label,
            "alpha_rad": float(alpha),
            "phi_23_rad": float(np.pi / 16),
            "dense_operator_equiv": True,
            "fixed_point_verified_passes": 3,
            "pipelines": _audit_pair_across_8_pipelines(qc_a, qc_b),
        })
    return {"partitions": [list(p) for p in BALANCED_4], "cases": cases}


def run_algorithmic_toffoli_carry_fanout() -> dict:
    qc_a = build_toffoli_carry_fanout(0, 1, 2)
    qc_b = build_toffoli_carry_fanout(1, 2, 0)
    # Verify exact semantic equivalence against Qiskit's built-in CCX(0,1,2) + CX(2,3)
    ref = QuantumCircuit(4)
    ref.ccx(0, 1, 2)
    ref.cx(2, 3)
    assert Operator(ref).equiv(Operator(qc_a))
    assert Operator(ref).equiv(Operator(qc_b))
    return {
        "circuit_description": "Four-qubit reversible Toffoli carry-fanout: CCX(0,1,2) followed by CX(2,3)",
        "dense_operator_equiv_to_ccx_cx": True,
        "fixed_point_verified_passes": 3,
        "pipelines": _audit_pair_across_8_pipelines(qc_a, qc_b),
    }


def _run_find_cuts_2q(qc: QuantumCircuit) -> dict:
    qc_opt = consolidate_only(transpile(qc, optimization_level=3, seed_transpiler=0))
    res, meta = find_cuts(
        qc_opt,
        OptimizationParameters(seed=0, max_gamma=float("inf"), max_backjumps=10000, gate_lo=True, wire_lo=False),
        DeviceConstraints(qubits_per_subcircuit=2),
    )
    cuts = []
    cut_edges = set()
    for inst in res.data:
        if inst.operation.name == "qpd_2q":
            wires = [res.find_bit(q).index for q in inst.qubits]
            cuts.append({"wires": wires, "overhead": float(inst.operation.basis.overhead)})
            cut_edges.add(tuple(sorted(wires)))
    # Derive connected components of uncut edges among the 4 qubits
    uncut_edges = set()
    for inst in qc_opt.data:
        if len(inst.qubits) == 2:
            e = tuple(sorted(qc_opt.find_bit(q).index for q in inst.qubits))
            if e not in cut_edges:
                uncut_edges.add(e)
    return {
        "minimum_reached": bool(meta["minimum_reached"]),
        "sampling_overhead": float(meta["sampling_overhead"]),
        "cut_count": len(cuts),
        "cuts": cuts,
        "uncut_edges": [list(e) for e in sorted(uncut_edges)],
    }


def run_official_find_cuts_executable_witnesses() -> dict:
    return {
        "ccp_pi4": {
            "rep_A": _run_find_cuts_2q(build_sleator_weinfurter_ccp(np.pi / 4, 0, 1, 2)),
            "rep_B": _run_find_cuts_2q(build_sleator_weinfurter_ccp(np.pi / 4, 1, 2, 0)),
        },
        "toffoli_carry_fanout": {
            "rep_A": _run_find_cuts_2q(build_toffoli_carry_fanout(0, 1, 2)),
            "rep_B": _run_find_cuts_2q(build_toffoli_carry_fanout(1, 2, 0)),
        },
    }


def run_seed8_level3_outlier_audit() -> list[dict]:
    """Quantify the exact operator error and post-consolidation R of the 3 excluded seed-8 level-3 pairs."""
    rng = np.random.default_rng(8)
    source = QuantumCircuit(4)
    for j in range(8):
        u, v = rng.choice(4, 2, replace=False)
        source.append(UnitaryGate(random_unitary(4, seed=8 * 100 + j)), [int(u), int(v)])
    u0 = Operator(source).data
    base_scores = score_4q(consolidate_only(source))["scores"]
    rows = []
    for basis in (["rz", "sx", "x", "cx"], ["rz", "ry", "rx", "cz"], ["rz", "ry", "rx", "rxx"]):
        tc = transpile(source, basis_gates=basis, optimization_level=3, seed_transpiler=0)
        u1 = Operator(tc).data
        ip = np.vdot(u0, u1)
        phase = ip / abs(ip)
        diff = u0 - np.conj(phase) * u1
        grouped = consolidate_only(tc)
        g_scores = score_4q(grouped)["scores"]
        cmp = compare_scores(base_scores, g_scores)
        rows.append({
            "seed": 8,
            "basis": basis[-1],
            "optimization_level": 3,
            "default_operator_equiv": bool(Operator(source).equiv(Operator(tc))),
            "phase_aligned_max_abs_error": float(np.max(np.abs(diff))),
            "phase_aligned_frobenius_error": float(np.linalg.norm(diff)),
            "post_consolidation_max_objective_delta": float(np.max(np.abs(np.asarray(base_scores) - np.asarray(g_scores)))),
            "comparison": cmp,
        })
    return rows


def main() -> None:
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "versions": {p: version(p) for p in ("qiskit", "qiskit-addon-cutting")},
        "commuting_witness_pass_audit": run_commuting_pass_comparison(),
        "multiqubit_ccp_witness": run_multiqubit_ccp_witness(),
        "algorithmic_toffoli_carry_fanout": run_algorithmic_toffoli_carry_fanout(),
        "official_find_cuts_executable": run_official_find_cuts_executable_witnesses(),
        "seed8_level3_outlier_audit": run_seed8_level3_outlier_audit(),
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    print("Wrote", OUT_PATH, flush=True)
    tf = payload["algorithmic_toffoli_carry_fanout"]["pipelines"]["consolidate"]["comparison"]
    tf_all = all(v["comparison"]["overlap"] == 0 for v in payload["algorithmic_toffoli_carry_fanout"]["pipelines"].values())
    print(f"Toffoli carry-fanout: all_8_disjoint={tf_all} Gamma*=({tf['Gamma_a']:.2f},{tf['Gamma_b']:.2f}) R=({tf['R_a_to_b']:.3f},{tf['R_b_to_a']:.3f})", flush=True)
    print("find_cuts CCP(pi/4):", payload["official_find_cuts_executable"]["ccp_pi4"], flush=True)
    print("find_cuts Toffoli:", payload["official_find_cuts_executable"]["toffoli_carry_fanout"], flush=True)
    print("seed8_level3:", [(r["basis"], round(r["phase_aligned_max_abs_error"], 10), round(r["phase_aligned_frobenius_error"], 9), r["comparison"]["overlap"], r["comparison"]["R_a_to_b"]) for r in payload["seed8_level3_outlier_audit"]], flush=True)


if __name__ == "__main__":
    main()
