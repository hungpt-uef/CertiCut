"""Phase 1 RACF Benchmark Suite: Multi-Qubit Counterexamples, Modular Circuits, Arithmetic & Grover.

Evaluates Representation-Aware Cut Finding (RACF) across:
1. Four-qubit multi-qubit counterexamples: CCP(pi/4), CCP(pi/2), CCZ, Toffoli carry-fanout.
2. Scalable modular two-cluster circuits (n in {12, 16, 20, 24}, balanced K=2) after full
   transpile(opt_level=3) + ConsolidateBlocks, testing certified 3-qubit lifting + RACF.
3. Natural algorithmic multi-qubit circuits:
   - Cuccaro ripple-carry Toffoli adders (CDKMRippleCarryAdder, n in {6, 8, 10, 12}, K=2).
   - Controlled-Draper QFT phase-addition core (Beauregard 2003 / Shor arithmetic, n in {5, 7, 9},
     mixing CCZ=CCP(pi) with small-angle CCP(pi/2^k) in the same circuit!).
   - Small Grover search (1 iteration, n in {4, 5, 6}, balanced K=2, explicit MCZ oracle+diffuser).
   - 4-qubit C^3P(pi/4) and C^3X benchmark circuits (n=6, 8, K=2).

Baselines compared:
All columns start from ONE logical circuit per row (multi-qubit gates intact).
- Fixed SW Rep. A & Rep. B (consolidated 2q-QPD MIP); 'best fixed' = the better of the two
- Compiled: transpile(logical, rz/sx/x/cx, opt_level=3, qubits_initially_zero=False) + ConsolidateBlocks (2q-QPD MIP)
- Official Qiskit Addon Cutting find_cuts (gate_lo=True, wire_lo=True) on that same compiled circuit
- RACF (SW + Schumann, 1 ancilla) both with the ancilla counted against fragment width and with +1 width
- RACF (SW-only, 0 ancillas, pure 2q-QPD executable)
- RACF (SW + Ufrecht 2023 direct ZX, 0 ancillas)
- RACF (SW + Schumann 2025 direct ZX, 1 clean ancilla)
- Tamura et al. (2026, arXiv:2603.26278) analytical fixed-partition comparison on cut MCX/CCX gates:
  exact-unitary dec2A (2 clean ancillas, Gamma=81/cut) and dirty-ancilla dec2Ad (2 ancillas, Gamma=9/cut)
  evaluated on the fixed Qiskit-lowered partition (since Tamura et al. optimize decomposition given a fixed cut).

Outputs:
- results/racf/racf_phase1_benchmark.json
- results/racf/RACF_PHASE1_REPORT.md
"""

from __future__ import annotations

import json
import math
import sys
from importlib.metadata import version
from pathlib import Path
from typing import Any

from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import CDKMRippleCarryAdder, QFTGate
from qiskit.quantum_info import Operator
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import Collect2qBlocks, ConsolidateBlocks
from qiskit_addon_cutting.automated_cut_finding import (
    DeviceConstraints,
    OptimizationParameters,
    find_cuts,
)

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from certicut.costs.multi_qubit import extract_racf_structure
from certicut.graph.interaction import build_interaction_graph
from certicut.optimization.k_partition import solve_scip_k_partition
from certicut.optimization.racf import RACFResult, solve_racf


OUT_DIR = ROOT / "results" / "racf"
OUT_JSON = OUT_DIR / "racf_phase1_benchmark.json"
OUT_MD = OUT_DIR / "RACF_PHASE1_REPORT.md"


def consolidate(qc: QuantumCircuit) -> QuantumCircuit:
    return PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]).run(qc)


def lower_to_2q_opt3_consolidated(qc: QuantumCircuit) -> QuantumCircuit:
    # qubits_initially_zero=False: Qiskit may not use idle qubits as clean |0> helpers, so the
    # compiled circuit implements the same unitary as the logical one (this matters only for C^3X).
    t = transpile(qc, basis_gates=["rz", "sx", "x", "cx"], optimization_level=3, seed_transpiler=0,
                  qubits_initially_zero=False)
    return consolidate(t)


def solve_fixed_2q_mip(qc_2q: QuantumCircuit, k: int, lower: tuple[int, ...], upper: tuple[int, ...]) -> dict[str, Any]:
    g = build_interaction_graph(qc_2q, cost_model="qiskit_qpd")
    res = solve_scip_k_partition(
        g, num_fragments=k, lower_capacities=lower, upper_capacities=upper, time_limit_s=60.0
    )
    return {
        "status": res.status,
        "log_cost": res.objective_log_cost,
        "gamma": res.gamma,
        "partition": list(res.partition) if res.partition is not None else None,
        "runtime_s": res.runtime_s,
        "nodes": res.nodes,
    }


def run_official_find_cuts(qc_2q: QuantumCircuit, max_width: int, *, wire_lo: bool = True) -> dict[str, Any]:
    try:
        _, metadata = find_cuts(
            qc_2q,
            OptimizationParameters(seed=0, gate_lo=True, wire_lo=wire_lo, max_backjumps=10_000),
            DeviceConstraints(qubits_per_subcircuit=max_width),
        )
        return {
            "gamma": float(metadata["sampling_overhead"]),
            "minimum_reached": bool(metadata["minimum_reached"]),
            "cuts": len(metadata["cuts"]),
            "wire_cuts": sum(1 for c in metadata["cuts"] if c[0] == "Wire Cut"),
            "gate_cuts": sum(1 for c in metadata["cuts"] if c[0] == "Gate Cut"),
        }
    except Exception as exc:
        return {"error": str(exc)}


def sw_ccp_circuit(n: int, perm: tuple[int, int, int], alpha: float) -> QuantumCircuit:
    a, b, c = perm
    qc = QuantumCircuit(n)
    qc.cp(alpha / 2.0, b, c)
    qc.cx(a, b)
    qc.cp(-alpha / 2.0, b, c)
    qc.cx(a, b)
    qc.cp(alpha / 2.0, a, c)
    return qc


def build_modular_bridge(n: int, bridge: str, perm: tuple[int, int, int], *, native: bool = False) -> QuantumCircuit:
    h = n // 2
    b0, b1, b2, b3 = h - 2, h - 1, h, h + 1
    left_cluster = list(range(0, h - 1))
    right_cluster = [h, *range(h + 2, n)]
    qc = QuantumCircuit(n)
    for q in range(n):
        qc.h(q)
    for _ in range(2):
        for i in range(len(left_cluster)):
            qc.cx(left_cluster[i], left_cluster[(i + 1) % len(left_cluster)])
        for q in left_cluster:
            qc.ry(0.31, q)
        for i in range(len(right_cluster)):
            qc.cx(right_cluster[i], right_cluster[(i + 1) % len(right_cluster)])
        for q in right_cluster:
            qc.ry(0.47, q)
    wires = (b0, b1, b2)
    mp = tuple(wires[i] for i in perm)
    if native:
        if bridge == "ccp_pi4":
            qc.mcp(math.pi / 4.0, [b0, b1], b2)
            qc.rzz(math.pi / 16.0, b2, b3)
        elif bridge == "toffoli":
            qc.ccx(b0, b1, b2)
            qc.cx(b2, b3)
        else:
            raise ValueError(bridge)
        return qc
    if bridge == "ccp_pi4":
        qc.compose(sw_ccp_circuit(n, mp, math.pi / 4.0), inplace=True)
        qc.rzz(math.pi / 16.0, b2, b3)
    elif bridge == "toffoli":
        qc.h(b2)
        qc.compose(sw_ccp_circuit(n, mp, math.pi), inplace=True)
        qc.h(b2)
        qc.cx(b2, b3)
    else:
        raise ValueError(bridge)
    return qc


def build_cuccaro_adder(num_bits: int) -> QuantumCircuit:
    return CDKMRippleCarryAdder(num_bits, kind="half").decompose(reps=2)


def build_controlled_draper_core(num_bits: int) -> QuantumCircuit:
    """Controlled Draper QFT adder (Beauregard 2003): 1 control + b-bit a + b-bit b register.

    Applies QFT on register b, then controlled-CP(2*pi / 2^(k-j+1)) = CCP gates from (ctrl, a_j)
    to b_k for all 0 <= j <= k < b, followed by inverse QFT on register b.
    Contains both CCZ (angle pi) and small-angle CCP(pi/2, pi/4, pi/8, ...) in one circuit.
    """
    n = 1 + 2 * num_bits
    qc = QuantumCircuit(n)
    ctrl = 0
    reg_a = list(range(1, 1 + num_bits))
    reg_b = list(range(1 + num_bits, n))
    # Forward QFT on reg_b (explicit H + CP so no opaque gate blocks background analysis)
    for j in range(num_bits - 1, -1, -1):
        qc.h(reg_b[j])
        for m in range(j):
            qc.cp(math.pi / (2 ** (j - m)), reg_b[m], reg_b[j])
    # Controlled Fourier phase addition: CCP(2*pi / 2^(k - j + 1)) on (ctrl, a_j, b_k)
    for k in range(num_bits):
        for j in range(k + 1):
            angle = 2.0 * math.pi / (2 ** (k - j + 1))
            qc.mcp(angle, [ctrl, reg_a[j]], reg_b[k])
    # Inverse QFT on reg_b
    for j in range(num_bits):
        for m in range(j - 1, -1, -1):
            qc.cp(-math.pi / (2 ** (j - m)), reg_b[m], reg_b[j])
        qc.h(reg_b[j])
    return qc


def build_grover_1iter(n: int) -> QuantumCircuit:
    """1-iteration Grover search marking |1...1> with explicit unlowered MCZ oracle & diffuser."""
    qc = QuantumCircuit(n)
    for q in range(n):
        qc.h(q)
    # Oracle: MCZ on all n qubits
    qc.mcp(math.pi, list(range(n - 1)), n - 1)
    # Diffuser: H -> X -> MCZ -> X -> H
    for q in range(n):
        qc.h(q)
        qc.x(q)
    qc.mcp(math.pi, list(range(n - 1)), n - 1)
    for q in range(n):
        qc.x(q)
        qc.h(q)
    return qc


def build_c3_circuit(n: int, gate_kind: str) -> QuantumCircuit:
    """n-qubit benchmark containing C^3P(pi/4) or C^3X coupled to cluster edges."""
    qc = QuantumCircuit(n)
    if gate_kind == "c3p_pi4":
        qc.mcp(math.pi / 4.0, [0, 1, 2], 3)
        qc.rzz(math.pi / 16.0, 3, 4)
        for q in range(4, n - 1):
            qc.cx(q, q + 1)
    elif gate_kind == "c3x":
        qc.mcx([0, 1, 2], 3)
        qc.cx(3, 4)
        for q in range(4, n - 1):
            qc.cx(q, q + 1)
        qc.cx(0, 1)
    else:
        raise ValueError(gate_kind)
    return qc


def evaluate_tamura_fixed_partition(
    native_qc: QuantumCircuit,
    fixed_partition: list[int] | None,
) -> dict[str, Any] | None:
    """Analytical Tamura et al. (2026) baseline on a FIXED bipartition (K=2).

    Evaluates background 2q cuts + Tamura dec2A (2 clean ancillas, 2 CX cuts -> Gamma=81 per cut MCX/MCZ)
    and dec2Ad (2 ancillas, 1 dirty, 1 CX cut -> Gamma=9 per cut MCX/MCZ) across ``fixed_partition``.
    Applicable when all multi-qubit gates in ``native_qc`` are MCX/CCX/MCZ/CCZ (alpha == pi).
    """
    if fixed_partition is None or len(set(fixed_partition)) != 2:
        return None
    struct = extract_racf_structure(native_qc, direct_cut_mode="schumann", lift_lowered_3q=False)
    if not struct.multi_qubit_gates:
        return None
    if any(g.gate_kind not in {"ccx", "ccz", "c3x", "c3z", "mcx", "mcz"} for g in struct.multi_qubit_gates):
        return None
    bg = sum(w for (u, v), w in struct.background_edge_weights.items() if fixed_partition[u] != fixed_partition[v])
    cut_mq = sum(
        1 for g in struct.multi_qubit_gates if len({fixed_partition[q] for q in g.qubits}) > 1
    )
    log_dec2a = bg + cut_mq * (2.0 * math.log(9.0))     # 2 clean ancillas, 2 CX cuts (Gamma=81 each)
    log_dec2ad = bg + cut_mq * (1.0 * math.log(9.0))    # 2 ancillas (1 dirty), 1 CX cut (Gamma=9 each)
    return {
        "cut_mq_gates_on_fixed_partition": cut_mq,
        "dec2A_2clean_anc_gamma": math.exp(log_dec2a) if log_dec2a < 700 else None,
        "dec2A_log_cost": log_dec2a,
        "dec2Ad_2dirty_anc_gamma": math.exp(log_dec2ad) if log_dec2ad < 700 else None,
        "dec2Ad_log_cost": log_dec2ad,
    }


def balanced_caps(n: int, k: int) -> tuple[tuple[int, ...], tuple[int, ...]]:
    return (n // k,) * k, ((n + k - 1) // k,) * k


def fmt_gamma(val: float | None, log_val: float | None = None) -> str:
    if val is None:
        return f"10^{log_val / math.log(10):.1f}" if log_val is not None else "N/A"
    if val >= 1e5:
        return f"{val:.2e}"
    return f"{val:,.2f}"


def run_benchmark_entry(
    name: str,
    family: str,
    logical_qc: QuantumCircuit,
    *,
    k: int = 2,
    rep_a_qc: QuantumCircuit | None = None,
    rep_b_qc: QuantumCircuit | None = None,
    lowered_for_lifter_check: QuantumCircuit | None = None,
    run_find_cuts_check: bool = False,
    verify_unitary: bool = False,
    time_limit_s: float = 60.0,
) -> dict[str, Any]:
    """Evaluate every column of the RACF table from ONE logical circuit.

    ``logical_qc`` keeps its multi-qubit gates intact.  "Compiled" is
    ``transpile(logical_qc, basis rz/sx/x/cx, optimization_level=3)`` followed by
    ``ConsolidateBlocks``; Qiskit's ``find_cuts`` runs on exactly that compiled circuit.
    RACF reads the multi-qubit gates of ``logical_qc``.  ``rep_a_qc``/``rep_b_qc`` are
    fixed Sleator-Weinfurter lowerings of the same logical circuit (best fixed representation).
    """
    qc_for_racf = logical_qc
    n = qc_for_racf.num_qubits
    lower, upper = balanced_caps(n, k)

    entry: dict[str, Any] = {
        "name": name,
        "family": family,
        "n": n,
        "K": k,
        "capacities": [list(lower), list(upper)],
    }

    if rep_a_qc is not None:
        entry["fixed_rep_A"] = solve_fixed_2q_mip(consolidate(rep_a_qc), k, lower, upper)
    if rep_b_qc is not None:
        entry["fixed_rep_B"] = solve_fixed_2q_mip(consolidate(rep_b_qc), k, lower, upper)

    if rep_a_qc is not None and rep_b_qc is not None:
        best = min(entry["fixed_rep_A"]["log_cost"], entry["fixed_rep_B"]["log_cost"])
        entry["best_fixed_sw_log_cost"] = best
        entry["best_fixed_sw_gamma"] = math.exp(best) if best < 700 else None

    base_src = logical_qc
    qiskit_opt3 = lower_to_2q_opt3_consolidated(base_src)
    entry["fixed_qiskit_opt3"] = solve_fixed_2q_mip(qiskit_opt3, k, lower, upper)
    entry["compiled_2q_gates"] = int(sum(1 for inst in qiskit_opt3.data if inst.operation.num_qubits == 2))

    if run_find_cuts_check:
        # Same input as the "Compiled" column: the opt3-compiled, consolidated logical circuit.
        fc = run_official_find_cuts(qiskit_opt3, max_width=upper[0], wire_lo=True)
        fc["input"] = "compiled (opt3 + ConsolidateBlocks) logical circuit"
        entry["qiskit_find_cuts_wire_lo"] = fc

    # Three RACF modes: SW-only (0 anc), SW+Ufrecht (0 anc), SW+Schumann (1 clean anc).
    # The candidate library is the same as in Table IV: each mode is solved on the logical
    # circuit and on the compiled circuit (lifted, so Qiskit's own two-qubit blocks stay in the
    # library as candidates), and the better plan is reported.  This makes the "Compiled"
    # column a member of the library, so the dominance proposition covers it.
    compiled_raw = transpile(base_src, basis_gates=["rz", "sx", "x", "cx"], optimization_level=3, seed_transpiler=0,
                             qubits_initially_zero=False)
    # The compiled circuit joins the library only if it is a lowering of the same unitary.  With
    # qubits_initially_zero=False Qiskit does not borrow idle qubits as clean helpers; the check
    # below guards against any other mismatch.
    compiled_equiv = None
    if n <= 12:
        compiled_equiv = bool(Operator.from_circuit(compiled_raw).equiv(Operator(qc_for_racf), atol=1e-7))
    entry["compiled_unitary_equivalent"] = compiled_equiv
    use_compiled = compiled_equiv is not False
    compiled_ref = Operator(compiled_raw) if verify_unitary and use_compiled else None

    def _solve(circ: QuantumCircuit, mode: str, counted: bool, mode_key: str, src: str) -> dict[str, Any]:
        res: RACFResult = solve_racf(
            circ,
            num_fragments=k,
            lower_capacities=lower,
            upper_capacities=upper,
            direct_cut_mode=mode,
            lift_lowered_3q=True,
            consolidate_background_2q=True,
            time_limit_s=time_limit_s,
            build_realized=verify_unitary,
            count_ancillas_in_capacity=counted,
        )
        unitary_ok = None
        if verify_unitary and res.realized_circuit is not None:
            ref = Operator(qc_for_racf) if src == "logical" else compiled_ref
            unitary_ok = bool(Operator(res.realized_circuit).equiv(ref, atol=1e-7))
            assert unitary_ok, f"Unitary verification failed on {name} ({mode_key}, {src})"
        return {
            "status": res.status,
            "log_cost": res.objective_log_cost,
            "gamma": res.gamma,
            "post_consolidation_log_cost": res.post_consolidation_log_cost,
            "num_mq_gates": res.num_multi_qubit_gates,
            "num_lifted_gates": res.num_lifted_gates,
            "num_direct_cuts": res.num_direct_cuts,
            "num_sw_cut_gates": sum(
                1 for s in res.selections if s.candidate_kind == "2q_lowering" and s.spanned_fragments > 1
            ),
            "max_ancillas": res.max_ancillas_per_cut,
            "runtime_s": res.runtime_s,
            "nodes": res.nodes,
            "unitary_verified": unitary_ok,
            "input": src,
        }

    for mode_key, mode, counted in (
        ("racf_sw_only_0anc", "none", False),
        ("racf_ufrecht_0anc", "ufrecht", False),
        ("racf_schumann_1anc", "schumann", False),
        ("racf_schumann_1anc_counted", "schumann", True),
    ):
        nat = _solve(qc_for_racf, mode, counted, mode_key, "logical")
        entry[f"{mode_key}_logical_input"] = nat
        if not use_compiled:
            entry[mode_key] = nat
            continue
        comp = _solve(compiled_raw, mode, counted, mode_key, "compiled")
        entry[f"{mode_key}_compiled_input"] = comp
        best = comp if comp["log_cost"] < nat["log_cost"] - 1e-9 else nat
        entry[mode_key] = {**best, "runtime_s": max(nat["runtime_s"], comp["runtime_s"])}
        if entry[mode_key]["log_cost"] > entry["fixed_qiskit_opt3"]["log_cost"] + 1e-6:
            raise AssertionError(f"{name} ({mode_key}): RACF {entry[mode_key]['log_cost']} exceeds Compiled")

    if lowered_for_lifter_check is not None:
        # The lifter must recover the same RACF optimum from a lowered input.
        lifted = solve_racf(
            lowered_for_lifter_check, num_fragments=k, lower_capacities=lower, upper_capacities=upper,
            direct_cut_mode="none", lift_lowered_3q=True, consolidate_background_2q=True,
            time_limit_s=time_limit_s, build_realized=False,
        )
        entry["racf_sw_from_lowered_input"] = {"log_cost": lifted.objective_log_cost,
                                               "num_lifted_gates": lifted.num_lifted_gates}

    # Tamura et al. (2026) analytical fixed-partition comparison (evaluated on fixed_qiskit_opt3 partition)
    tamura = evaluate_tamura_fixed_partition(base_src, entry["fixed_qiskit_opt3"]["partition"])
    if tamura is not None:
        entry["tamura_2026_on_fixed_opt3_cut"] = tamura

    return entry


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    results: list[dict[str, Any]] = []

    print("=== Group 1: 4-qubit multi-qubit counterexamples ===")
    for label, alpha in [("CCP(pi/4)*RZZ", math.pi / 4.0), ("CCP(pi/2)*RZZ", math.pi / 2.0), ("CCZ*RZZ", math.pi)]:
        rep_a = sw_ccp_circuit(4, (0, 1, 2), alpha)
        rep_a.rzz(math.pi / 16.0, 2, 3)
        rep_b = sw_ccp_circuit(4, (1, 2, 0), alpha)
        rep_b.rzz(math.pi / 16.0, 2, 3)
        rep_b_opt3 = consolidate(transpile(rep_b, optimization_level=3, seed_transpiler=0))
        native = QuantumCircuit(4)
        native.mcp(alpha, [0, 1], 2)
        native.rzz(math.pi / 16.0, 2, 3)
        r = run_benchmark_entry(
            label, "counterexample_4q", native, k=2,
            rep_a_qc=rep_a, rep_b_qc=rep_b, lowered_for_lifter_check=rep_b_opt3,
            run_find_cuts_check=True, verify_unitary=True,
        )
        results.append(r)
        print(f"  {label}: RepA={fmt_gamma(r['fixed_rep_A']['gamma'])}, RepB={fmt_gamma(r['fixed_rep_B']['gamma'])}, "
              f"RACF-SW={fmt_gamma(r['racf_sw_only_0anc']['gamma'])}, RACF-Sch={fmt_gamma(r['racf_schumann_1anc']['gamma'])}")

    # Toffoli carry-fanout
    tof_a = QuantumCircuit(4); tof_a.h(2); tof_a.compose(sw_ccp_circuit(4, (0, 1, 2), math.pi), inplace=True); tof_a.h(2); tof_a.cx(2, 3)
    tof_b = QuantumCircuit(4); tof_b.h(2); tof_b.compose(sw_ccp_circuit(4, (1, 2, 0), math.pi), inplace=True); tof_b.h(2); tof_b.cx(2, 3)
    tof_b_opt3 = consolidate(transpile(tof_b, optimization_level=3, seed_transpiler=0))
    tof_nat = QuantumCircuit(4); tof_nat.ccx(0, 1, 2); tof_nat.cx(2, 3)
    r = run_benchmark_entry(
        "Toffoli carry-fanout", "counterexample_4q", tof_nat, k=2,
        rep_a_qc=tof_a, rep_b_qc=tof_b, lowered_for_lifter_check=tof_b_opt3,
        run_find_cuts_check=True, verify_unitary=True,
    )
    results.append(r)
    print(f"  Toffoli: RepA={fmt_gamma(r['fixed_rep_A']['gamma'])}, RepB={fmt_gamma(r['fixed_rep_B']['gamma'])}, "
          f"QiskitOpt3={fmt_gamma(r['fixed_qiskit_opt3']['gamma'])}, RACF-Ufr={fmt_gamma(r['racf_ufrecht_0anc']['gamma'])}, "
          f"RACF-Sch={fmt_gamma(r['racf_schumann_1anc']['gamma'])}")

    print("=== Group 2: Scalable modular two-cluster circuits (n=12..24, post-opt3 lifted) ===")
    for bridge, b_label in [("ccp_pi4", "Modular CCP(pi/4)"), ("toffoli", "Modular Toffoli")]:
        for n in (12, 16, 20, 24):
            rep_a = consolidate(transpile(build_modular_bridge(n, bridge, (0, 1, 2)), optimization_level=3, seed_transpiler=0))
            rep_b = consolidate(transpile(build_modular_bridge(n, bridge, (1, 2, 0)), optimization_level=3, seed_transpiler=0))
            native = build_modular_bridge(n, bridge, (0, 1, 2), native=True)
            r = run_benchmark_entry(
                f"{b_label} n={n}", "modular_scaling", native, k=2,
                rep_a_qc=rep_a, rep_b_qc=rep_b, lowered_for_lifter_check=rep_b,
                run_find_cuts_check=(n == 12), verify_unitary=False,
            )
            results.append(r)
            print(f"  {b_label} n={n}: RepB={fmt_gamma(r['fixed_rep_B']['gamma'])}, "
                  f"RACF-SW={fmt_gamma(r['racf_sw_only_0anc']['gamma'])} ({r['racf_sw_only_0anc']['runtime_s']:.3f}s), "
                  f"RACF-Sch={fmt_gamma(r['racf_schumann_1anc']['gamma'])} ({r['racf_schumann_1anc']['runtime_s']:.3f}s)")

    print("=== Group 3: Cuccaro ripple-carry Toffoli adders (n=6..12) ===")
    for bits in (2, 3, 4, 5):
        qc = build_cuccaro_adder(bits)
        r = run_benchmark_entry(
            f"Cuccaro adder {bits}b (n={qc.num_qubits})", "cuccaro_adder", qc, k=2,
            run_find_cuts_check=(qc.num_qubits <= 8),
            verify_unitary=(qc.num_qubits <= 8),
        )
        results.append(r)
        tam = r.get("tamura_2026_on_fixed_opt3_cut", {})
        print(f"  Cuccaro {bits}b (n={qc.num_qubits}): QiskitOpt3={fmt_gamma(r['fixed_qiskit_opt3']['gamma'])}, "
              f"RACF-SW={fmt_gamma(r['racf_sw_only_0anc']['gamma'])}, "
              f"RACF-Ufr={fmt_gamma(r['racf_ufrecht_0anc']['gamma'])}, "
              f"RACF-Sch={fmt_gamma(r['racf_schumann_1anc']['gamma'])} ({r['racf_schumann_1anc']['runtime_s']:.3f}s), "
              f"Tamura-dec2A={fmt_gamma(tam.get('dec2A_2clean_anc_gamma'))}")

    print("=== Group 4: Controlled-Draper QFT phase-addition (mixed CCZ + small-angle CCP) ===")
    for bits in (2, 3, 4):
        qc = build_controlled_draper_core(bits)
        r = run_benchmark_entry(
            f"Ctrl-Draper {bits}b (n={qc.num_qubits})", "controlled_draper", qc, k=2,
            run_find_cuts_check=(qc.num_qubits <= 7),
            verify_unitary=(qc.num_qubits <= 7),
        )
        results.append(r)
        sch = r["racf_schumann_1anc"]
        print(f"  Ctrl-Draper {bits}b (n={qc.num_qubits}): QiskitOpt3={fmt_gamma(r['fixed_qiskit_opt3']['gamma'], r['fixed_qiskit_opt3']['log_cost'])}, "
              f"RACF-SW={fmt_gamma(r['racf_sw_only_0anc']['gamma'], r['racf_sw_only_0anc']['log_cost'])}, "
              f"RACF-Sch={fmt_gamma(sch['gamma'], sch['log_cost'])} (direct={sch['num_direct_cuts']}, sw_cut={sch['num_sw_cut_gates']}, {sch['runtime_s']:.3f}s)")

    print("=== Group 5: Small Grover (1 iter, explicit MCZ oracle + diffuser) ===")
    for n in (4, 5, 6):
        qc = build_grover_1iter(n)
        r = run_benchmark_entry(
            f"Grover 1-iter (n={n})", "grover_small", qc, k=2,
            run_find_cuts_check=(n <= 5),
            verify_unitary=(n <= 6),
        )
        results.append(r)
        tam = r.get("tamura_2026_on_fixed_opt3_cut", {})
        print(f"  Grover n={n}: QiskitOpt3={fmt_gamma(r['fixed_qiskit_opt3']['gamma'], r['fixed_qiskit_opt3']['log_cost'])}, "
              f"RACF-SW={fmt_gamma(r['racf_sw_only_0anc']['gamma'], r['racf_sw_only_0anc']['log_cost'])}, "
              f"RACF-Ufr={fmt_gamma(r['racf_ufrecht_0anc']['gamma'])}, "
              f"RACF-Sch={fmt_gamma(r['racf_schumann_1anc']['gamma'])}, "
              f"Tamura-dec2A={fmt_gamma(tam.get('dec2A_2clean_anc_gamma'))}")

    print("=== Group 6: k=3 (4-qubit C^3P(pi/4) and C^3X) extension ===")
    for gk, label in [("c3p_pi4", "C3P(pi/4) bridge"), ("c3x", "C3X bridge")]:
        for n in (6, 8):
            qc = build_c3_circuit(n, gk)
            r = run_benchmark_entry(
                f"{label} (n={n})", "c3_extension", qc, k=2,
                run_find_cuts_check=(n == 6),
                verify_unitary=(n <= 6),
            )
            results.append(r)
            print(f"  {label} n={n}: QiskitOpt3={fmt_gamma(r['fixed_qiskit_opt3']['gamma'])}, "
                  f"RACF-SW={fmt_gamma(r['racf_sw_only_0anc']['gamma'])}, "
                  f"RACF-Ufr={fmt_gamma(r['racf_ufrecht_0anc']['gamma'])}, "
                  f"RACF-Sch={fmt_gamma(r['racf_schumann_1anc']['gamma'])}")

    payload = {
        "versions": {
            "python": sys.version.split()[0],
            "qiskit": version("qiskit"),
            "qiskit_addon_cutting": version("qiskit-addon-cutting"),
            "pyscipopt": version("pyscipopt"),
        },
        "benchmarks": results,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    # Generate concise Markdown report
    lines = [
        "# RACF Phase 1 Benchmark Report",
        "",
        "Every column starts from the same logical circuit. Compiled = transpile(opt3, rz/sx/x/cx, no clean helper qubits) + ConsolidateBlocks; "
        "`find_cuts` runs on that compiled circuit. Best fixed SW = better of Rep. A / Rep. B. "
        "Sch (counted) places the ancilla inside a fragment of the same width; Sch (+1) lets it widen one fragment.",
        "",
        "| Benchmark | $n$ | Compiled | `find_cuts` | Best fixed SW | RACF SW (0 anc) | RACF Ufr (0 anc) | RACF Sch (counted) | RACF Sch (+1 width) | Tamura `dec2A` | SCIP time (Sch) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in results:
        q_opt = fmt_gamma(r["fixed_qiskit_opt3"]["gamma"], r["fixed_qiskit_opt3"]["log_cost"])
        best = fmt_gamma(r.get("best_fixed_sw_gamma"), r.get("best_fixed_sw_log_cost")) if "best_fixed_sw_log_cost" in r else "—"
        fc_d = r.get("qiskit_find_cuts_wire_lo")
        if fc_d is None:
            fc_s = "—"
        elif "error" in fc_d:
            fc_s = "err"
        else:
            flag = "" if fc_d["minimum_reached"] else "*"
            fc_s = f"{fmt_gamma(fc_d['gamma'])}{flag}"
        cols = [fmt_gamma(r[k]["gamma"], r[k]["log_cost"]) for k in
                ("racf_sw_only_0anc", "racf_ufrecht_0anc", "racf_schumann_1anc_counted", "racf_schumann_1anc")]
        tam_d = r.get("tamura_2026_on_fixed_opt3_cut")
        tam_s = fmt_gamma(tam_d["dec2A_2clean_anc_gamma"], tam_d["dec2A_log_cost"]) if tam_d else "—"
        t_s = f"{r['racf_schumann_1anc']['runtime_s']:.3f} s"
        lines.append(f"| {r['name']} | {r['n']} | {q_opt} | {fc_s} | {best} | " + " | ".join(cols) + f" | {tam_s} | {t_s} |")
    lines.append("")
    lines.append("*Note:* `*` on `find_cuts` indicates `minimum_reached=False` at `max_backjumps=10,000`.")
    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"\nSaved JSON to {OUT_JSON} and Markdown report to {OUT_MD}")


if __name__ == "__main__":
    main()
