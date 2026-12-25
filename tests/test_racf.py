"""Unit and invariant tests for Representation-Aware Cut Finding (RACF)."""

from __future__ import annotations

from math import exp, isclose, log, pi

import numpy as np
import pytest
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import Operator, random_unitary
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import Collect2qBlocks, ConsolidateBlocks

from certicut.costs.chain_cut import chain_cut_gamma
from certicut.costs.multi_qubit import (
    MultiQubitGateSpec,
    and_ancilla_realization,
    append_candidate_to_circuit,
    build_candidates_for_gate,
    extract_racf_structure,
    identify_local_ccp,
)
from certicut.costs.qpd import qpd_cost
from certicut.optimization.k_partition import solve_scip_k_partition
from certicut.graph.interaction import build_interaction_graph
from certicut.optimization.racf import brute_force_racf, solve_racf
from certicut.qiskit_bridge.finite_shot_prediction import (
    build_cut_plan_terms,
    exact_fragment_expectations,
    expectation_from_mu,
)


def _consolidate(qc: QuantumCircuit) -> QuantumCircuit:
    return PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]).run(qc)


def _sw_ccp_circuit(n: int, perm: tuple[int, int, int], alpha: float) -> QuantumCircuit:
    a, b, c = perm
    qc = QuantumCircuit(n)
    qc.cp(alpha / 2.0, b, c)
    qc.cx(a, b)
    qc.cp(-alpha / 2.0, b, c)
    qc.cx(a, b)
    qc.cp(alpha / 2.0, a, c)
    return qc


def _ccp_rzz_rep(perm: tuple[int, int, int], alpha: float = pi / 4.0) -> QuantumCircuit:
    qc = _sw_ccp_circuit(4, perm, alpha)
    qc.rzz(pi / 16.0, 2, 3)
    return qc


def _toffoli_carry_fanout_rep(perm: tuple[int, int, int]) -> QuantumCircuit:
    qc = QuantumCircuit(4)
    qc.h(2)
    qc.compose(_sw_ccp_circuit(4, perm, pi), inplace=True)
    qc.h(2)
    qc.cx(2, 3)
    return qc


def _modular_two_cluster_bridge(n: int, bridge: str, perm: tuple[int, int, int]) -> QuantumCircuit:
    """Reproduce the scalable modular two-cluster circuit from the manuscript."""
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
    wire_map = (b0, b1, b2)
    mapped_perm = tuple(wire_map[i] for i in perm)
    if bridge == "ccp_pi4":
        qc.compose(_sw_ccp_circuit(n, mapped_perm, pi / 4.0), inplace=True)
        qc.rzz(pi / 16.0, b2, b3)
    elif bridge == "toffoli":
        qc.h(b2)
        qc.compose(_sw_ccp_circuit(n, mapped_perm, pi), inplace=True)
        qc.h(b2)
        qc.cx(b2, b3)
    else:
        raise ValueError(bridge)
    return qc


# ---------------------------------------------------------------------------
# 1. Candidate library unitary exactness (3q and 4q)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("alpha", [pi / 8.0, pi / 4.0, pi / 2.0, pi, -pi / 4.0, 7.0 * pi / 4.0])
def test_all_3q_sw_candidates_exact_unitary_and_edge_weights(alpha: float) -> None:
    ref = QuantumCircuit(3)
    ref.mcp(alpha, [0, 1], 2)
    ref_op = Operator(ref)

    cands = build_candidates_for_gate("ccp", (0, 1, 2), alpha, direct_cut_mode="none")
    assert len(cands) == 6
    spec = MultiQubitGateSpec(0, "ccp", (0, 1, 2), alpha, candidates=cands)

    for cand in cands:
        qc = QuantumCircuit(3)
        append_candidate_to_circuit(qc, spec, cand)
        assert Operator(qc).equiv(ref_op, atol=1e-10)
        # Verify analytical edge weights match Qiskit QPDBasis exact costs
        recomputed: dict[tuple[int, int], float] = {}
        for inst in qc.data:
            if len(inst.qubits) == 2:
                u, v = sorted(qc.find_bit(qb).index for qb in inst.qubits)
                recomputed[(u, v)] = recomputed.get((u, v), 0.0) + qpd_cost(inst.operation).log_cost
        assert recomputed.keys() == cand.weight_map().keys()
        for e, w in cand.weight_map().items():
            assert isclose(recomputed[e], w, rel_tol=1e-12, abs_tol=1e-12)


@pytest.mark.parametrize("alpha", [pi / 4.0, pi / 2.0, pi])
def test_all_4q_sw_candidates_exact_unitary_and_zero_cx_cuts(alpha: float) -> None:
    ref = QuantumCircuit(4)
    ref.mcp(alpha, [0, 1, 2], 3)
    ref_op = Operator(ref)

    cands = build_candidates_for_gate("c3p", (0, 1, 2, 3), alpha, direct_cut_mode="none")
    assert len(cands) > 0
    spec = MultiQubitGateSpec(0, "c3p", (0, 1, 2, 3), alpha, candidates=cands)

    for cand in cands:
        qc = QuantumCircuit(4)
        append_candidate_to_circuit(qc, spec, cand)
        assert Operator(qc).equiv(ref_op, atol=1e-10)
        recomputed: dict[tuple[int, int], float] = {}
        for inst in qc.data:
            if len(inst.qubits) == 2:
                u, v = sorted(qc.find_bit(qb).index for qb in inst.qubits)
                recomputed[(u, v)] = recomputed.get((u, v), 0.0) + qpd_cost(inst.operation).log_cost
        assert recomputed.keys() == cand.weight_map().keys()
        for e, w in cand.weight_map().items():
            assert isclose(recomputed[e], w, rel_tol=1e-12, abs_tol=1e-12)

    # Every split admits a candidate without crossing CX: nine CP on 2+2 (recursive), seven on 1+3 (Gray code).
    # At alpha = pi, a candidate with 2 crossing CX and 3 CP is even cheaper on 1+3 splits.
    w_cp4 = 2.0 * log(1.0 + 2.0 * abs(np.sin(0.125 * alpha)))
    for part in [(0, 0, 1, 1), (0, 1, 0, 1), (0, 1, 1, 0), (0, 1, 1, 1), (1, 0, 1, 1), (1, 1, 0, 1), (1, 1, 1, 0)]:
        costs = [
            sum(w for (u, v), w in cand.edge_log_weights if part[u] != part[v])
            for cand in cands
        ]
        expected = (9.0 if sum(part) == 2 else 7.0) * w_cp4
        assert any(isclose(c, expected, rel_tol=1e-10, abs_tol=1e-10) for c in costs)
        assert min(costs) <= expected + 1e-10


# ---------------------------------------------------------------------------
# 2. Certified 3-qubit local-CCP pattern lifter (raw, random 1q wrappers, opt3)
# ---------------------------------------------------------------------------

def test_identify_local_ccp_arbitrary_1q_wrappers() -> None:
    rng = np.random.default_rng(42)
    for alpha in (pi / 4.0, pi / 2.0, pi, -pi / 3.0):
        l_mats = [random_unitary(2, seed=int(rng.integers(1, 10**6))).data for _ in range(3)]
        r_mats = [random_unitary(2, seed=int(rng.integers(1, 10**6))).data for _ in range(3)]
        core = np.diag([1, 1, 1, 1, 1, 1, 1, np.exp(1j * alpha)])
        u_mat = (
            np.kron(np.kron(l_mats[2], l_mats[1]), l_mats[0])
            @ core
            @ np.kron(np.kron(r_mats[2], r_mats[1]), r_mats[0])
        )
        res = identify_local_ccp(u_mat, tol=1e-8)
        assert res is not None
        got_alpha, got_l, got_r = res
        assert isclose(abs(got_alpha), abs(alpha), abs_tol=1e-7)
        recon = (
            np.kron(np.kron(got_l[2], got_l[1]), got_l[0])
            @ np.diag([1, 1, 1, 1, 1, 1, 1, np.exp(1j * got_alpha)])
            @ np.kron(np.kron(got_r[2], got_r[1]), got_r[0])
        )
        assert np.linalg.norm(recon - u_mat) < 1e-8


def test_lifter_recovers_opt3_consolidated_counterexamples_and_qiskit_6cx_toffoli() -> None:
    # Lowered SW CCP(pi/4) after opt_level=3 + ConsolidateBlocks
    qc_a = _consolidate(transpile(_ccp_rzz_rep((0, 1, 2), pi / 4.0), optimization_level=3, seed_transpiler=0))
    qc_b = _consolidate(transpile(_ccp_rzz_rep((1, 2, 0), pi / 4.0), optimization_level=3, seed_transpiler=0))
    s_a = extract_racf_structure(qc_a, direct_cut_mode="schumann", lift_lowered_3q=True)
    s_b = extract_racf_structure(qc_b, direct_cut_mode="schumann", lift_lowered_3q=True)
    assert len(s_a.multi_qubit_gates) == 1 and s_a.multi_qubit_gates[0].lifted
    assert len(s_b.multi_qubit_gates) == 1 and s_b.multi_qubit_gates[0].lifted
    assert isclose(abs(s_a.multi_qubit_gates[0].alpha), pi / 4.0, abs_tol=1e-7)
    assert isclose(abs(s_b.multi_qubit_gates[0].alpha), pi / 4.0, abs_tol=1e-7)

    # Qiskit default 6-CX Toffoli + CX(2,3) lowered to CX basis + opt_level=3
    qc_tof = QuantumCircuit(4)
    qc_tof.ccx(0, 1, 2)
    qc_tof.cx(2, 3)
    qc_tof_opt3 = _consolidate(
        transpile(qc_tof, basis_gates=["rz", "sx", "x", "cx"], optimization_level=3, seed_transpiler=0)
    )
    s_tof = extract_racf_structure(qc_tof_opt3, direct_cut_mode="schumann", lift_lowered_3q=True)
    assert len(s_tof.multi_qubit_gates) == 1
    assert s_tof.multi_qubit_gates[0].gate_kind == "ccz"
    assert s_tof.multi_qubit_gates[0].lifted


# ---------------------------------------------------------------------------
# 3. RACF MIP exactness, Theorem-1 invariance, and SW vs direct ZX switching
# ---------------------------------------------------------------------------

def test_racf_ccp_pi4_selects_sw_and_is_wire_permutation_invariant() -> None:
    qc_a = _ccp_rzz_rep((0, 1, 2), pi / 4.0)
    qc_b = _ccp_rzz_rep((1, 2, 0), pi / 4.0)
    qc_native = QuantumCircuit(4)
    qc_native.mcp(pi / 4.0, [0, 1], 2)
    qc_native.rzz(pi / 16.0, 2, 3)

    expected_gamma = (1.0 + 2.0 * abs(np.sin(pi / 16.0))) ** 6  # ~7.22126

    for qc in (qc_a, qc_b, qc_native):
        kwargs = dict(num_fragments=2, lower_capacities=(2, 2), upper_capacities=(2, 2),
                      direct_cut_mode="none")
        res = solve_racf(qc, **kwargs)
        bf_obj, _, _ = brute_force_racf(qc, **kwargs)
        assert res.status == "optimal"
        assert res.objective_log_cost is not None
        assert isclose(res.objective_log_cost, bf_obj, rel_tol=1e-9, abs_tol=1e-9)
        assert isclose(res.gamma, expected_gamma, rel_tol=1e-6)
        assert res.num_direct_cuts == 0
        assert res.selections[0].candidate_kind == "2q_lowering"
        assert res.realized_circuit is not None
        assert Operator(res.realized_circuit).equiv(Operator(qc), atol=1e-8)
        assert res.post_consolidation_log_cost is not None
        assert res.post_consolidation_log_cost <= res.objective_log_cost + 1e-8


def test_racf_toffoli_switches_to_direct_zx_and_beats_all_fixed_reps() -> None:
    qc_a = _toffoli_carry_fanout_rep((0, 1, 2))
    qc_b = _toffoli_carry_fanout_rep((1, 2, 0))
    qc_native = QuantumCircuit(4)
    qc_native.ccx(0, 1, 2)
    qc_native.cx(2, 3)

    # 1. Full RACF (Schumann direct cut enabled): picks direct ZX cut -> Gamma = 9.00 (vs 197.99 / 1781.95!)
    for qc in (qc_a, qc_b, qc_native):
        res = solve_racf(qc, num_fragments=2, lower_capacities=(2, 2), upper_capacities=(2, 2), direct_cut_mode="schumann")
        bf_obj, _, _ = brute_force_racf(qc, num_fragments=2, lower_capacities=(2, 2), upper_capacities=(2, 2), direct_cut_mode="schumann")
        assert res.status == "optimal"
        assert isclose(res.objective_log_cost, bf_obj, abs_tol=1e-9)
        assert isclose(res.gamma, 9.0, rel_tol=1e-9)
        assert res.num_direct_cuts == 1
        assert res.max_ancillas_per_cut == 1
        assert res.realized_circuit is not None
        assert Operator(res.realized_circuit).equiv(Operator(qc), atol=1e-8)

    # 2. Ancilla-free mode: picks the chain cut -> Gamma = ((22 + sqrt(97)) / 9)^2 = 12.52 (0 ancillas)
    res_u = solve_racf(qc_b, num_fragments=2, lower_capacities=(2, 2), upper_capacities=(2, 2), direct_cut_mode="ufrecht")
    assert res_u.status == "optimal"
    assert isclose(res_u.gamma, chain_cut_gamma(pi, 2, 1) ** 2, rel_tol=1e-9)
    assert res_u.max_ancillas_per_cut == 0

    # 3. Pure 2q SW-only mode (0 ancillas, Qiskit 2q-QPD native): recovers Rep A Gamma = 197.99 even from Rep B!
    res_sw = solve_racf(qc_b, num_fragments=2, lower_capacities=(2, 2), upper_capacities=(2, 2), direct_cut_mode="none")
    expected_sw_gamma = (3.0 + 2.0 * np.sqrt(2.0)) ** 3  # ~197.99495
    assert res_sw.status == "optimal"
    assert isclose(res_sw.gamma, expected_sw_gamma, rel_tol=1e-7)
    assert res_sw.realized_circuit is not None
    assert Operator(res_sw.realized_circuit).equiv(Operator(qc_b), atol=1e-8)


def test_racf_mixed_circuit_beats_every_uniform_strategy_and_matches_brute_force_k3() -> None:
    """A 6-qubit circuit with one CCP(pi/4) and one CCX where RACF mixes SW lowering + direct ZX."""
    qc = QuantumCircuit(6)
    qc.mcp(pi / 4.0, [0, 1], 2)
    qc.rzz(pi / 16.0, 2, 3)
    qc.ccx(3, 4, 5)
    qc.cx(0, 1)
    qc.cx(4, 5)

    for k in (2, 3):
        cap = 6 // k
        for mode in ("none", "ufrecht", "schumann"):
            res = solve_racf(
                qc,
                num_fragments=k,
                lower_capacities=(cap,) * k,
                upper_capacities=(cap,) * k,
                direct_cut_mode=mode,
            )
            bf_obj, _, _ = brute_force_racf(
                qc,
                num_fragments=k,
                lower_capacities=(cap,) * k,
                upper_capacities=(cap,) * k,
                direct_cut_mode=mode,
            )
            assert res.status == "optimal"
            assert res.objective_log_cost is not None
            assert isclose(res.objective_log_cost, bf_obj, rel_tol=1e-9, abs_tol=1e-9)
            assert res.realized_circuit is not None
            assert Operator(res.realized_circuit).equiv(Operator(qc), atol=1e-8)

    # Monotone dominance over fixed representations (Proposition A)
    res_full = solve_racf(qc, num_fragments=2, lower_capacities=(3, 3), upper_capacities=(3, 3), direct_cut_mode="schumann")
    for perm_ccp in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        for perm_ccx in ((3, 4, 5), (4, 5, 3), (5, 3, 4)):
            fixed = QuantumCircuit(6)
            fixed.compose(_sw_ccp_circuit(6, perm_ccp, pi / 4.0), inplace=True)
            fixed.rzz(pi / 16.0, 2, 3)
            fixed.h(5)
            fixed.compose(_sw_ccp_circuit(6, perm_ccx, pi), inplace=True)
            fixed.h(5)
            fixed.cx(0, 1)
            fixed.cx(4, 5)
            fixed_cons = _consolidate(fixed)
            g = build_interaction_graph(fixed_cons, cost_model="qiskit_qpd")
            fixed_res = solve_scip_k_partition(g, num_fragments=2, lower_capacities=(3, 3), upper_capacities=(3, 3))
            assert res_full.objective_log_cost <= fixed_res.objective_log_cost + 1e-8


def test_racf_modular_n12_resolves_opt3_counterexamples() -> None:
    qc_ccp_b = _consolidate(
        transpile(_modular_two_cluster_bridge(12, "ccp_pi4", (1, 2, 0)), optimization_level=3, seed_transpiler=0)
    )
    res_ccp = solve_racf(qc_ccp_b, num_fragments=2, lower_capacities=(6, 6), upper_capacities=(6, 6), direct_cut_mode="schumann",
                         count_ancillas_in_capacity=True)
    assert res_ccp.status == "optimal"
    assert res_ccp.num_lifted_gates == 1
    assert isclose(res_ccp.gamma, chain_cut_gamma(pi / 4, 2, 1) ** 2, rel_tol=1e-5)  # chain cut

    qc_tof_b = _consolidate(
        transpile(_modular_two_cluster_bridge(12, "toffoli", (1, 2, 0)), optimization_level=3, seed_transpiler=0)
    )
    res_tof = solve_racf(qc_tof_b, num_fragments=2, lower_capacities=(6, 6), upper_capacities=(6, 6), direct_cut_mode="schumann")
    assert res_tof.status == "optimal"
    assert res_tof.num_lifted_gates == 1
    assert isclose(res_tof.gamma, 9.0, rel_tol=1e-6)
    assert res_tof.num_direct_cuts == 1


def test_racf_4q_c3p_and_c3x_exact_against_brute_force() -> None:
    qc_c3p = QuantumCircuit(6)
    qc_c3p.mcp(pi / 4.0, [0, 1, 2], 3)
    qc_c3p.rzz(pi / 16.0, 3, 4)
    qc_c3p.cx(4, 5)
    res_c3p = solve_racf(qc_c3p, num_fragments=2, lower_capacities=(3, 3), upper_capacities=(3, 3), direct_cut_mode="schumann")
    bf_c3p, _, _ = brute_force_racf(qc_c3p, num_fragments=2, lower_capacities=(3, 3), upper_capacities=(3, 3), direct_cut_mode="schumann")
    assert res_c3p.status == "optimal"
    assert isclose(res_c3p.objective_log_cost, bf_c3p, abs_tol=1e-9)
    assert Operator(res_c3p.realized_circuit).equiv(Operator(qc_c3p), atol=1e-8)

    qc_c3x = QuantumCircuit(6)
    qc_c3x.mcx([0, 1, 2], 3)
    qc_c3x.cx(3, 4)
    qc_c3x.cx(0, 5)
    res_c3x = solve_racf(qc_c3x, num_fragments=2, lower_capacities=(3, 3), upper_capacities=(3, 3), direct_cut_mode="schumann")
    bf_c3x, _, _ = brute_force_racf(qc_c3x, num_fragments=2, lower_capacities=(3, 3), upper_capacities=(3, 3), direct_cut_mode="schumann")
    assert res_c3x.status == "optimal"
    assert isclose(res_c3x.objective_log_cost, bf_c3x, abs_tol=1e-9)
    assert res_c3x.num_direct_cuts == 1
    assert isclose(res_c3x.gamma, 9.0, rel_tol=1e-9)
    assert Operator(res_c3x.realized_circuit).equiv(Operator(qc_c3x), atol=1e-8)


@pytest.mark.parametrize("caps", [((2, 2), (2, 2)), ((2, 2), (3, 3)), ((1, 1), (3, 3))])
@pytest.mark.parametrize("gate", ["ccz", "ccx"])
def test_ancilla_counted_capacity_matches_brute_force(caps, gate) -> None:
    """With ancillas counted against fragment width, MIP and exhaustive oracle agree."""
    lower, upper = caps
    qc = QuantumCircuit(4)
    if gate == "ccz":
        qc.ccz(0, 1, 2)
        qc.rzz(pi / 16, 2, 3)
    else:
        qc.ccx(0, 1, 2)
        qc.cx(2, 3)
    for counted in (False, True):
        res = solve_racf(qc, num_fragments=2, lower_capacities=lower, upper_capacities=upper,
                         direct_cut_mode="schumann", count_ancillas_in_capacity=counted)
        bf_obj, _, _ = brute_force_racf(qc, num_fragments=2, lower_capacities=lower, upper_capacities=upper,
                                        direct_cut_mode="schumann", count_ancillas_in_capacity=counted)
        assert res.objective_log_cost is not None
        assert isclose(res.objective_log_cost, bf_obj, abs_tol=1e-6)
    # Counting ancillas can only make the optimum worse (or equal).
    free = solve_racf(qc, num_fragments=2, lower_capacities=lower, upper_capacities=upper,
                      direct_cut_mode="schumann", count_ancillas_in_capacity=False)
    tight = solve_racf(qc, num_fragments=2, lower_capacities=lower, upper_capacities=upper,
                       direct_cut_mode="schumann", count_ancillas_in_capacity=True)
    assert tight.objective_log_cost >= free.objective_log_cost - 1e-9
    if upper == (2, 2):
        # Both fragments are full, so no ancilla-assisted direct cut fits.
        assert tight.max_ancillas_per_cut == 0


# ---------------------------------------------------------------------------
# AND-ancilla candidate for C^kP(alpha) with alpha != pi (arbitrary-angle direct cut)
# ---------------------------------------------------------------------------

def _and_gamma(alpha: float) -> float:
    return (1.0 + 2.0 * abs(np.sin(alpha / 2.0))) ** 2


@pytest.mark.parametrize("alpha", [pi / 4.0, -pi / 3.0])
@pytest.mark.parametrize("side_a,side_b", [((0, 1), (2,)), ((1,), (2, 0)), ((0, 1, 2), (3,)), ((0, 3), (1, 2))])
def test_and_ancilla_realization_is_the_controlled_phase(alpha, side_a, side_b) -> None:
    n = len(side_a) + len(side_b)
    qc, ancillas = and_ancilla_realization(alpha, n, side_a, side_b)
    assert len(ancillas) == sum(len(side) >= 2 for side in (side_a, side_b))
    target = QuantumCircuit(n + len(ancillas))
    target.mcp(alpha, list(range(n - 1)), n - 1)
    # Ancillas start in |0> and must return to |0>: compare on that input subspace only.
    keep = 2**n
    assert np.allclose(Operator(qc).data[:, :keep], Operator(target).data[:, :keep], atol=1e-9)
    crossing = [inst for inst in qc.data if inst.operation.name == "cp"]
    assert len(crossing) == 1


def test_and_candidate_only_for_non_pi_phases_in_the_ancilla_mode() -> None:
    def kinds(kind: str, alpha: float, mode: str) -> list[str]:
        arity = 3 if kind in ("ccp", "ccz") else 4
        cands = build_candidates_for_gate(kind, tuple(range(arity)), alpha, direct_cut_mode=mode)
        return [c.kind for c in cands]

    for kind in ("ccp", "c3p"):
        assert kinds(kind, pi / 4.0, "schumann").count("and_ancilla") == 1
        assert "and_ancilla" not in kinds(kind, pi / 4.0, "none")
        assert "and_ancilla" not in kinds(kind, pi / 4.0, "ufrecht")
    for kind in ("ccz", "c3z"):
        assert "and_ancilla" not in kinds(kind, pi, "schumann")
    (cand,) = [c for c in build_candidates_for_gate("ccp", (0, 1, 2), pi / 4.0) if c.kind == "and_ancilla"]
    assert isclose(exp(cand.direct_bridge_log_cost), _and_gamma(pi / 4.0), rel_tol=1e-12)
    assert cand.ancillas_required == 1


@pytest.mark.parametrize("counted", [False, True])
def test_ccp_pi4_with_one_ancilla(counted) -> None:
    qc = QuantumCircuit(4)
    qc.mcp(pi / 4.0, [0, 1], 2)
    qc.rzz(pi / 16.0, 2, 3)
    kwargs = dict(num_fragments=2, lower_capacities=(2, 2), upper_capacities=(2, 2),
                  direct_cut_mode="schumann", count_ancillas_in_capacity=counted)
    res = solve_racf(qc, **kwargs)
    bf_obj, _, _ = brute_force_racf(qc, **kwargs)
    assert isclose(res.objective_log_cost, bf_obj, abs_tol=1e-6)
    if counted:
        # Both fragments are full, so the ancilla does not fit: the ancilla-free chain cut remains.
        assert res.gamma == pytest.approx(chain_cut_gamma(pi / 4, 2, 1) ** 2, abs=1e-6)
        assert res.max_ancillas_per_cut == 0
    else:
        assert res.gamma == pytest.approx(_and_gamma(pi / 4.0), rel=1e-9)
        assert res.selections[0].candidate_kind == "and_ancilla"
        assert res.max_ancillas_per_cut == 1
        assert res.num_direct_cuts == 1


@pytest.mark.parametrize("upper,usable", [((3, 3), True), ((3, 2), False)])
def test_two_sided_and_needs_a_free_slot_in_both_fragments(upper, usable) -> None:
    """A 2+2 split of C^3P needs one ancilla per fragment; 3+1 is excluded by the capacities."""
    qc = QuantumCircuit(4)
    qc.mcp(pi / 4.0, [0, 1, 2], 3)
    kwargs = dict(num_fragments=2, lower_capacities=(2, 2), upper_capacities=upper,
                  direct_cut_mode="schumann", count_ancillas_in_capacity=True)
    res = solve_racf(qc, **kwargs)
    bf_obj, _, _ = brute_force_racf(qc, **kwargs)
    assert isclose(res.objective_log_cost, bf_obj, abs_tol=1e-6)
    if usable:
        assert res.gamma == pytest.approx(_and_gamma(pi / 4.0), rel=1e-9)
        assert res.max_ancillas_per_cut == 2
    else:
        assert res.max_ancillas_per_cut == 0
        assert res.gamma > _and_gamma(pi / 4.0) + 1.0


def test_and_candidate_is_not_used_across_three_fragments() -> None:
    qc = QuantumCircuit(3)
    qc.mcp(pi / 4.0, [0, 1], 2)
    kwargs = dict(num_fragments=3, lower_capacities=(1, 1, 1), upper_capacities=(1, 1, 1),
                  direct_cut_mode="schumann")
    res = solve_racf(qc, **kwargs)
    bf_obj, _, _ = brute_force_racf(qc, **kwargs)
    assert isclose(res.objective_log_cost, bf_obj, abs_tol=1e-6)
    assert res.selections[0].candidate_kind == "2q_lowering"
    assert res.gamma > _and_gamma(pi / 4.0) + 1.0


def test_and_candidate_is_executable_with_qpd_gate_cutting() -> None:
    """Cutting the single CP of the realization reproduces the uncut value with Gamma = (1+2 sin(a/2))^2."""
    alpha = pi / 4.0
    qc = QuantumCircuit(3)
    qc.h([0, 1, 2])
    gate, ancillas = and_ancilla_realization(alpha, 3, (0, 1), (2,))
    full = QuantumCircuit(gate.num_qubits)
    full.compose(qc, qubits=[0, 1, 2], inplace=True)
    full.compose(gate, inplace=True)
    full.ry(0.4, 2)
    # The local MCX gates are lowered; the single crossing gate stays a CP.
    full = transpile(full, basis_gates=["cp", "cx", "h", "ry", "rz", "sx", "x", "p", "u"], optimization_level=0)
    partition = [0, 0, 1] + [0] * len(ancillas)
    for observable in ("IXIX", "IIXI", "IZXX"):
        terms = build_cut_plan_terms(full, partition, observable)
        mu = exact_fragment_expectations(terms)
        assert expectation_from_mu(terms.coefficients, mu) == pytest.approx(terms.reference, abs=1e-9)
        assert terms.Gamma == pytest.approx(_and_gamma(alpha), rel=1e-9)
