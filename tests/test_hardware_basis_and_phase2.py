"""Regression tests for symmetric 4-hardware-basis transpilation, Phase 2 findings, and Phase 3 LO/LOCC bounds."""

from __future__ import annotations

import json
import math
from itertools import product
from pathlib import Path

import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit.circuit.library import CXGate, SwapGate, XXPlusYYGate
from qiskit.quantum_info import Operator, random_unitary

from certicut.costs.chain_cut import chain_cut_gamma
from certicut.hardware.basis_transpile import (
    ALL_HARDWARE_BASES,
    compile_to_hardware_basis,
    consolidate_2q_blocks,
    synthesize_2q_to_sqiswap,
)


ROOT = Path(__file__).resolve().parents[1]
PHASE2_JSON = ROOT / "results" / "hardware_exec" / "phase2_hardware_benchmark.json"
PHASE1_JSON = ROOT / "results" / "racf" / "racf_phase1_benchmark.json"


def test_sqiswap_synthesis_exact_gate_counts_and_unitary_equivalence() -> None:
    # 0 sqrt(iSWAP): local identity
    qc0, k0 = synthesize_2q_to_sqiswap(np.eye(4, dtype=complex))
    assert k0 == 0 and Operator(qc0).equiv(Operator(np.eye(4)), atol=1e-9)

    # 1 sqrt(iSWAP): native XXPlusYY(-pi/2)
    sq_op = Operator(XXPlusYYGate(-math.pi / 2.0))
    qc1, k1 = synthesize_2q_to_sqiswap(sq_op.data)
    assert k1 == 1 and Operator(qc1).equiv(sq_op, atol=1e-9)

    # 2 sqrt(iSWAP): CX and RZZ(pi/16)
    cx_op = Operator(CXGate())
    qc_cx, k_cx = synthesize_2q_to_sqiswap(cx_op.data)
    assert k_cx == 2 and Operator(qc_cx).equiv(cx_op, atol=1e-9)

    qc_rzz = QuantumCircuit(2); qc_rzz.rzz(math.pi / 16.0, 0, 1)
    qc_rzz_s, k_rzz = synthesize_2q_to_sqiswap(Operator(qc_rzz).data)
    assert k_rzz == 2 and Operator(qc_rzz_s).equiv(Operator(qc_rzz), atol=1e-9)

    # 3 sqrt(iSWAP): SWAP
    sw_op = Operator(SwapGate())
    qc_sw, k_sw = synthesize_2q_to_sqiswap(sw_op.data)
    assert k_sw == 3 and Operator(qc_sw).equiv(sw_op, atol=1e-9)

    # 5 Haar-random SU(4) unitaries: <= 3 sqrt(iSWAP) each
    for seed in range(200, 205):
        u = random_unitary(4, seed=seed).data
        qc_h, k_h = synthesize_2q_to_sqiswap(u)
        assert k_h <= 3 and Operator(qc_h).equiv(Operator(u), atol=1e-6)


@pytest.mark.parametrize("opt_level", [1, 3])
def test_symmetric_4_basis_preserves_logical_wires_even_with_swap(opt_level: int) -> None:
    qc = QuantumCircuit(4)
    qc.rxx(0.25, 0, 1); qc.ryy(0.25, 0, 1); qc.rzz(0.25, 0, 1)
    qc.swap(2, 3)
    qc.ccx(0, 1, 2)
    qc.rzz(math.pi / 16.0, 1, 3)
    ref = Operator(qc)

    for basis in ALL_HARDWARE_BASES:
        compiled = compile_to_hardware_basis(qc, basis, optimization_level=opt_level, seed_transpiler=0)
        assert Operator(compiled).equiv(ref, atol=1e-6)
        cons = consolidate_2q_blocks(compiled)
        assert Operator(cons).equiv(ref, atol=1e-6)


def test_phase3_exact_lo_and_locc_wire_gate_dp_on_4q_counterexamples() -> None:
    """Verify via exact DP that both LO (rho=16) and LOCC (rho=9) wire cuts fail to eliminate 4q conflicts."""
    def exact_dp(gates: list[tuple[tuple[int, int], float]], rho_wire: float) -> tuple[float, int, int]:
        valid = [st for st in product((0, 1), repeat=4) if st.count(0) == 2]
        dp = {}
        (u0, v0), r0 = gates[0]
        for st in valid:
            cut = 1 if st[u0] != st[v0] else 0
            dp[st] = (r0 if cut else 1.0, 0, cut)
        for (u, v), rg in gates[1:]:
            ndp = {}
            for st in valid:
                gcut = 1 if st[u] != st[v] else 0
                gfac = rg if gcut else 1.0
                best = None
                for pst, (pc, pw, pg) in dp.items():
                    wc = sum(1 for q in range(4) if pst[q] != st[q])
                    val = pc * (rho_wire ** wc) * gfac
                    if best is None or val < best[0]:
                        best = (val, pw + wc, pg + gcut)
                ndp[st] = best
            dp = ndp
        return min(dp.values(), key=lambda x: x[0])

    cp_pi8 = (1.0 + 2.0 * math.sin(math.pi / 16.0)) ** 2
    cs = 3.0 + 2.0 * math.sqrt(2.0)
    cx = 9.0

    ccp_a = [((1, 2), cp_pi8), ((0, 1), cx), ((1, 2), cp_pi8), ((0, 1), cx), ((0, 2), cp_pi8), ((2, 3), cp_pi8)]
    ccp_b = [((2, 0), cp_pi8), ((1, 2), cx), ((2, 0), cp_pi8), ((1, 2), cx), ((1, 0), cp_pi8), ((2, 3), cp_pi8)]
    tof_a = [((1, 2), cs), ((0, 1), cx), ((1, 2), cs), ((0, 1), cx), ((0, 2), cs), ((2, 3), cx)]
    tof_b = [((2, 0), cs), ((1, 2), cx), ((2, 0), cs), ((1, 2), cx), ((1, 0), cs), ((2, 3), cx)]

    for rho_w in (16.0, 9.0):
        ga, wa, _ = exact_dp(ccp_a, rho_w)
        gb, wb, _ = exact_dp(ccp_b, rho_w)
        assert wa == 0 and wb == 0
        assert math.isclose(ga, cp_pi8 ** 3, rel_tol=1e-9)
        assert math.isclose(gb, cp_pi8 ** 4, rel_tol=1e-9)

        ta, twa, _ = exact_dp(tof_a, rho_w)
        tb, twb, _ = exact_dp(tof_b, rho_w)
        assert twa == 0 and twb == 0
        assert math.isclose(ta, cs ** 3, rel_tol=1e-9)
        assert math.isclose(tb, (cs ** 3) * 9.0, rel_tol=1e-9)


def test_phase1_and_phase2_archived_json_invariants() -> None:
    assert PHASE1_JSON.exists(), "Run scripts/run_racf_benchmark.py first"
    p1 = json.loads(PHASE1_JSON.read_text(encoding="utf-8"))
    by_name1 = {b["name"]: b for b in p1["benchmarks"]}
    expected_ccp_pi4 = chain_cut_gamma(math.pi / 4.0, 2, 1) ** 2  # ancilla-free chain cut
    # With the ancilla counted against the full fragments, the ancilla-free chain cut remains;
    # with one extra qubit of width the AND-ancilla rewrite cuts a single CP(pi/4).
    assert math.isclose(by_name1["CCP(pi/4)*RZZ"]["racf_schumann_1anc_counted"]["gamma"], expected_ccp_pi4, rel_tol=1e-6)
    assert math.isclose(by_name1["CCP(pi/4)*RZZ"]["racf_schumann_1anc"]["gamma"],
                        (1.0 + 2.0 * math.sin(math.pi / 8.0)) ** 2, rel_tol=1e-6)
    assert math.isclose(by_name1["Toffoli carry-fanout"]["racf_schumann_1anc"]["gamma"], 9.0, rel_tol=1e-6)
    assert math.isclose(by_name1["Toffoli carry-fanout"]["racf_ufrecht_0anc"]["gamma"],
                        chain_cut_gamma(math.pi, 2, 1) ** 2, rel_tol=1e-6)
    # Two CCZ (ZX, Gamma=9 each) and one CCP(pi/2) (AND-ancilla rewrite): all three are direct cuts.
    assert by_name1["Ctrl-Draper 2b (n=5)"]["racf_schumann_1anc"]["num_direct_cuts"] == 3
    assert by_name1["Ctrl-Draper 2b (n=5)"]["racf_schumann_1anc"]["num_sw_cut_gates"] == 0
    assert math.isclose(by_name1["Ctrl-Draper 2b (n=5)"]["racf_schumann_1anc"]["gamma"],
                        81.0 * (1.0 + math.sqrt(2.0)) ** 2, rel_tol=1e-6)
    assert by_name1["Ctrl-Draper 2b (n=5)"]["racf_schumann_1anc"]["gamma"] < 1e4

    assert PHASE2_JSON.exists(), "Run scripts/run_hardware_executable_benchmark.py first"
    p2 = json.loads(PHASE2_JSON.read_text(encoding="utf-8"))
    assert all(e["semantic_equiv_all_4_bases"] for e in p2["runs"]["opt1"])
    assert all(e["semantic_equiv_all_4_bases"] for e in p2["runs"]["opt3"])
    s_opt1 = p2["summary"]["opt1_raw_executable"]["cz_vs_rzz"]
    s_opt1_c = p2["summary"]["opt1_consolidated_executable"]["cz_vs_rzz"]
    assert s_opt1["executable_count"] == 28
    assert s_opt1["regime_counts"]["III"] >= 3
    assert s_opt1_c["regime_counts"]["III"] == 2  # MQT full_adder & half_adder survive 2q consolidation
    by_name2 = {e["name"]: e for e in p2["runs"]["opt1"]}
    assert by_name2["MQT full_adder (n=4)"]["cons_pairs"]["cz_vs_rzz"]["regime"] == "III"
    assert by_name2["MQT half_adder (n=5)"]["cons_pairs"]["cz_vs_rzz"]["regime"] == "III"
    assert by_name2["MQT full_adder (n=4)"]["racf"]["schumann_1anc"]["gamma"] <= 1000.0
    assert by_name2["MQT half_adder (n=5)"]["racf"]["schumann_1anc"]["gamma"] <= 100.0
