"""Ancilla-free direct cut of a multi-controlled phase by parity measurements (no ancilla, two fragments)."""

from __future__ import annotations

import math

import numpy as np
import pytest
from qiskit import QuantumCircuit

from certicut.costs.multi_qubit import parity_cut_gamma
from certicut.optimization.racf import brute_force_racf, solve_racf
from certicut.qiskit_bridge.finite_shot_prediction import expectation_from_mu
from certicut.qiskit_bridge.zx_cut import build_zx_plan_terms, exact_zx_expectations, parity_cut_terms


def _s(alpha: float) -> float:
    return abs(math.sin(alpha / 2.0))


@pytest.mark.parametrize(
    "alpha, m, n, gamma",
    [
        (math.pi, 1, 1, 3.0),
        (math.pi, 2, 1, 4.0),
        (math.pi, 3, 1, 4.5),
        (math.pi, 2, 2, 5.0),
        (math.pi, 3, 2, 5.5),
        (math.pi / 4, 2, 1, 1.0 + 3.0 * _s(math.pi / 4)),
        (math.pi / 4, 3, 1, 1.0 + 3.5 * _s(math.pi / 4)),
    ],
)
def test_one_norm_formula_and_terms_agree(alpha: float, m: int, n: int, gamma: float) -> None:
    assert parity_cut_gamma(alpha, m, n) == pytest.approx(gamma)
    assert sum(abs(t.coefficient) for t in parity_cut_terms(alpha, m, n)) == pytest.approx(gamma)


def _phase_circuit(seed: int, num_qubits: int, alpha: float) -> QuantumCircuit:
    rng = np.random.default_rng(seed)
    qc = QuantumCircuit(num_qubits)

    def layer() -> None:
        for q in range(num_qubits):
            theta, phi, lam = rng.uniform(0.0, 2.0 * math.pi, 3)
            qc.u(float(theta), float(phi), float(lam), q)

    layer()
    qc.mcp(alpha, list(range(num_qubits - 1)), num_qubits - 1)
    layer()
    return qc


@pytest.mark.parametrize(
    "alpha, partition",
    [
        (math.pi, (0, 0, 1)),
        (math.pi / 4, (0, 1, 0)),
        (-2.0, (1, 0, 0)),
        (math.pi, (0, 0, 0, 1)),
        (math.pi, (0, 1, 0, 1)),
        (math.pi / 4, (0, 0, 1, 1)),
        (math.pi / 4, (1, 0, 0, 0)),
    ],
)
def test_parity_cut_reconstructs_uncut_circuit(alpha: float, partition: tuple[int, ...]) -> None:
    n = len(partition)
    for seed, letters in enumerate(("ZZZZ", "XIXY", "YXIX", "IXZX", "XXXX")):
        terms = build_zx_plan_terms(_phase_circuit(seed, n, alpha), partition, letters[:n], decomposition="parity")
        mu = exact_zx_expectations(terms)
        assert expectation_from_mu(terms.coefficients, mu) == pytest.approx(terms.reference, abs=1e-9)
        m = partition.count(0)
        assert terms.gamma == pytest.approx(parity_cut_gamma(alpha, m, n - m))


def _bridge(kind: str) -> QuantumCircuit:
    qc = QuantumCircuit(4)
    qc.h(range(4))
    if kind == "ccz":
        qc.ccz(1, 2, 0)
    elif kind == "ccp":
        qc.mcp(math.pi / 4, [1, 2], 0)
    else:
        qc.mcp(math.pi, [0, 1, 2], 3)
    qc.rzz(math.pi / 16, 2, 3)
    return qc


@pytest.mark.parametrize(
    "kind, mode, gamma_sq",
    [
        ("ccz", "ufrecht", 16.0),
        ("ccp", "ufrecht", (1.0 + 3.0 * math.sin(math.pi / 8)) ** 2),
        ("c3z", "ufrecht", None),
    ],
)
def test_racf_uses_parity_cut_and_matches_brute_force(kind: str, mode: str, gamma_sq: float | None) -> None:
    result = solve_racf(_bridge(kind), direct_cut_mode=mode)
    if gamma_sq is not None:
        assert result.gamma == pytest.approx(gamma_sq)
        assert [s.candidate_id for s in result.selections] == ["direct_parity"]
    oracle, _, _ = brute_force_racf(_bridge(kind), direct_cut_mode=mode)
    assert result.objective_log_cost == pytest.approx(oracle, abs=1e-7)


def test_c3z_cost_depends_on_the_split() -> None:
    gate = QuantumCircuit(4)
    gate.mcp(math.pi, [0, 1, 2], 3)
    two_two = solve_racf(gate, direct_cut_mode="ufrecht", lower_capacities=(2, 2), upper_capacities=(2, 2))
    three_one = solve_racf(gate, direct_cut_mode="ufrecht", lower_capacities=(1, 1), upper_capacities=(3, 3))
    assert two_two.gamma == pytest.approx(25.0)
    assert three_one.gamma == pytest.approx(20.25)


@pytest.mark.parametrize("counted", [False, True])
def test_one_ancilla_mode_keeps_the_ancilla_free_cuts(counted: bool) -> None:
    """Columns are cumulative: a plan may mix an ancilla cut with an ancilla-free one."""
    qc = _bridge("ccz")
    one = solve_racf(qc, direct_cut_mode="schumann", count_ancillas_in_capacity=counted)
    free = solve_racf(qc, direct_cut_mode="ufrecht")
    assert one.objective_log_cost <= free.objective_log_cost + 1e-9
    oracle, _, _ = brute_force_racf(qc, direct_cut_mode="schumann", count_ancillas_in_capacity=counted)
    assert one.objective_log_cost == pytest.approx(oracle, abs=1e-7)


def test_three_fragments_match_brute_force() -> None:
    qc = QuantumCircuit(6)
    qc.h(range(6))
    qc.mcp(math.pi, [0, 1, 2], 3)
    qc.mcp(math.pi / 4, [3, 4], 5)
    qc.cz(1, 5)
    result = solve_racf(qc, num_fragments=3, direct_cut_mode="ufrecht")
    oracle, _, _ = brute_force_racf(qc, num_fragments=3, direct_cut_mode="ufrecht")
    assert result.objective_log_cost == pytest.approx(oracle, abs=1e-7)
