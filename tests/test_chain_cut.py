"""Ancilla-free chain cut of a multi-controlled phase (conditional measurements, two fragments)."""

from __future__ import annotations

import math

import numpy as np
import pytest
from qiskit import QuantumCircuit

from certicut.costs.chain_cut import chain_cut_gamma, rotation_measure
from certicut.optimization.racf import brute_force_racf, solve_racf
from certicut.qiskit_bridge.finite_shot_prediction import expectation_from_mu, predict_rmse
from certicut.qiskit_bridge.zx_cut import (
    build_zx_plan_terms,
    chain_cut_terms,
    exact_zx_expectations,
    qudit_two_design,
    run_zx_mc_trials,
)

CCZ_GAMMA = (22.0 + math.sqrt(97.0)) / 9.0
C3Z_31_GAMMA = (18.0 + math.sqrt(65.0)) / 7.0
C3Z_22_GAMMA = 2.0 + 8.0 / 9.0 + 185.0 / 153.0


def _s(alpha: float) -> float:
    return abs(math.sin(alpha / 2.0))


@pytest.mark.parametrize(
    "alpha, m, n, gamma",
    [
        (math.pi, 1, 1, 3.0),
        (math.pi / 2, 1, 1, 1.0 + 2.0 * math.sin(math.pi / 4)),
        (math.pi, 2, 1, CCZ_GAMMA),
        (math.pi, 1, 2, CCZ_GAMMA),
        (math.pi, 3, 1, C3Z_31_GAMMA),
        (math.pi, 2, 2, C3Z_22_GAMMA),
        (math.pi, 3, 3, 2.0 + 8.0 / 7.0 + 137.0 / 105.0),
        (0.0, 2, 1, 1.0),
        (2.0 * math.pi, 2, 2, 1.0),
    ],
)
def test_one_norm_known_values(alpha: float, m: int, n: int, gamma: float) -> None:
    assert chain_cut_gamma(alpha, m, n) == pytest.approx(gamma, abs=1e-8)
    assert sum(abs(t.coefficient) for t in chain_cut_terms(alpha, m, n)) == pytest.approx(gamma, abs=1e-8)


@pytest.mark.parametrize("alpha", [math.pi, 2.2, math.pi / 4, 0.1, -1.3, 4.5])
@pytest.mark.parametrize("m, n", [(1, 1), (2, 1), (1, 3)])
def test_closed_form_is_the_linear_program_optimum(alpha: float, m: int, n: int) -> None:
    closed = sum(abs(w) for w, _, _ in rotation_measure(alpha, m, n))
    program = sum(abs(w) for w, _, _ in rotation_measure(alpha, m, n, method="lp"))
    assert closed == pytest.approx(program, abs=1e-8)


@pytest.mark.parametrize("alpha, m, n", [(math.pi, 2, 2), (0.7, 3, 2), (-2.0, 2, 3), (math.pi / 4, 3, 1)])
def test_rotation_measure_has_the_required_moments(alpha: float, m: int, n: int) -> None:
    def c(k: int) -> float:
        r = 2**k - 1
        return 2.0 * (r - 1) / (3.0 * r)

    s, kappa = math.sin(alpha / 2), math.cos(alpha / 2)
    moments = np.zeros((3, 3))
    for w, phi, psi in rotation_measure(alpha, m, n):
        moments += w * np.outer([1, math.cos(phi), math.sin(phi)], [1, math.cos(psi), math.sin(psi)])
    expected = [[1, kappa, s * c(m)], [kappa, 1, 0], [s * c(n), 0, 0]]
    np.testing.assert_allclose(moments, expected, atol=1e-8)


@pytest.mark.parametrize("m, n", [(2, 2), (3, 3), (3, 2), (6, 6)])
def test_linear_program_converges_over_angles(m: int, n: int) -> None:
    """The column generation once failed with a numerical solver error at many of these angles."""
    once_failed = [27.5, 125.0, 145.0, 147.5, 170.0, 182.5, 202.5]
    small = [180.0 / 2**k for k in range(3, 7)]  # phases of the Draper adder
    for degrees in [*once_failed, *small, *np.arange(0.0, 361.0, 30.0)]:
        alpha = math.radians(degrees)
        measure = rotation_measure(alpha, m, n)
        total = sum(w for w, _, _ in measure)
        assert total == pytest.approx(1.0, abs=1e-8), degrees


@pytest.mark.parametrize("r, size", [(1, 1), (3, 72), (7, 2352)])
def test_qudit_two_design(r: int, size: int) -> None:
    design = np.array(qudit_two_design(r))
    assert len(design) == size
    traces = np.abs(np.einsum("ij,kij->k", design[0].conj(), design)) ** 4  # group: one row suffices
    assert traces.mean() == pytest.approx(1.0 if r == 1 else 2.0, abs=1e-8)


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
    "alpha, partition, observables",
    [
        (math.pi, (0, 0, 1), ("ZZZ", "XIX", "YXI", "IXZ", "XXX")),
        (math.pi / 4, (0, 1, 0), ("ZZZ", "XIX", "YXI", "IXZ", "XXX")),
        (-2.0, (1, 0, 0), ("ZZZ", "XIX", "YXI", "IXZ", "XXX")),
        (math.pi, (0, 0, 0, 1), ("XIXY",)),
        (math.pi, (0, 1, 0, 1), ("XIXY", "YXIX")),
        (math.pi / 4, (0, 0, 1, 1), ("XXXX", "IXZX")),
    ],
)
def test_chain_cut_reconstructs_uncut_circuit(
    alpha: float, partition: tuple[int, ...], observables: tuple[str, ...]
) -> None:
    n = len(partition)
    m = partition.count(0)
    for seed, observable in enumerate(observables):
        terms = build_zx_plan_terms(_phase_circuit(seed, n, alpha), partition, observable, decomposition="chain")
        mu = exact_zx_expectations(terms)
        assert expectation_from_mu(terms.coefficients, mu) == pytest.approx(terms.reference, abs=1e-8)
        assert terms.gamma == pytest.approx(chain_cut_gamma(alpha, m, n - m), abs=1e-8)


def test_monte_carlo_is_unbiased_with_predicted_spread() -> None:
    terms = build_zx_plan_terms(_phase_circuit(3, 3, math.pi), (0, 0, 1), "XIX", decomposition="chain")
    terms.mu_ideal = exact_zx_expectations(terms)
    pred = predict_rmse(terms, 400, noisy=False)
    trials = np.random.SeedSequence(12345).spawn(60)
    estimates = run_zx_mc_trials(terms, n_mc=400, trial_seed_sequences=trials)
    assert abs(estimates.mean() - terms.reference) < 4.0 * pred.rmse / math.sqrt(len(trials))
    assert 0.7 < estimates.std() / pred.rmse < 1.3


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
        ("ccz", "ufrecht", CCZ_GAMMA**2),
        ("ccp", "ufrecht", None),
        ("c3z", "ufrecht", None),
    ],
)
def test_racf_uses_chain_cut_and_matches_brute_force(kind: str, mode: str, gamma_sq: float | None) -> None:
    result = solve_racf(_bridge(kind), direct_cut_mode=mode)
    if kind == "ccp":
        gamma_sq = chain_cut_gamma(math.pi / 4, 2, 1) ** 2
    if gamma_sq is not None:
        assert result.gamma == pytest.approx(gamma_sq)
        assert [s.candidate_id for s in result.selections] == ["direct_chain"]
    oracle, _, _ = brute_force_racf(_bridge(kind), direct_cut_mode=mode)
    assert result.objective_log_cost == pytest.approx(oracle, abs=1e-7)


def test_c3z_cost_depends_on_the_split() -> None:
    gate = QuantumCircuit(4)
    gate.mcp(math.pi, [0, 1, 2], 3)
    two_two = solve_racf(gate, direct_cut_mode="ufrecht", lower_capacities=(2, 2), upper_capacities=(2, 2))
    three_one = solve_racf(gate, direct_cut_mode="ufrecht", lower_capacities=(1, 1), upper_capacities=(3, 3))
    assert two_two.gamma == pytest.approx(C3Z_22_GAMMA**2)
    assert three_one.gamma == pytest.approx(C3Z_31_GAMMA**2)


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
