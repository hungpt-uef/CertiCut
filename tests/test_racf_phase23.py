"""Tests for RACF Phase 2 (hardware gate sets, natural circuits, set regret) and
Phase 3 (exact finite-shot RMSE predictor)."""

from __future__ import annotations

import math

import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator

from certicut.circuits.racf_natural import (
    flatten_to_standard_gates,
    heisenberg_ladder_trotter,
    mqt_bench_algorithm,
    multi_qubit_gate_histogram,
    two_community_weighted_graph,
    vbe_adder,
)
from certicut.costs.hardware_bases import (
    HARDWARE_BASES,
    SQRT_ISWAP_MATRIX,
    balanced_bipartitions,
    cx_to_sqrt_iswap_template,
    interaction_log_weights,
    lower_to_hardware_basis,
    num_balanced_bipartitions,
    partition_cost_vector,
    set_level_regret,
)
from certicut.costs.multi_qubit import extract_racf_structure
from certicut.optimization.racf import solve_racf
from certicut.qiskit_bridge.finite_shot_prediction import (
    build_cut_plan_terms,
    depolarizing_noise_model,
    exact_fragment_expectations,
    expectation_from_mu,
    predict_rmse,
    predicted_mc_variance,
    predicted_mc_variance_two_fragment_closed_form,
    qpd_term_count,
    run_mc_trials,
)


def _equiv_with_layout(lowered: QuantumCircuit, original: QuantumCircuit) -> bool:
    return Operator.from_circuit(lowered).equiv(Operator(original), atol=1e-7)


# --------------------------------------------------------------------------- Phase 2


def test_sqrt_iswap_template_reproduces_cx():
    singles, phase = cx_to_sqrt_iswap_template()
    assert len(singles) == 6
    qc = QuantumCircuit(2)
    qc.cx(0, 1)
    low = lower_to_hardware_basis(qc, "google_siswap")
    assert _equiv_with_layout(low, qc)
    names = {inst.operation.name for inst in low.data if len(inst.qubits) == 2}
    assert names <= {"siswap"}
    assert np.allclose(SQRT_ISWAP_MATRIX @ SQRT_ISWAP_MATRIX.conj().T, np.eye(4))


@pytest.mark.parametrize("basis", HARDWARE_BASES)
def test_lowering_is_unitary_equivalent(basis):
    qc = QuantumCircuit(3)
    qc.h(0)
    qc.ccx(0, 1, 2)
    qc.rzz(0.37, 1, 2)
    qc.cp(0.4, 0, 2)
    low = lower_to_hardware_basis(qc, basis)
    assert max((len(i.qubits) for i in low.data), default=0) <= 2
    assert _equiv_with_layout(low, qc)


def test_consolidated_weights_are_basis_invariant_for_2q_circuits():
    qc = heisenberg_ladder_trotter(6, steps=1, dt=0.1, seed=3)
    parts = balanced_bipartitions(6)
    vectors = []
    for basis in HARDWARE_BASES:
        low = lower_to_hardware_basis(qc, basis)
        vectors.append(partition_cost_vector(parts, interaction_log_weights(low, consolidated=True)))
    for vec in vectors[1:]:
        assert np.allclose(vec, vectors[0], atol=1e-7)
    # ...but primitive weights are not (sqrt-iSWAP costs strictly more than CZ)
    prim_cz = partition_cost_vector(parts, interaction_log_weights(lower_to_hardware_basis(qc, "ibm_cz"), consolidated=False))
    prim_sw = partition_cost_vector(parts, interaction_log_weights(lower_to_hardware_basis(qc, "google_siswap"), consolidated=False))
    assert prim_sw.min() > prim_cz.min() + 1.0


@pytest.mark.parametrize("n", [4, 5, 6, 7])
def test_balanced_bipartitions_enumeration(n):
    parts = balanced_bipartitions(n)
    assert parts.shape == (num_balanced_bipartitions(n), n)
    assert np.all(parts[:, 0] == 0)
    sizes = parts.sum(axis=1)
    assert set(sizes.tolist()) <= {n // 2, (n + 1) // 2}
    assert len({tuple(r) for r in parts.tolist()}) == parts.shape[0]


def test_set_level_regret_min_max():
    src = np.array([1.0, 1.0, 2.0, 3.0])
    tgt = np.array([0.5, 2.0, 0.5, 1.0])
    r = set_level_regret("A", "B", src, tgt)
    assert r.num_source_optima == 2 and r.num_target_optima == 2
    assert r.log_r_min == pytest.approx(0.0)
    assert r.log_r_max == pytest.approx(1.5)
    assert r.r_max == pytest.approx(math.exp(1.5))


def test_enumeration_matches_mip_consolidated_optimum():
    qc = heisenberg_ladder_trotter(6, steps=1, dt=0.1, seed=1)
    low = lower_to_hardware_basis(qc, "ibm_cz")
    parts = balanced_bipartitions(6)
    vec = partition_cost_vector(parts, interaction_log_weights(low, consolidated=True))
    res = solve_racf(low, num_fragments=2, lower_capacities=(3, 3), upper_capacities=(3, 3),
                     direct_cut_mode="none", lift_lowered_3q=False, build_realized=False)
    assert res.objective_log_cost == pytest.approx(vec.min(), abs=1e-6)


def test_flatten_and_mqt_bench_keep_multi_controlled_gates():
    qc = mqt_bench_algorithm("qwalk", 5)
    names = {inst.operation.name for inst in qc.data}
    assert "measure" not in names and "barrier" not in names
    hist = multi_qubit_gate_histogram(qc)
    assert any(k.startswith("mcx") for k in hist)
    flat = flatten_to_standard_gates(qc)
    assert len(flat.data) == len(qc.data)


def test_two_community_graph_rejects_odd_half():
    with pytest.raises(ValueError):
        two_community_weighted_graph(10)
    edges = two_community_weighted_graph(12, bridges=2, seed=0)
    crossing = [e for e in edges if (e[0] < 6) != (e[1] < 6)]
    assert len(crossing) == 2


def test_as_lowered_candidate_dominates_consolidated_and_realizes_exactly():
    qc = vbe_adder(2)
    low = lower_to_hardware_basis(qc, "ibm_cz")
    n = low.num_qubits
    caps = (n // 2, n // 2), ((n + 1) // 2, (n + 1) // 2)
    cons = solve_racf(low, num_fragments=2, lower_capacities=caps[0], upper_capacities=caps[1],
                      direct_cut_mode="none", lift_lowered_3q=False, build_realized=False)
    lifted = solve_racf(low, num_fragments=2, lower_capacities=caps[0], upper_capacities=caps[1],
                        direct_cut_mode="none", lift_lowered_3q=True, build_realized=True)
    assert lifted.objective_log_cost <= cons.objective_log_cost + 1e-9
    assert Operator(lifted.realized_circuit).equiv(Operator.from_circuit(low), atol=1e-7)
    structure = extract_racf_structure(low, direct_cut_mode="none", lift_lowered_3q=True)
    lifted_specs = [g for g in structure.multi_qubit_gates if any(c.strategy == "as_lowered" for c in g.candidates)]
    assert lifted_specs, "lifted 3q windows must carry an as_lowered candidate"


@pytest.mark.parametrize("kind,n", [("mcx", 5), ("mcz", 5), ("mcx", 6)])
def test_qiskit_lowered_realization_matches_weights(kind, n):
    qc = QuantumCircuit(n)
    for q in range(n):
        qc.ry(0.3 + 0.1 * q, q)
    if kind == "mcx":
        qc.mcx(list(range(n - 1)), n - 1)
    else:
        qc.mcp(math.pi, list(range(n - 1)), n - 1)
    caps = (n // 2, n // 2), ((n + 1) // 2, (n + 1) // 2)
    res = solve_racf(qc, num_fragments=2, lower_capacities=caps[0], upper_capacities=caps[1],
                     direct_cut_mode="none", lift_lowered_3q=False, consolidate_background_2q=True, build_realized=True)
    assert Operator(res.realized_circuit).equiv(Operator(qc), atol=1e-7)
    realized_cost = partition_cost_vector(
        np.asarray([res.partition], dtype=np.int8), interaction_log_weights(res.realized_circuit, consolidated=False)
    )[0]
    assert realized_cost == pytest.approx(res.objective_log_cost, abs=1e-6)


# --------------------------------------------------------------------------- Phase 3


def _small_cut_circuit() -> QuantumCircuit:
    qc = QuantumCircuit(4)
    for q in range(4):
        qc.ry(0.3 + 0.4 * q, q)
    qc.cx(0, 1)
    qc.cx(2, 3)
    qc.rzz(0.7, 1, 2)
    qc.cp(0.9, 0, 3)
    qc.ry(0.2, 1)
    return qc


@pytest.fixture(scope="module")
def small_terms():
    terms = build_cut_plan_terms(_small_cut_circuit(), [0, 0, 1, 1], "ZZZZ")
    terms.mu_ideal = exact_fragment_expectations(terms)
    terms.mu_noisy = exact_fragment_expectations(terms, noise_model=depolarizing_noise_model())
    return terms


def test_term_enumeration_gamma_matches_qpd_overhead(small_terms):
    n_terms, gamma_sq = qpd_term_count(_small_cut_circuit(), [0, 0, 1, 1])
    assert small_terms.num_terms == n_terms == 36
    assert small_terms.Gamma == pytest.approx(gamma_sq)
    rzz_gamma = 1 + 2 * abs(math.sin(0.7))
    cp_gamma = 1 + 2 * abs(math.sin(0.9 / 2))
    assert small_terms.gamma == pytest.approx(rzz_gamma * cp_gamma)


def test_exact_fragment_expectations_reconstruct_statevector(small_terms):
    assert expectation_from_mu(small_terms.coefficients, small_terms.mu_ideal) == pytest.approx(small_terms.reference, abs=1e-10)
    noisy = expectation_from_mu(small_terms.coefficients, small_terms.mu_noisy)
    assert abs(noisy - small_terms.reference) > 1e-4  # depolarizing noise biases the estimate


def test_zero_noise_model_equals_ideal(small_terms):
    zero = depolarizing_noise_model(0.0, 0.0)
    mu0 = exact_fragment_expectations(small_terms, noise_model=zero)
    assert np.allclose(mu0, small_terms.mu_ideal, atol=1e-12)


def test_general_variance_matches_closed_form_two_fragments(small_terms):
    for n_mc in (1, 7, 1365):
        assert predicted_mc_variance(small_terms.coefficients, small_terms.mu_ideal, n_mc) == pytest.approx(
            predicted_mc_variance_two_fragment_closed_form(small_terms.coefficients, small_terms.mu_ideal, n_mc), rel=1e-10
        )


def test_variance_reduces_to_multinomial_for_deterministic_fragments():
    rng = np.random.default_rng(0)
    coeffs = rng.normal(size=8)
    mu = rng.choice([-1.0, 1.0], size=(8, 2))
    gamma = np.abs(coeffs).sum()
    p = np.abs(coeffs) / gamma
    mean = float(np.dot(coeffs, mu.prod(axis=1)))
    expected = (gamma**2 * float(np.dot(p, mu.prod(axis=1) ** 2)) - mean**2) / 50
    assert predicted_mc_variance(coeffs, mu, 50) == pytest.approx(expected, rel=1e-12)


def test_variance_matches_brute_force_three_fragments():
    """Exact expectation over the multinomial + binomial shot model for a tiny 3-fragment case."""

    coeffs = np.array([0.7, -0.4])
    mu = np.array([[0.3, -0.5, 0.8], [0.6, 0.1, -0.9]])
    n_mc = 3
    gamma = np.abs(coeffs).sum()
    p = np.abs(coeffs) / gamma
    sign = np.sign(coeffs)
    second = 0.0
    for n0 in range(n_mc + 1):
        counts = (n0, n_mc - n0)
        prob_counts = math.comb(n_mc, n0) * p[0] ** n0 * p[1] ** (n_mc - n0)
        # E[O_hat^2 | counts]: fragment means are independent across terms and fragments
        m1 = sum(sign[i] * counts[i] * mu[i].prod() for i in range(2))
        var_cond = 0.0
        for i in range(2):
            if counts[i] == 0:
                continue
            second_moment = np.prod(mu[i] ** 2 + (1 - mu[i] ** 2) / counts[i])
            var_cond += counts[i] ** 2 * (second_moment - mu[i].prod() ** 2)
        second += prob_counts * (gamma / n_mc) ** 2 * (m1**2 + var_cond)
    mean = float(np.dot(coeffs, mu.prod(axis=1)))
    assert predicted_mc_variance(coeffs, mu, n_mc) == pytest.approx(second - mean**2, rel=1e-12)


def test_mc_runner_is_seed_reproducible_and_unbiased_scale(small_terms):
    a = run_mc_trials(small_terms, n_mc=200, seeds=[0, 1, 2])
    b = run_mc_trials(small_terms, n_mc=200, seeds=[0, 1, 2])
    assert np.allclose(a, b)
    pred = predict_rmse(small_terms, 200, noisy=False)
    assert pred.bias == pytest.approx(0.0, abs=1e-10)
    assert np.all(np.abs(a - small_terms.reference) < 6 * pred.rmse)


def test_mc_runner_batched_mode_still_available(small_terms):
    a = run_mc_trials(small_terms, n_mc=100, seeds=[3], independent_pub_seeds=False)
    b = run_mc_trials(small_terms, n_mc=100, seeds=[3], independent_pub_seeds=True)
    assert a.shape == b.shape == (1,)
    assert np.all(np.isfinite(np.concatenate([a, b])))
