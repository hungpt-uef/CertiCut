"""Ancilla-free ZX cut of CCZ (Ufrecht et al. 2023, Eq. 28): exact reconstruction and finite shots."""

from __future__ import annotations

import math

import numpy as np
import pytest
from qiskit import QuantumCircuit

from certicut.qiskit_bridge.finite_shot_prediction import expectation_from_mu, predict_rmse
from certicut.qiskit_bridge.zx_cut import (
    build_zx_plan_terms,
    exact_zx_expectations,
    run_zx_mc_trials,
    ufrecht_ccz_terms,
)


def _ccz_circuit(seed: int, wires: tuple[int, int, int] = (0, 1, 2)) -> QuantumCircuit:
    """Random single-qubit layer, CCZ, random single-qubit layer."""
    rng = np.random.default_rng(seed)
    qc = QuantumCircuit(3)

    def layer() -> None:
        for q in range(3):
            theta, phi, lam = rng.uniform(0.0, 2.0 * math.pi, 3)
            qc.u(float(theta), float(phi), float(lam), q)

    layer()
    qc.ccz(*wires)
    layer()
    return qc


def test_decomposition_has_published_one_norm() -> None:
    terms = ufrecht_ccz_terms()
    assert len(terms) == 16
    assert math.isclose(sum(abs(t.coefficient) for t in terms), 4.5)


@pytest.mark.parametrize("partition", [(0, 0, 1), (1, 0, 0), (0, 1, 0)])
def test_exact_reconstruction_matches_uncut_circuit(partition: tuple[int, ...]) -> None:
    for seed, observable in enumerate(("ZZZ", "XIX", "XYZ", "IXI", "YYX", "ZXI", "IIZ", "XXX")):
        terms = build_zx_plan_terms(_ccz_circuit(seed), partition, observable)
        mu = exact_zx_expectations(terms)
        assert expectation_from_mu(terms.coefficients, mu) == pytest.approx(terms.reference, abs=1e-9)
        assert terms.Gamma == pytest.approx(20.25)


def test_monte_carlo_is_unbiased_with_predicted_spread() -> None:
    terms = build_zx_plan_terms(_ccz_circuit(3), (0, 0, 1), "XIX")
    terms.mu_ideal = exact_zx_expectations(terms)
    pred = predict_rmse(terms, 400, noisy=False)
    trials = np.random.SeedSequence(12345).spawn(60)
    estimates = run_zx_mc_trials(terms, n_mc=400, trial_seed_sequences=trials)
    assert abs(estimates.mean() - terms.reference) < 4.0 * pred.rmse / math.sqrt(len(trials))
    assert 0.7 < estimates.std() / pred.rmse < 1.3


def test_rejects_plans_it_cannot_cut() -> None:
    crossing = _ccz_circuit(0)
    crossing.cz(1, 2)
    with pytest.raises(ValueError, match="crosses the partition"):
        build_zx_plan_terms(crossing, (0, 0, 1), "ZZZ")
    with pytest.raises(ValueError, match="exactly one crossing CCZ"):
        build_zx_plan_terms(_ccz_circuit(0), (0, 0, 0), "ZZZ")
    ccp = QuantumCircuit(3)
    ccp.mcp(math.pi / 4, [0, 1], 2)
    with pytest.raises(ValueError, match="not a CCZ"):
        build_zx_plan_terms(ccp, (0, 0, 1), "ZZZ")
