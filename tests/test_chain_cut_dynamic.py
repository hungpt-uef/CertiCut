"""Chain cut as a dynamic circuit, and its variant that measures every gate qubit in every shot."""

from __future__ import annotations

import math

import numpy as np
import pytest
from qiskit import QuantumCircuit

from certicut.costs.chain_cut import chain_correction, chain_cut_gamma, rotation_measure
from certicut.qiskit_bridge.zx_cut import (
    _embed,
    _weyl_operators,
    build_zx_plan_terms,
    exact_zx_expectations,
    qudit_two_design,
    run_dynamic_trials,
)


def _phase_circuit(num_qubits: int, alpha: float) -> QuantumCircuit:
    rng = np.random.default_rng(5)
    qc = QuantumCircuit(num_qubits)
    for q in range(num_qubits):
        qc.u(*map(float, rng.uniform(0.0, math.pi, 3)), q)
    qc.mcp(alpha, list(range(num_qubits - 1)), num_qubits - 1)
    for q in range(num_qubits):
        qc.u(*map(float, rng.uniform(0.0, math.pi, 3)), q)
    return qc


def test_dynamic_fragments_use_conditional_measurements_and_no_ancilla() -> None:
    terms = build_zx_plan_terms(_phase_circuit(3, math.pi), (0, 0, 1), "XYZ", decomposition="chain", dynamic=True)
    circuits = {label: [qc for group in terms.experiments[label] for qc in group] for label in terms.labels}
    assert {qc.num_qubits for qc in circuits["a"]} == {2}
    assert {qc.num_qubits for qc in circuits["b"]} == {1}
    assert any("if_else" in qc.count_ops() for qc in circuits["a"])
    assert not any("if_else" in qc.count_ops() for qc in circuits["b"])


def test_dynamic_sampling_matches_exact_term_means() -> None:
    args = (_phase_circuit(3, math.pi), (0, 0, 1), "XIX")
    mu = exact_zx_expectations(build_zx_plan_terms(*args, decomposition="chain"))
    dynamic = build_zx_plan_terms(*args, decomposition="chain", dynamic=True)
    estimates, means, shots = run_dynamic_trials(dynamic, n_mc=2000, trials=10, seed=np.random.SeedSequence(3))
    spread = np.sqrt(np.maximum(1.0 - mu**2, 0.0) / shots[:, None])
    assert np.all(np.abs(means - mu) <= 4.5 * spread + 1e-9)
    assert abs(estimates.mean() - dynamic.reference) < 5.0 * dynamic.gamma / math.sqrt(2000 * 10)


def _superop(kraus: np.ndarray) -> np.ndarray:
    return np.kron(kraus, kraus.conj())


def _side(k: int) -> tuple[np.ndarray, ...]:
    """R, twirled signed measurement of all k qubits, dephasing U_0, and the Weyl correction."""
    dim, r = 2**k, 2**k - 1
    reflection = np.diag([1.0] * r + [-1.0])
    projectors = [np.diag(row) for row in np.eye(dim)]
    signed = sum(_superop(p) for p in projectors[:-1]) - _superop(projectors[-1])
    design = [_embed(u, 1.0) for u in qudit_two_design(r)]
    twirled = sum(_superop(v.conj().T) @ signed @ _superop(v) for v in design) / len(design)
    dephased = (np.eye(dim**2) + _superop(reflection)) / 2.0
    weyl = [_superop(_embed(w, sign)) for w in _weyl_operators(r)[1:] for sign in (1.0, -1.0)]
    return reflection, twirled, dephased, (sum(weyl) / len(weyl) if weyl else dephased)


@pytest.mark.parametrize(("alpha", "m", "n"), [(math.pi, 2, 1), (math.pi / 4, 2, 1), (math.pi / 2, 2, 2), (math.pi, 3, 1)])
def test_fixed_measurements_reproduce_the_gate(alpha: float, m: int, n: int) -> None:
    s = math.sin(alpha / 2.0)
    (ra, ma, _, wa), (rb, mb, _, wb) = _side(m), _side(n)
    ca, cb = chain_correction(m, adaptive=False), chain_correction(n, adaptive=False)

    def rotation(reflection: np.ndarray, phi: float) -> np.ndarray:
        return _superop(np.diag(np.exp(0.5j * phi * np.diag(reflection))))

    terms = []
    for sign, phi in ((1.0, math.pi / 2), (-1.0, -math.pi / 2)):
        half = sign * s / 2.0
        terms += [(half, ma, rotation(rb, phi)), (half, rotation(ra, phi), mb),
                  (-half * ca, wa, rotation(rb, phi)), (-half * cb, rotation(ra, phi), wb)]
    terms += [(w, rotation(ra, p), rotation(rb, q)) for w, p, q in rotation_measure(alpha, m, n, adaptive=False)]
    local_a, local_b = rotation(ra, -alpha / 2.0), rotation(rb, -alpha / 2.0)
    da, db = 2**m, 2**n
    total = sum(w * np.kron(local_a @ x, local_b @ y) for w, x, y in terms)
    total = total.reshape([da, da, db, db] * 2).transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape((da * db) ** 2, -1)
    gate = np.diag([1.0 + 0j] * (da * db - 1) + [np.exp(1j * alpha)])
    assert np.abs(total - _superop(gate)).max() < 1e-9
    assert sum(abs(w) for w, _, _ in terms) == pytest.approx(chain_cut_gamma(alpha, m, n, adaptive=False))


def test_fixed_measurement_overheads() -> None:
    assert chain_cut_gamma(math.pi, 2, 1, adaptive=False) == pytest.approx((8 + math.sqrt(13)) / 3)
    assert chain_cut_gamma(math.pi, 1, 1, adaptive=False) == pytest.approx(3.0)
    for m, n in ((2, 1), (3, 1), (2, 2), (4, 3)):
        published = 4.5 if (m, n) == (2, 1) else (5.0 if n == 1 else 6.0)
        gammas = [1.0 + 2.0, chain_cut_gamma(math.pi, m, n), chain_cut_gamma(math.pi, m, n, adaptive=False), published]
        assert gammas == sorted(gammas)
