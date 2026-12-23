"""Exact finite-shot RMSE prediction and Monte Carlo validation for gate-cut QPD plans (RACF Phase 3).

Estimator (standard unbiased QPD Monte Carlo with per-term shot pooling):
  draw ``n ~ Multinomial(N, p)`` with ``p_i = |a_i| / gamma``; run every fragment subexperiment of
  term ``i`` with ``n_i`` shots; ``O_hat = (gamma / N) * sum_i sign(a_i) n_i prod_f mean_{i,f}``.

For fragment expectations ``mu_{i,f}`` (outcomes are +-1, so ``sigma^2 = 1 - mu^2``) the exact
law-of-total-variance identity is

  Var(O_hat) = (gamma^2 sum_i p_i mu_i^2 - <O>^2) / N
             + (gamma / N)^2 sum_i E[ n_i^2 (prod_f (mu_{i,f}^2 + sigma_{i,f}^2 / n_i) - prod_f mu_{i,f}^2) 1{n_i > 0} ]

with ``n_i ~ Binomial(N, p_i)``. For two fragments this reduces to the closed form of the
manuscript's pooled-variance equation. Under noise, fragment expectations are the exact noisy
values and ``RMSE^2 = Var + (<O>_noisy - <O>_ideal)^2``.

Exact fragment expectations are computed with Aer density-matrix simulation after converting
every non-final mid-circuit measurement into a noiseless CNOT onto a fresh ancilla (deferred
measurement), which is statistically identical because QPD measurement outcomes are only used
classically through their parity.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from math import sqrt
from typing import Any, Sequence

import numpy as np
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister, transpile
from qiskit.circuit.library import UnitaryGate
from qiskit.quantum_info import PauliList, Statevector
from qiskit_addon_cutting import cut_gates, generate_cutting_experiments, partition_problem, reconstruct_expectation_values
from qiskit_addon_cutting.cutting_reconstruction import _process_outcome
from qiskit.circuit import CircuitInstruction
from qiskit.primitives import PrimitiveResult
from qiskit_addon_cutting.qpd import QPDBasis, TwoQubitQPDGate, WeightType
from qiskit_addon_cutting.utils.observable_grouping import ObservableCollection
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, depolarizing_error
from qiskit_aer.primitives import SamplerV2
from scipy.stats import binom

FRAGMENT_BASIS = ["rz", "sx", "x", "cx", "measure"]
_CX_MATRIX = np.array([[1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0], [0, 1, 0, 0]], dtype=complex)


def depolarizing_noise_model(p1: float = 1e-3, p2: float = 1e-2) -> NoiseModel:
    """Every single-qubit gate (rz, sx, x) gets p1, every CX gets p2 depolarizing error. No readout error."""
    model = NoiseModel(basis_gates=["rz", "sx", "x", "cx"])
    model.add_all_qubit_quantum_error(depolarizing_error(p1, 1), ["rz", "sx", "x"])
    model.add_all_qubit_quantum_error(depolarizing_error(p2, 2), ["cx"])
    return model


def crossing_two_qubit_instructions(circuit: QuantumCircuit, partition: Sequence[int]) -> list[int]:
    out = []
    for idx, inst in enumerate(circuit.data):
        if len(inst.qubits) > 2:
            raise ValueError(f"instruction {idx} ({inst.operation.name}) has arity > 2; lower it first")
        if len(inst.qubits) == 2:
            u, v = (circuit.find_bit(q).index for q in inst.qubits)
            if partition[u] != partition[v]:
                out.append(idx)
    return out


def _pruned_basis(basis: QPDBasis, tol: float) -> QPDBasis:
    keep = [k for k, c in enumerate(basis.coeffs) if abs(c) > tol]
    return QPDBasis([basis.maps[k] for k in keep], [basis.coeffs[k] for k in keep])


def cut_crossing_gates(
    circuit: QuantumCircuit, partition: Sequence[int], *, prune_tol: float = 1e-12
) -> tuple[QuantumCircuit, list[QPDBasis], list[int]]:
    """``cut_gates`` on every crossing 2q instruction, dropping zero-weight QPD terms.

    Qiskit's generic KAK basis for an arbitrary 2q unitary always lists 58 terms even when most
    coefficients vanish (e.g. a consolidated controlled-phase block has only 6 nonzero ones);
    removing exactly-zero terms changes neither the estimator nor gamma.
    """
    idx = crossing_two_qubit_instructions(circuit, partition)
    cut, bases = cut_gates(circuit, idx)
    pruned = []
    for gate_id, basis in zip(idx, bases):
        new = _pruned_basis(basis, prune_tol)
        inst = cut.data[gate_id]
        cut.data[gate_id] = CircuitInstruction(TwoQubitQPDGate(new, label=inst.operation.label), qubits=inst.qubits)
        pruned.append(new)
    return cut, pruned, idx


def qpd_term_count(circuit: QuantumCircuit, partition: Sequence[int]) -> tuple[int, float]:
    """Number of (nonzero) QPD terms and Gamma = gamma^2 for cutting every crossing 2q instruction."""
    _, bases, _ = cut_crossing_gates(circuit, partition)
    terms = 1
    gamma = 1.0
    for basis in bases:
        terms *= len(basis.coeffs)
        gamma *= float(np.sum(np.abs(basis.coeffs)))
    return terms, gamma**2


@dataclass
class CutPlanTerms:
    """All QPD terms of a gate-cut plan for ONE observable, with exact per-fragment expectations."""

    partition: tuple[int, ...]
    observable: str
    labels: tuple[Any, ...]
    coefficients: np.ndarray  # a_i, shape (M,)
    experiments: dict[Any, list[QuantumCircuit]]  # transpiled fragment experiments, M per label
    subobservables: dict[Any, PauliList]
    reference: float  # ideal uncut <O>
    mu_ideal: np.ndarray | None = None  # (M, F)
    mu_noisy: np.ndarray | None = None  # (M, F)
    num_cut_instructions: int = 0
    extra: dict[str, Any] = field(default_factory=dict)

    @property
    def gamma(self) -> float:
        return float(np.sum(np.abs(self.coefficients)))

    @property
    def Gamma(self) -> float:  # noqa: N802 - manuscript notation
        return self.gamma**2

    @property
    def num_terms(self) -> int:
        return int(self.coefficients.size)


def build_cut_plan_terms(
    circuit: QuantumCircuit,
    partition: Sequence[int],
    observable: str,
) -> CutPlanTerms:
    """Cut every crossing 2q instruction, partition into fragments, and enumerate all QPD terms."""
    paulis = PauliList([observable])
    if paulis.num_qubits != circuit.num_qubits:
        raise ValueError("observable width must equal circuit width")
    cut_circuit, _, cut_idx = cut_crossing_gates(circuit, partition)
    problem = partition_problem(cut_circuit, list(partition), paulis)
    experiments, coefficients = generate_cutting_experiments(problem.subcircuits, problem.subobservables, np.inf)
    coeffs = np.array([float(c[0]) for c in coefficients], dtype=float)
    if any(c[1] != WeightType.EXACT for c in coefficients):
        raise RuntimeError("expected exact enumeration of all QPD terms")
    labels = tuple(sorted(experiments, key=str))
    compiled = {
        label: transpile(experiments[label], basis_gates=FRAGMENT_BASIS, optimization_level=0)
        for label in labels
    }
    for label in labels:
        if len(compiled[label]) != coeffs.size:
            raise RuntimeError("one commuting observable group per fragment expected (single observable)")
    reference = float(Statevector(circuit).expectation_value(paulis[0]).real)
    return CutPlanTerms(
        partition=tuple(int(x) for x in partition),
        observable=observable,
        labels=labels,
        coefficients=coeffs,
        experiments=compiled,
        subobservables=dict(problem.subobservables),
        reference=reference,
        num_cut_instructions=len(cut_idx),
    )


def _deferred_measurement_circuit(circuit: QuantumCircuit) -> tuple[QuantumCircuit, list[int | None]]:
    """Replace mid-circuit measurements by noiseless CNOTs onto fresh ancillas.

    Returns the measurement-free circuit and, for every classical bit, the qubit whose final
    computational-basis value equals that bit (``None`` for never-measured bits, which stay 0).
    """
    last_touch: dict[int, int] = {}
    for idx, inst in enumerate(circuit.data):
        for q in inst.qubits:
            last_touch[circuit.find_bit(q).index] = idx
    num_anc = sum(
        1
        for idx, inst in enumerate(circuit.data)
        if inst.operation.name == "measure" and last_touch[circuit.find_bit(inst.qubits[0]).index] != idx
    )
    qreg = QuantumRegister(circuit.num_qubits, "q")
    areg = QuantumRegister(num_anc, "anc") if num_anc else None
    out = QuantumCircuit(qreg, *( [areg] if areg is not None else [] ))
    clbit_source: list[int | None] = [None] * circuit.num_clbits
    next_anc = 0
    noiseless_cx = UnitaryGate(_CX_MATRIX, label="defer_cx")
    for idx, inst in enumerate(circuit.data):
        name = inst.operation.name
        wires = [circuit.find_bit(q).index for q in inst.qubits]
        if name == "barrier":
            continue
        if name == "measure":
            q = wires[0]
            c = circuit.find_bit(inst.clbits[0]).index
            if clbit_source[c] is not None:
                raise ValueError("classical bit measured twice")
            if last_touch[q] == idx:
                clbit_source[c] = q
            else:
                anc = circuit.num_qubits + next_anc
                next_anc += 1
                # UnitaryGate(CX) on (control=q, target=anc); Qiskit little-endian => wires [q, anc]
                out.append(noiseless_cx, [q, anc])
                clbit_source[c] = anc
            continue
        if inst.clbits or getattr(inst.operation, "condition", None) is not None:
            raise ValueError(f"unsupported classical operation '{name}'")
        out.append(inst.operation, wires)
    return out, clbit_source


def exact_fragment_expectations(
    terms: CutPlanTerms,
    *,
    noise_model: NoiseModel | None = None,
) -> np.ndarray:
    """Exact ``mu_{i,f}`` (shape ``(M, F)``) for every QPD term and fragment, ideal or noisy."""
    sim = AerSimulator(method="density_matrix", noise_model=noise_model)
    mu = np.zeros((terms.num_terms, len(terms.labels)), dtype=float)
    for f, label in enumerate(terms.labels):
        groups = ObservableCollection(terms.subobservables[label]).groups
        if len(groups) != 1:
            raise RuntimeError("single commuting group expected")
        cog = groups[0]
        batch = []
        sources_all = []
        for circ in terms.experiments[label]:
            deferred, sources = _deferred_measurement_circuit(circ)
            measured = [s for s in sources if s is not None]
            deferred.save_probabilities(measured, label="probs")
            batch.append(deferred)
            sources_all.append(sources)
        result = sim.run(batch).result()
        for i, sources in enumerate(sources_all):
            probs = np.asarray(result.data(i)["probs"], dtype=float)
            measured_bits = [c for c, s in enumerate(sources) if s is not None]
            value = 0.0
            for idx in np.flatnonzero(probs > 1e-15):
                outcome = 0
                for j, c in enumerate(measured_bits):
                    if (int(idx) >> j) & 1:
                        outcome |= 1 << c
                value += probs[idx] * float(_process_outcome(cog, outcome)[0])
            mu[i, f] = value
    return mu


def expectation_from_mu(coefficients: np.ndarray, mu: np.ndarray) -> float:
    return float(np.dot(coefficients, np.prod(mu, axis=1)))


def predicted_mc_variance(coefficients: np.ndarray, mu: np.ndarray, n_mc: int) -> float:
    """Exact variance of the pooled multinomial QPD Monte Carlo estimator (any number of fragments)."""
    abs_a = np.abs(coefficients)
    gamma = float(abs_a.sum())
    p = abs_a / gamma
    mu_prod = np.prod(mu, axis=1)
    mean = float(np.dot(coefficients, mu_prod))
    between = (gamma**2 * float(np.dot(p, mu_prod**2)) - mean**2) / n_mc
    n = np.arange(1, n_mc + 1, dtype=float)
    within = 0.0
    sig2 = np.clip(1.0 - mu**2, 0.0, None)
    for i in range(coefficients.size):
        if p[i] == 0.0:
            continue
        pmf = binom.pmf(n, n_mc, p[i])
        prod_term = np.ones_like(n)
        for f in range(mu.shape[1]):
            prod_term = prod_term * (mu[i, f] ** 2 + sig2[i, f] / n)
        within += float(np.dot(pmf, n**2 * (prod_term - mu_prod[i] ** 2)))
    within *= (gamma / n_mc) ** 2
    return between + within


def predicted_mc_variance_two_fragment_closed_form(coefficients: np.ndarray, mu: np.ndarray, n_mc: int) -> float:
    """Closed form of the manuscript's pooled-variance equation (exactly two fragments)."""
    if mu.shape[1] != 2:
        raise ValueError("closed form requires exactly two fragments")
    abs_a = np.abs(coefficients)
    gamma = float(abs_a.sum())
    p = abs_a / gamma
    m1, m2 = mu[:, 0], mu[:, 1]
    mean = float(np.dot(coefficients, m1 * m2))
    big = gamma**2
    term1 = (big * float(np.dot(p, (m1 * m2) ** 2)) - mean**2) / n_mc
    term2 = big / n_mc * float(np.dot(p, m1**2 * (1 - m2**2) + m2**2 * (1 - m1**2)))
    term3 = big / n_mc**2 * float(np.sum((1 - (1 - p) ** n_mc) * (1 - m1**2) * (1 - m2**2)))
    return term1 + term2 + term3


@dataclass(frozen=True)
class RMSEPrediction:
    mean: float
    variance: float
    bias: float
    rmse: float


def predict_rmse(terms: CutPlanTerms, n_mc: int, *, noisy: bool) -> RMSEPrediction:
    mu = terms.mu_noisy if noisy else terms.mu_ideal
    if mu is None:
        raise ValueError("fragment expectations not computed")
    mean = expectation_from_mu(terms.coefficients, mu)
    var = predicted_mc_variance(terms.coefficients, mu, n_mc)
    bias = mean - terms.reference
    return RMSEPrediction(mean=mean, variance=var, bias=bias, rmse=sqrt(max(var, 0.0) + bias**2))


# Root entropy of the independent random streams behind the Supplementary finite-shot tables.
TABLE_SEED_ENTROPY = 20_261_222


def run_pubs_independent(
    pubs: Sequence[tuple], seed_seq: np.random.SeedSequence, *, noise_model: NoiseModel | None = None
) -> PrimitiveResult:
    """Run every pub as its own Aer sampler job, seeded by its own word of ``seed_seq``.

    One ``SamplerV2(seed).run(pubs)`` call would share random numbers across the pubs.
    """
    options = {"backend_options": {"noise_model": noise_model}} if noise_model is not None else None
    seeds = seed_seq.generate_state(len(pubs), dtype=np.uint32) % np.uint32(2**31 - 1)
    return PrimitiveResult(
        [SamplerV2(seed=int(s), options=options).run([pub]).result()[0] for pub, s in zip(pubs, seeds)],
        metadata={},
    )


def run_mc_trials(
    terms: CutPlanTerms,
    *,
    n_mc: int,
    seeds: Sequence[int] | None = None,
    noise_model: NoiseModel | None = None,
    multinomial_seed_offset: int = 10_000,
    independent_pub_seeds: bool = True,
    trial_seed_sequences: Sequence[np.random.SeedSequence] | None = None,
) -> np.ndarray:
    """Observed estimator values of the pooled multinomial QPD Monte Carlo protocol, one per trial.

    Trials are given either as integer ``seeds`` (legacy scheme: multinomial rng
    ``multinomial_seed_offset + seed`` and Aer seeds from ``SeedSequence([seed, f, 0x51ED])``) or as
    ``trial_seed_sequences``. In the second scheme each trial's SeedSequence is spawned into one child
    for the multinomial draw and one child per fragment; every Aer job of that fragment gets its own
    word of the child's state. Spawning a fresh SeedSequence per (point, trial) makes all points
    statistically independent, which integer seeds reused across points do not.

    ``independent_pub_seeds=True`` (default) runs every fragment subexperiment as its own Aer job
    with an independently drawn seed. Batching all pubs of a trial into one ``SamplerV2.run`` with a
    single seed (``False``; the protocol of the original finite-shot audit) makes Aer derive the
    per-circuit/per-shot random streams from overlapping seeds, i.e. common random numbers across
    subexperiments. Those cross-term correlations are not part of the independent-shot model and,
    for signed QPD sums, shrink the observed variance (about 0.55x on the 4-qubit CCP test case).
    """
    abs_a = np.abs(terms.coefficients)
    gamma = float(abs_a.sum())
    probs = abs_a / gamma
    sign = np.sign(terms.coefficients)
    options = {"backend_options": {"noise_model": noise_model}} if noise_model is not None else None
    if (seeds is None) == (trial_seed_sequences is None):
        raise ValueError("give exactly one of seeds or trial_seed_sequences")
    trials = list(trial_seed_sequences) if trial_seed_sequences is not None else [int(s) for s in seeds]
    estimates = []
    for seed in trials:
        if isinstance(seed, np.random.SeedSequence):
            children = seed.spawn(1 + len(terms.labels))
            rng = np.random.default_rng(children[0])
        else:
            children = None
            rng = np.random.default_rng(multinomial_seed_offset + int(seed))
        counts = rng.multinomial(n_mc, probs)
        active = np.flatnonzero(counts > 0)
        sampled_coeffs = [(float(sign[t] * gamma * counts[t] / n_mc), WeightType.EXACT) for t in active]
        results = {}
        for f, label in enumerate(terms.labels):
            pubs = [(terms.experiments[label][int(t)], None, int(counts[t])) for t in active]
            if independent_pub_seeds:
                seed_seq = children[1 + f] if children is not None else np.random.SeedSequence([int(seed), f, 0x51ED])
                pub_seeds = seed_seq.generate_state(len(pubs), dtype=np.uint32) % np.uint32(2**31 - 1)
                pub_results = [
                    SamplerV2(seed=int(s), options=options).run([pub]).result()[0]
                    for pub, s in zip(pubs, pub_seeds)
                ]
                results[label] = PrimitiveResult(pub_results, metadata={})
            else:
                results[label] = SamplerV2(seed=int(seed), options=options).run(pubs).result()
        value = reconstruct_expectation_values(results, sampled_coeffs, terms.subobservables)[0]
        estimates.append(float(value))
    return np.asarray(estimates, dtype=float)


def bootstrap_rmse_ci(
    errors: np.ndarray, *, resamples: int = 10_000, seed: int = 2026, level: float = 0.95
) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, errors.size, (resamples, errors.size))
    samples = np.sqrt(np.mean(errors[idx] ** 2, axis=1))
    lo, hi = np.quantile(samples, [(1 - level) / 2, 1 - (1 - level) / 2])
    return float(lo), float(hi)


def paired_bootstrap_ratio_ci(
    errors_num: np.ndarray,
    errors_den: np.ndarray,
    *,
    resamples: int = 10_000,
    seed: int = 2026,
    level: float = 0.95,
) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, errors_num.size, (resamples, errors_num.size))
    ratios = np.sqrt(np.mean(errors_num[idx] ** 2, axis=1) / np.mean(errors_den[idx] ** 2, axis=1))
    lo, hi = np.quantile(ratios, [(1 - level) / 2, 1 - (1 - level) / 2])
    return float(lo), float(hi)


__all__ = [
    "CutPlanTerms",
    "RMSEPrediction",
    "bootstrap_rmse_ci",
    "build_cut_plan_terms",
    "crossing_two_qubit_instructions",
    "cut_crossing_gates",
    "depolarizing_noise_model",
    "exact_fragment_expectations",
    "expectation_from_mu",
    "paired_bootstrap_ratio_ci",
    "predict_rmse",
    "predicted_mc_variance",
    "predicted_mc_variance_two_fragment_closed_form",
    "qpd_term_count",
    "run_mc_trials",
]
