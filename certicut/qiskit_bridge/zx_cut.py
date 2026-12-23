"""Finite-shot execution of two ancilla-free direct cuts.

1. The parity cut of any multi-controlled phase split m | n (``parity_cut_terms``; cost formula in
   ``certicut.costs.multi_qubit.parity_cut_gamma``). With R = I - 2|1..1><1..1| the local
   multi-controlled Z of a side, MCP(alpha) is, up to local phases, exp(i alpha/4 R_A x R_B). That
   rotation needs the signed maps rho -> {R, rho}/2, obtained by expanding R in Z strings and
   measuring each string's parity nondestructively (CX ladder, measure, undo).
2. The ZX cut of CCZ by Ufrecht et al. (2023), Eq. (28):

The channel of CCZ, cut between a qubit pair (a, b) and a single qubit c, is a signed sum of 16
products of local operations with 1-norm 4.5 (Gamma = 20.25):

  1/2 CS x S  +  1/2 CS^dag x S^dag
  + 1/2 sum_j (-1)^j [ P_ab x Z^j  +  CZ^j_ab x P_c ]
  + 1/4 sum_j (-1)^j [ CZ_ab x Z^j  -  2 Z~_ab x Z^j ],      Z~ = (ZZ + ZI + IZ - II) / 4.

``P`` measures every qubit of its side in the computational basis and weights the run by -1 when
all outcomes are 1, and +1 otherwise. For the pair this is an AND of two outcomes, not a parity, so
Qiskit's cutting reconstruction cannot post-process it; the estimator here does. Every weight is
+-1, so the pooled-variance prediction of ``finite_shot_prediction`` applies unchanged.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from typing import Sequence

import numpy as np
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister, transpile
from qiskit.circuit.library import CCZGate, MCPhaseGate
from qiskit.quantum_info import Operator, PauliList, Statevector
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel
from qiskit_aer.primitives import SamplerV2

from certicut.qiskit_bridge.finite_shot_prediction import (
    FRAGMENT_BASIS,
    CutPlanTerms,
    _deferred_measurement_circuit,
)

LABELS = ("a", "b")  # side a holds at least as many of the gate's qubits as side b


@dataclass(frozen=True)
class ZXTerm:
    """One product term: ``a_op`` acts on the gate qubits of side a, ``b_op`` on those of side b.

    An operation is a name (Eq. 28 terms) or, for the parity cut, ``("phase", angle)`` or
    ``("parity", subset, angle)``: a local multi-controlled phase, preceded for ``parity`` by a
    nondestructive measurement of the Z string on ``subset``.
    """

    coefficient: float
    a_op: str | tuple
    b_op: str | tuple


def parity_cut_terms(alpha: float, m: int, n: int) -> tuple[ZXTerm, ...]:
    """Terms of the parity cut of MCP(alpha) with m qubits on side a and n on side b."""
    theta = alpha / 4.0
    cos_sin = np.cos(theta) * np.sin(theta)
    corr = alpha / 2.0  # local correction exp(-i theta R) = MCP(alpha / 2), up to phase
    rot_plus, rot_minus, reflect = ("phase", corr - np.pi / 2), ("phase", corr + np.pi / 2), ("phase", corr + np.pi)

    def signed_reflection(size: int) -> list[tuple[float, tuple]]:
        """{R, rho}/2 = sum of weighted parity maps, from R = I - 2^(1-size) sum_S (-1)^|S| Z_S."""
        scale = 2.0 ** (1 - size)
        out = [(1.0 - scale, ("phase", corr))]
        for r in range(1, size + 1):
            out += [(scale * (-1.0) ** (r + 1), ("parity", subset, corr)) for subset in combinations(range(size), r)]
        return out

    terms = [
        ZXTerm(float(np.cos(theta) ** 2), ("phase", corr), ("phase", corr)),
        ZXTerm(float(np.sin(theta) ** 2), reflect, reflect),
    ]
    for d, op in signed_reflection(m):
        terms += [ZXTerm(float(cos_sin * d), op, rot_plus), ZXTerm(float(-cos_sin * d), op, rot_minus)]
    for d, op in signed_reflection(n):
        terms += [ZXTerm(float(cos_sin * d), rot_plus, op), ZXTerm(float(-cos_sin * d), rot_minus, op)]
    return tuple(t for t in terms if abs(t.coefficient) > 1e-15)


def ufrecht_ccz_terms() -> tuple[ZXTerm, ...]:
    """The 16 terms of Eq. (28) with Z~ of Eq. (29) written out."""
    terms = [ZXTerm(0.5, "cs", "s"), ZXTerm(0.5, "csdg", "sdg")]
    for j, sign in ((0, 1.0), (1, -1.0)):
        z_c = "z" if j else "i"
        terms.append(ZXTerm(0.5 * sign, "measure", z_c))
        terms.append(ZXTerm(0.5 * sign, "cz" if j else "ii", "measure"))
        terms.append(ZXTerm(0.25 * sign, "cz", z_c))
        for pair_op, weight in (("zz", 1.0), ("zi", 1.0), ("iz", 1.0), ("ii", -1.0)):
            terms.append(ZXTerm(-0.5 * sign * 0.25 * weight, pair_op, z_c))
    return tuple(terms)


def _apply_phase(qc: QuantumCircuit, angle: float, wires: Sequence[int]) -> None:
    if len(wires) == 1:
        qc.p(angle, wires[0])
    elif len(wires) == 2:
        qc.cp(angle, *wires)
    else:
        qc.append(MCPhaseGate(angle, len(wires) - 1), list(wires))


def _apply_term_op(qc: QuantumCircuit, op, wires: Sequence[int], creg: ClassicalRegister, offset: int) -> None:
    if isinstance(op, tuple) and op[0] == "phase":
        _apply_phase(qc, op[1], wires)
    elif isinstance(op, tuple):  # nondestructive parity measurement, then the local phase
        chosen = [wires[k] for k in op[1]]
        for q in chosen[:-1]:
            qc.cx(q, chosen[-1])
        qc.measure(chosen[-1], creg[offset])
        for q in reversed(chosen[:-1]):
            qc.cx(q, chosen[-1])
        _apply_phase(qc, op[2], wires)
    elif op == "measure":
        for k, q in enumerate(wires):
            qc.measure(q, creg[offset + k])
    elif op == "cs":
        qc.cp(np.pi / 2, *wires)
    elif op == "csdg":
        qc.cp(-np.pi / 2, *wires)
    elif op == "cz":
        qc.cz(*wires)
    elif op in ("s", "sdg", "z"):
        getattr(qc, op)(wires[0])
    else:  # Pauli string over the side's qubits, e.g. "zi"
        for letter, q in zip(op, wires):
            if letter == "z":
                qc.z(q)


def _all_ones_phase(operation) -> float | None:
    """alpha if the operation is diag(1, ..., 1, e^{i alpha}), else None."""
    matrix = Operator(operation).data
    diagonal = np.diag(matrix)
    if not np.allclose(matrix, np.diag(diagonal), atol=1e-10) or not np.allclose(diagonal[:-1], 1.0, atol=1e-10):
        return None
    return float(np.angle(diagonal[-1]))


def _split_circuit(circuit: QuantumCircuit, partition: Sequence[int], decomposition: str):
    """Find the one crossing gate and assign every other instruction to a side."""
    side_of = [int(x) for x in partition]
    if len(set(side_of)) > 2:
        raise ValueError("the partition must have exactly two fragments")
    wanted = "CCZ" if decomposition == "ufrecht" else "phase gate"
    crossing = []
    for idx, inst in enumerate(circuit.data):
        wires = [circuit.find_bit(q).index for q in inst.qubits]
        if len({side_of[w] for w in wires}) == 1:
            continue
        name = inst.operation.name
        if decomposition == "ufrecht":
            if len(wires) != 3:
                raise ValueError(f"instruction {idx} ({name}) crosses the partition and is not a CCZ")
            if not Operator(inst.operation).equiv(Operator(CCZGate())):
                raise ValueError(f"instruction {idx} ({name}) is not a CCZ")
            alpha = float(np.pi)
        else:
            alpha = _all_ones_phase(inst.operation)
            if alpha is None:
                raise ValueError(f"instruction {idx} ({name}) crosses the partition and is not a phase gate")
        crossing.append((idx, wires, alpha))
    if len(crossing) != 1:
        raise ValueError(f"need exactly one crossing {wanted}, found {len(crossing)}")
    gate_index, gate_qubits, alpha = crossing[0]
    on_zero = [w for w in gate_qubits if side_of[w] == side_of[gate_qubits[0]]]
    on_one = [w for w in gate_qubits if side_of[w] != side_of[gate_qubits[0]]]
    wires_a, wires_b = (on_zero, on_one) if len(on_zero) >= len(on_one) else (on_one, on_zero)
    fragments = {
        label: [q for q, s in enumerate(side_of) if s == side_of[wires[0]]]
        for label, wires in (("a", wires_a), ("b", wires_b))
    }
    return gate_index, alpha, {"a": wires_a, "b": wires_b}, fragments


def build_zx_plan_terms(
    circuit: QuantumCircuit, partition: Sequence[int], observable: str, *, decomposition: str = "ufrecht"
) -> CutPlanTerms:
    """Fragment circuits of all terms for a circuit with one crossing gate.

    ``decomposition="ufrecht"`` needs that gate to be a CCZ; ``"parity"`` takes any phase gate on
    the all-ones state.
    """
    if decomposition not in ("ufrecht", "parity"):
        raise ValueError(f"unknown decomposition '{decomposition}'")
    paulis = PauliList([observable])
    if paulis.num_qubits != circuit.num_qubits:
        raise ValueError("observable width must equal circuit width")
    gate_index, alpha, gate_wires, fragments = _split_circuit(circuit, partition, decomposition)
    if decomposition == "ufrecht":
        terms = ufrecht_ccz_terms()
    else:
        terms = parity_cut_terms(alpha, len(gate_wires["a"]), len(gate_wires["b"]))
    experiments: dict[str, list[QuantumCircuit]] = {}
    subobservables: dict[str, PauliList] = {}
    weights: dict[str, list[tuple[int, int]]] = {}
    for label in LABELS:
        wires = fragments[label]
        local = {q: i for i, q in enumerate(wires)}
        letters = [observable[circuit.num_qubits - 1 - q] for q in wires]  # Pauli strings are little-endian
        subobservables[label] = PauliList(["".join(reversed(letters))])
        support = sum(1 << i for i, letter in enumerate(letters) if letter != "I")
        experiments[label], weights[label] = [], []
        for term in terms:
            op = term.a_op if label == "a" else term.b_op
            targets = [local[q] for q in gate_wires[label]]
            parity = isinstance(op, tuple) and op[0] == "parity"
            all_ones = op == "measure"
            num_qpd = 1 if parity else (len(targets) if all_ones else 0)
            creg = ClassicalRegister(len(wires) + num_qpd, "c")
            qc = QuantumCircuit(QuantumRegister(len(wires), "q"), creg)
            for idx, inst in enumerate(circuit.data):
                if idx == gate_index:
                    _apply_term_op(qc, op, targets, creg, len(wires))
                    continue
                qargs = [circuit.find_bit(q).index for q in inst.qubits]
                if qargs[0] in local:
                    qc.append(inst.operation, [local[q] for q in qargs])
            for i, letter in enumerate(letters):
                if letter == "Y":
                    qc.sdg(i)
                if letter in "XY":
                    qc.h(i)
                qc.measure(i, creg[i])
            experiments[label].append(transpile(qc, basis_gates=FRAGMENT_BASIS, optimization_level=0))
            qpd_bits = ((1 << num_qpd) - 1) << len(wires)
            # a parity outcome multiplies the shot by -1; the all-ones measurement does so only if all are 1
            weights[label].append((support | qpd_bits, 0) if parity else (support, qpd_bits if all_ones else 0))
    return CutPlanTerms(
        partition=tuple(int(x) for x in partition),
        observable=observable,
        labels=LABELS,
        coefficients=np.array([t.coefficient for t in terms]),
        experiments=experiments,
        subobservables=subobservables,
        reference=float(Statevector(circuit).expectation_value(paulis[0]).real),
        num_cut_instructions=1,
        extra={"weights": weights},
    )


def _shot_weight(outcome: int, support: int, measure_mask: int) -> int:
    """+-1 value of one shot: observable parity, times -1 if the P measurement returned all ones."""
    value = -1 if bin(outcome & support).count("1") & 1 else 1
    if measure_mask and outcome & measure_mask == measure_mask:
        value = -value
    return value


def exact_zx_expectations(terms: CutPlanTerms, *, noise_model: NoiseModel | None = None) -> np.ndarray:
    """Exact ``mu_{i,f}`` (shape ``(M, 2)``), ideal or noisy (density matrix, deferred measurement)."""
    sim = AerSimulator(method="density_matrix", noise_model=noise_model)
    mu = np.zeros((terms.num_terms, len(terms.labels)))
    for f, label in enumerate(terms.labels):
        batch = []
        for circ in terms.experiments[label]:
            deferred, sources = _deferred_measurement_circuit(circ)
            deferred.save_probabilities(sources, label="probs")  # every bit is measured, in bit order
            batch.append(deferred)
        result = sim.run(batch).result()
        for i, (support, mask) in enumerate(terms.extra["weights"][label]):
            probs = np.asarray(result.data(i)["probs"], dtype=float)
            mu[i, f] = sum(probs[k] * _shot_weight(int(k), support, mask) for k in np.flatnonzero(probs > 1e-15))
    return mu


def run_zx_mc_trials(
    terms: CutPlanTerms,
    *,
    n_mc: int,
    trial_seed_sequences: Sequence[np.random.SeedSequence],
    noise_model: NoiseModel | None = None,
) -> np.ndarray:
    """Pooled multinomial QPD Monte Carlo, one estimate per trial (same protocol as ``run_mc_trials``).

    Each trial spawns one stream for the multinomial draw and one per fragment; every fragment
    circuit is its own Aer job with its own seed.
    """
    gamma = terms.gamma
    probs = np.abs(terms.coefficients) / gamma
    sign = np.sign(terms.coefficients)
    options = {"backend_options": {"noise_model": noise_model}} if noise_model is not None else None
    estimates = []
    for seed in trial_seed_sequences:
        children = seed.spawn(1 + len(terms.labels))
        counts = np.random.default_rng(children[0]).multinomial(n_mc, probs)
        active = np.flatnonzero(counts > 0)
        product = sign[active] * gamma * counts[active] / n_mc
        for f, label in enumerate(terms.labels):
            words = children[1 + f].generate_state(len(active), dtype=np.uint32) % np.uint32(2**31 - 1)
            means = np.empty(len(active))
            for k, (t, word) in enumerate(zip(active, words)):
                sampler = SamplerV2(seed=int(word), options=options)
                data = sampler.run([(terms.experiments[label][t], None, int(counts[t]))]).result()[0].data
                support, mask = terms.extra["weights"][label][t]
                tally = data.c.get_int_counts()
                means[k] = sum(n * _shot_weight(o, support, mask) for o, n in tally.items()) / counts[t]
            product = product * means
        estimates.append(float(product.sum()))
    return np.asarray(estimates)


__all__ = [
    "ZXTerm",
    "build_zx_plan_terms",
    "exact_zx_expectations",
    "parity_cut_terms",
    "run_zx_mc_trials",
    "ufrecht_ccz_terms",
]
