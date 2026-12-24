"""Finite-shot execution of two ancilla-free direct cuts.

1. The chain cut of any multi-controlled phase split m | n (``chain_cut_terms``; 1-norm in
   ``certicut.costs.chain_cut.chain_cut_gamma``). With R = I - 2|1..1><1..1| the local
   multi-controlled Z of a side, MCP(alpha) is, up to local phases, exp(i alpha/4 R_A x R_B). That
   rotation needs the signed maps rho -> {R, rho}/2. Each is built from
   * a chain of conditional measurements (measure qubit 1; while the outcome is 1, measure the
     next qubit), weighted -1 when every outcome is 1, conjugated by V = U + 1 with U drawn from a
     unitary 2-design on the states other than |1..1>, and
   * random local unitaries that correct what the chain misses (none when the side has one qubit).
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

Every circuit is simulated exactly by Aer's density-matrix method, and shots are drawn from the
exact outcome distribution. A term with a random unitary averages over all its choices, which is
the distribution of one shot with a fresh random choice. The chain's conditional measurements are
written in deferred form: noiseless gates copy the AND of the first j qubits into record qubits.
With ``dynamic=True`` they are real mid-circuit measurements inside nested ``if_test`` blocks and use
no extra qubit; ``run_dynamic_trials`` samples those circuits shot by shot.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from typing import Sequence

import numpy as np
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister, transpile
from qiskit.circuit.library import CCZGate, MCPhaseGate, UnitaryGate
from qiskit.quantum_info import Operator, PauliList, Statevector
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel

from certicut.costs.chain_cut import chain_correction, rotation_measure
from certicut.qiskit_bridge.finite_shot_prediction import (
    FRAGMENT_BASIS,
    CutPlanTerms,
    _deferred_measurement_circuit,
)

LABELS = ("a", "b")  # side a holds at least as many of the gate's qubits as side b


@dataclass(frozen=True)
class ZXTerm:
    """One product term: ``a_op`` acts on the gate qubits of side a, ``b_op`` on those of side b.

    An operation is a name (Eq. 28 terms) or, for the chain cut, ``("phase", angle)``,
    ``("chain", angle)`` or ``("weyl", angle)``: a local multi-controlled phase, preceded for
    ``chain`` by the twirled measurement chain and for ``weyl`` by a random correction unitary.
    """

    coefficient: float
    a_op: str | tuple
    b_op: str | tuple


def chain_cut_terms(alpha: float, m: int, n: int) -> tuple[ZXTerm, ...]:
    """Terms of the chain cut of MCP(alpha) with m qubits on side a and n on side b."""
    s = float(np.sin(alpha / 2.0))
    corr = alpha / 2.0  # local correction exp(-i alpha/4 R) = MCP(alpha / 2), up to phase

    def rotation(phi: float) -> tuple:  # Ad exp(i phi R / 2) after the correction
        return ("phase", corr - phi)

    terms = []
    # C(rho) = i[R, rho] is the difference of the rotations by +pi/2 and -pi/2
    for sign, phi in ((1.0, np.pi / 2), (-1.0, -np.pi / 2)):
        half = sign * s / 2.0
        terms.append(ZXTerm(half, ("chain", corr), rotation(phi)))
        terms.append(ZXTerm(half, rotation(phi), ("chain", corr)))
        terms.append(ZXTerm(-half * chain_correction(m), ("weyl", corr), rotation(phi)))
        terms.append(ZXTerm(-half * chain_correction(n), rotation(phi), ("weyl", corr)))
    terms += [ZXTerm(w, rotation(phi), rotation(psi)) for w, phi, psi in rotation_measure(float(alpha), m, n)]
    return tuple(t for t in terms if abs(t.coefficient) > 1e-12)


def _weyl_operators(r: int) -> list[np.ndarray]:
    """X^a Z^b on a qudit of dimension r; the identity comes first."""
    omega = np.exp(2j * np.pi / r)
    shift, clock = np.roll(np.eye(r), 1, axis=0), np.diag(omega ** np.arange(r))
    return [np.linalg.matrix_power(shift, a) @ np.linalg.matrix_power(clock, b) for a in range(r) for b in range(r)]


@lru_cache(maxsize=None)
def qudit_two_design(r: int) -> tuple[np.ndarray, ...]:
    """Unitary 2-design on a qudit of prime dimension r with r^2 (r^2 - 1) elements (72 for r = 3).

    Weyl operators times Clifford unitaries whose action on the non-identity Weyl operators is
    regular (Gross, Audenaert and Eisert 2007). Such a subgroup exists for r = 3 and r = 7.
    """
    if r == 1:
        return (np.eye(1, dtype=complex),)
    if r not in (3, 7):
        raise NotImplementedError("finite-shot circuits support at most three gate qubits per side")
    heis = _weyl_operators(r)
    omega = np.exp(2j * np.pi / r)
    fourier = np.array([[omega ** (j * k) for k in range(r)] for j in range(r)]) / np.sqrt(r)
    shear = np.diag([omega ** ((k * (k - 1) // 2) % r) for k in range(r)])

    def action(unitary: np.ndarray) -> tuple[int, int, int, int]:
        """Matrix over Z_r taking (a, b) of a Weyl operator to that of its conjugate."""
        columns = []
        for op in (heis[r], heis[1]):  # X and Z
            image = unitary @ op @ unitary.conj().T
            columns.append(divmod(int(np.argmax([abs(np.trace(h.conj().T @ image)) for h in heis])), r))
        (a, c), (b, d) = columns
        return (a, b, c, d)

    def times(g: tuple, h: tuple) -> tuple:
        a, b, c, d = g
        e, f, x, y = h
        return ((a * e + b * x) % r, (a * f + b * y) % r, (c * e + d * x) % r, (c * f + d * y) % r)

    elements = {(1, 0, 0, 1): np.eye(r, dtype=complex)}
    frontier = list(elements.values())
    while frontier:
        grown = []
        for unitary in frontier:
            for generator in (fourier, shear):
                candidate = generator @ unitary
                key = action(candidate)
                if key not in elements:
                    elements[key] = candidate
                    grown.append(candidate)
        frontier = grown

    def closure(generators: tuple) -> set:
        group = {(1, 0, 0, 1)}
        stack = list(group)
        while stack and len(group) <= r * r - 1:
            current = stack.pop()
            for generator in generators:
                product = times(generator, current)
                if product not in group:
                    group.add(product)
                    stack.append(product)
        return group

    ordered = sorted(elements)
    for g in ordered:
        for h in ordered:
            group = closure((g, h))
            if len(group) == r * r - 1 and len({(a, c) for a, _, c, _ in group}) == r * r - 1:
                return tuple(w @ elements[key] for key in sorted(group) for w in heis)
    raise RuntimeError(f"no regular Clifford subgroup found for r = {r}")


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


def _embed(unitary: np.ndarray, all_ones: complex) -> np.ndarray:
    """``unitary`` on the states other than |1..1>, which gets the phase ``all_ones``."""
    r = unitary.shape[0]
    out = np.zeros((r + 1, r + 1), dtype=complex)
    out[:r, :r] = unitary
    out[r, r] = all_ones
    return out


@lru_cache(maxsize=None)
def _twirl_circuit(k: int, index: int, dagger: bool) -> QuantumCircuit:
    """Basis-gate circuit of V = U + 1 (or V^+) for element ``index`` of the 2-design."""
    v = _embed(qudit_two_design(2**k - 1)[index], 1.0)
    qc = QuantumCircuit(k)
    qc.unitary(v.conj().T if dagger else v, range(k))
    return transpile(qc, basis_gates=["rz", "sx", "x", "cx"], optimization_level=1, seed_transpiler=0)


def _record_gate(controls: int) -> UnitaryGate:
    """Noiseless multi-controlled X with ``controls`` controls; the last qubit is the target."""
    size = 2 ** (controls + 1)
    matrix = np.eye(size)
    low, high = 2**controls - 1, size - 1  # little-endian: controls all one, target 0 and 1
    matrix[[low, high]] = matrix[[high, low]]
    return UnitaryGate(matrix, label=f"record_{controls}")


def _variant_ops(op, k: int) -> list:
    """The equally likely circuits behind one term operation on a side with k gate qubits."""
    if isinstance(op, tuple) and op[0] == "chain":
        return [("chain", op[1], i) for i in range(len(qudit_two_design(2**k - 1)))]
    if isinstance(op, tuple) and op[0] == "weyl":
        unitaries = _weyl_operators(2**k - 1)[1:]
        return [("unitary", np.diag([1.0] * (2**k - 1) + [np.exp(1j * op[1])]) @ _embed(w, sign))
                for w in unitaries for sign in (1.0, -1.0)]
    return [op]


def _measure_chain(qc: QuantumCircuit, creg: ClassicalRegister, targets: Sequence[int], offset: int) -> None:
    """Measure targets[0]; while the outcome is 1, measure the next target. Unused bits stay 0."""
    qc.measure(targets[0], creg[offset])
    if len(targets) > 1:
        with qc.if_test((creg[offset], 1)):
            _measure_chain(qc, creg, targets[1:], offset + 1)


def _fragment_circuit(
    circuit: QuantumCircuit, gate_index: int, local: dict[int, int], targets: Sequence[int], op, letters: Sequence[str],
    dynamic: bool = False,
) -> tuple[QuantumCircuit, int]:
    """One fragment circuit with the term operation in place of the gate; also its sign-bit mask."""
    width, k = len(local), len(targets)
    chain = isinstance(op, tuple) and op[0] == "chain"
    deferred_chain = chain and not dynamic
    num_records = k if deferred_chain else 0
    num_signs = 1 if deferred_chain else (k if chain or op == "measure" else 0)
    register = QuantumRegister(width + num_records, "q")
    creg = ClassicalRegister(width + num_signs, "c")

    def fresh() -> QuantumCircuit:
        return QuantumCircuit(register, creg)

    def lower(part: QuantumCircuit) -> QuantumCircuit:
        return transpile(part, basis_gates=FRAGMENT_BASIS, optimization_level=0)

    def copy_original(part: QuantumCircuit, instructions) -> None:
        for inst in instructions:
            qargs = [circuit.find_bit(q).index for q in inst.qubits]
            if qargs[0] in local:
                part.append(inst.operation, [local[q] for q in qargs])

    head, tail = fresh(), fresh()
    copy_original(head, circuit.data[:gate_index])
    records = fresh()
    if chain:
        _, angle, index = op
        if k > 1:
            head.compose(_twirl_circuit(k, index, False), qubits=list(targets), inplace=True)
        if dynamic:
            _measure_chain(records, creg, targets, width)
        else:
            for j in range(1, k + 1):  # record qubit j holds the AND of the first j gate qubits
                records.append(_record_gate(j), [*targets[:j], width + j - 1])
        if k > 1:
            tail.compose(_twirl_circuit(k, index, True), qubits=list(targets), inplace=True)
        _apply_phase(tail, angle, targets)
    elif isinstance(op, tuple) and op[0] == "unitary":
        head.unitary(op[1], list(targets))
    else:
        _apply_term_op(head, op, targets, creg, width)
    copy_original(tail, circuit.data[gate_index + 1 :])
    for i, letter in enumerate(letters):
        if letter == "Y":
            tail.sdg(i)
        if letter in "XY":
            tail.h(i)
        tail.measure(i, creg[i])
    if deferred_chain:
        tail.measure(width + k - 1, creg[width])
    qc = lower(head).compose(records).compose(lower(tail))
    if chain and dynamic:  # the last chain bit is 1 only if every outcome was 1
        return qc, 1 << (width + k - 1)
    return qc, ((1 << num_signs) - 1) << width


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
    circuit: QuantumCircuit, partition: Sequence[int], observable: str, *, decomposition: str = "ufrecht", dynamic: bool = False
) -> CutPlanTerms:
    """Fragment circuits of all terms for a circuit with one crossing gate.

    ``decomposition="ufrecht"`` needs that gate to be a CCZ; ``"chain"`` takes any phase gate on
    the all-ones state. ``dynamic`` keeps the chain's conditional measurements as ``if_test`` blocks;
    those circuits can be sampled but not passed to ``exact_zx_expectations``. ``experiments[label][t]`` lists the equally likely circuits of term t.
    """
    if decomposition not in ("ufrecht", "chain"):
        raise ValueError(f"unknown decomposition '{decomposition}'")
    paulis = PauliList([observable])
    if paulis.num_qubits != circuit.num_qubits:
        raise ValueError("observable width must equal circuit width")
    gate_index, alpha, gate_wires, fragments = _split_circuit(circuit, partition, decomposition)
    if decomposition == "ufrecht":
        terms = ufrecht_ccz_terms()
    else:
        terms = chain_cut_terms(alpha, len(gate_wires["a"]), len(gate_wires["b"]))
    experiments: dict[str, list[list[QuantumCircuit]]] = {}
    subobservables: dict[str, PauliList] = {}
    weights: dict[str, list[tuple[int, int]]] = {}
    for label in LABELS:
        wires = fragments[label]
        local = {q: i for i, q in enumerate(wires)}
        letters = [observable[circuit.num_qubits - 1 - q] for q in wires]  # Pauli strings are little-endian
        subobservables[label] = PauliList(["".join(reversed(letters))])
        support = sum(1 << i for i, letter in enumerate(letters) if letter != "I")
        experiments[label], weights[label] = [], []
        targets = [local[q] for q in gate_wires[label]]
        built: dict = {}
        for term in terms:
            op = term.a_op if label == "a" else term.b_op
            if op not in built:
                pairs = [
                    _fragment_circuit(circuit, gate_index, local, targets, variant, letters, dynamic)
                    for variant in _variant_ops(op, len(targets))
                ]
                built[op] = ([qc for qc, _ in pairs], pairs[0][1])
            circuits, signs = built[op]
            experiments[label].append(circuits)
            weights[label].append((support, signs))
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
    """+-1 value of one shot: observable parity, times -1 if every sign bit came out 1."""
    value = -1 if bin(outcome & support).count("1") & 1 else 1
    if measure_mask and outcome & measure_mask == measure_mask:
        value = -value
    return value


def exact_zx_expectations(terms: CutPlanTerms, *, noise_model: NoiseModel | None = None) -> np.ndarray:
    """Exact ``mu_{i,f}`` (shape ``(M, 2)``), ideal or noisy (density matrix, deferred measurement).

    ``mu_{i,f}`` averages over the equally likely circuits of term i on fragment f.
    """
    sim = AerSimulator(method="density_matrix", noise_model=noise_model)
    mu = np.zeros((terms.num_terms, len(terms.labels)))
    for f, label in enumerate(terms.labels):
        done: dict[int, float] = {}
        for i, circuits in enumerate(terms.experiments[label]):
            if id(circuits) not in done:
                batch = []
                for circ in circuits:
                    deferred, sources = _deferred_measurement_circuit(circ)
                    deferred.save_probabilities(sources, label="probs")  # every bit is measured, in bit order
                    batch.append(deferred)
                result = sim.run(batch).result()
                support, mask = terms.extra["weights"][label][i]
                total = sum(np.asarray(result.data(j)["probs"], dtype=float) for j in range(len(batch)))
                values = np.array([_shot_weight(k, support, mask) for k in range(total.size)])
                done[id(circuits)] = float(total @ values) / len(batch)
            mu[i, f] = done[id(circuits)]
    return mu


def run_zx_mc_trials(
    terms: CutPlanTerms,
    *,
    n_mc: int,
    trial_seed_sequences: Sequence[np.random.SeedSequence],
    noise_model: NoiseModel | None = None,
) -> np.ndarray:
    """Pooled multinomial QPD Monte Carlo, one estimate per trial (same estimator as ``run_mc_trials``).

    Each trial spawns one stream for the multinomial draw and one per fragment. A fragment's shots
    for one term are independent +-1 values with the exact mean ``mu``, so their sum is binomial.
    """
    gamma = terms.gamma
    probs = np.abs(terms.coefficients) / gamma
    sign = np.sign(terms.coefficients)
    mu = exact_zx_expectations(terms, noise_model=noise_model)
    plus = np.clip((1.0 + mu) / 2.0, 0.0, 1.0)
    estimates = []
    for seed in trial_seed_sequences:
        children = seed.spawn(1 + len(terms.labels))
        counts = np.random.default_rng(children[0]).multinomial(n_mc, probs / probs.sum())
        active = np.flatnonzero(counts > 0)
        product = sign[active] * gamma * counts[active] / n_mc
        for f in range(len(terms.labels)):
            rng = np.random.default_rng(children[1 + f])
            product = product * (2.0 * rng.binomial(counts[active], plus[active, f]) / counts[active] - 1.0)
        estimates.append(float(product.sum()))
    return np.asarray(estimates)


def run_dynamic_trials(
    terms: CutPlanTerms,
    *,
    n_mc: int,
    trials: int,
    seed: np.random.SeedSequence,
    noise_model: NoiseModel | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Same estimator as ``run_zx_mc_trials``, with every shot executed by Aer.

    Each shot of a term draws one of its equally likely circuits. All shots of a circuit run in one
    job with its own seed and are then dealt to the trials. Returns the estimates and, per term and
    fragment, the pooled sample mean and the number of shots.
    """
    sim = AerSimulator(method="density_matrix" if noise_model else "statevector", noise_model=noise_model,
                       max_parallel_threads=1)
    gamma = terms.gamma
    probs = np.abs(terms.coefficients) / gamma
    rng = np.random.default_rng(seed)
    counts = rng.multinomial(n_mc, probs / probs.sum(), size=trials)  # (trial, term)
    product = np.sign(terms.coefficients) * gamma * counts / n_mc
    means = np.zeros((terms.num_terms, len(terms.labels)))
    for f, label in enumerate(terms.labels):
        for i, circuits in enumerate(terms.experiments[label]):
            support, mask = terms.extra["weights"][label][i]
            choice = rng.integers(len(circuits), size=int(counts[:, i].sum()))
            values = np.zeros(choice.size)
            for v in np.unique(choice):
                where = np.flatnonzero(choice == v)
                memory = sim.run(circuits[v], shots=where.size, memory=True,
                                 seed_simulator=int(rng.integers(2**31))).result().get_memory()
                weight = {bits: _shot_weight(int(bits, 2), support, mask) for bits in set(memory)}
                values[where] = [weight[bits] for bits in memory]
            sums = np.bincount(np.repeat(np.arange(trials), counts[:, i]), weights=values, minlength=trials)
            product[:, i] *= sums / np.maximum(counts[:, i], 1)
            means[i, f] = values.mean() if values.size else 0.0
    return product.sum(axis=1), means, counts.sum(axis=0)


__all__ = [
    "ZXTerm",
    "build_zx_plan_terms",
    "chain_cut_terms",
    "exact_zx_expectations",
    "qudit_two_design",
    "run_dynamic_trials",
    "run_zx_mc_trials",
    "ufrecht_ccz_terms",
]
