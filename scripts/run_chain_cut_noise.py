"""Gate noise and asymmetric readout errors in the ancilla-free CCZ cuts (exact, no shots).

The local operations of each cut are compiled to {rz, sx, x, cx} (a unitary that follows a measurement is
merged with the phase correction after it). Every gate is followed by depolarizing noise with the rates of
the finite-shot runs (p1 = 0.001, p2 = 0.01). Only the gates of the cut are noisy, so the numbers compare
the cuts and not the circuits around them. Reported per cut:

* ``cx_per_shot``: expected number of CX gates that the cut adds to the two-qubit fragment,
* ``circuits``: number of different operations per fragment,
* ``gate_noise`` / ``asymmetric_readout``: largest |bias| over pure input states and observables of norm 1
  (multi-start search, a lower bound on the maximum), and the sum of |coefficient| x term error.

``three_qubit_side`` samples the 2-design for three gate qubits on one side and counts its CX gates.

Outputs: results/racf/chain_cut_noise.json.
"""

from __future__ import annotations

import json
import math
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import UnitaryGate
from qiskit.quantum_info import Operator

ROOT = Path(__file__).resolve().parents[1]
for entry in (ROOT, ROOT / "scripts"):
    if str(entry) not in sys.path:
        sys.path.insert(0, str(entry))

from certicut.costs.chain_cut import chain_correction, rotation_measure  # noqa: E402
from certicut.qiskit_bridge.zx_cut import _embed, _weyl_operators, qudit_two_design, ufrecht_ccz_terms  # noqa: E402
from run_chain_cut_readout import CUTS, superop, worst_bias  # noqa: E402

OUT_JSON = ROOT / "results" / "racf" / "chain_cut_noise.json"
P1, P2 = 0.001, 0.01
READ_1_GIVEN_0, READ_0_GIVEN_1 = 0.005, 0.02
BASIS = ["rz", "sx", "x", "cx"]


def compiled(unitary: np.ndarray) -> QuantumCircuit:
    k = int(math.log2(len(unitary)))
    qc = QuantumCircuit(k)
    qc.append(UnitaryGate(unitary), range(k))
    # level 1, as in the finite-shot runs; levels 2 and 3 may drop a swap and relabel the outputs
    out = transpile(qc, basis_gates=BASIS, optimization_level=1, seed_transpiler=0)
    if abs(abs(np.vdot(Operator(out).data, unitary)) / len(unitary) - 1.0) > 1e-9:
        raise RuntimeError("the compiled circuit is not the requested unitary")
    return out


def noisy_superop(unitary: np.ndarray, noise: bool) -> tuple[np.ndarray, int]:
    """Superoperator of the compiled unitary, and its number of CX gates."""
    circuit = compiled(unitary)
    k, dim = circuit.num_qubits, 2**circuit.num_qubits
    total = np.eye(dim * dim, dtype=complex)
    for inst in circuit.data:
        wires = [circuit.find_bit(q).index for q in inst.qubits]
        part = QuantumCircuit(k)
        part.append(inst.operation, wires)
        total = superop(Operator(part).data) @ total
        if noise:
            p = P2 if len(wires) == 2 else P1
            total = (1 - p) * total + p * replace(k, tuple(wires)) @ total
    return total, circuit.count_ops().get("cx", 0)


@lru_cache(maxsize=None)
def replace(k: int, wires: tuple[int, ...]) -> np.ndarray:
    """Superoperator that replaces the qubits ``wires`` by the maximally mixed state."""
    paulis = [np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
    out = np.zeros((4**k, 4**k), dtype=complex)
    for index in np.ndindex(*(4,) * len(wires)):
        op = np.eye(1)
        for q in reversed(range(k)):
            op = np.kron(op, paulis[index[wires.index(q)]] if q in wires else np.eye(2))
        out += superop(op)
    return out / 4 ** len(wires)


def signed_measurement(k: int, flips: tuple[float, float], adaptive: bool) -> np.ndarray:
    """As in run_chain_cut_readout.py, with flips = (P(read 1 | 0), P(read 0 | 1))."""
    dim = 2**k
    out = np.zeros((dim**2, dim**2), dtype=complex)

    def visit(q: int, kraus: np.ndarray, weight: float, all_ones: bool) -> None:
        if q == k or (adaptive and not all_ones):
            out[:] += (-weight if all_ones else weight) * superop(kraus)
            return
        for true in (0, 1):
            projected = np.diag([float((s >> q) & 1 == true) for s in range(dim)]) @ kraus
            for read, prob in ((true, 1.0 - flips[true]), (1 - true, flips[true])):
                visit(q + 1, projected, weight * prob, all_ones and read == 1)

    visit(0, np.eye(dim), 1.0, True)
    return out


def phase(k: int, angle: float) -> np.ndarray:
    return np.diag([1.0] * (2**k - 1) + [np.exp(1j * angle)])


def cut_terms(cut: str, noise: bool, flips: tuple[float, float]) -> list[tuple[float, tuple, tuple]]:
    """(coefficient, side with two qubits, side with one qubit); a side is (superoperator, mean CX count, circuits)."""
    def gate(unitary: np.ndarray) -> tuple[np.ndarray, float, int]:
        s, cx = noisy_superop(unitary, noise)
        return s, cx, 1

    def average(sides: list) -> tuple[np.ndarray, float, int]:
        return sum(s[0] for s in sides) / len(sides), float(np.mean([s[1] for s in sides])), len(sides)

    if cut == "ufrecht":
        named = {"cs": phase(2, math.pi / 2), "csdg": phase(2, -math.pi / 2), "cz": phase(2, math.pi), "ii": np.eye(4),
                 "zz": np.diag([1, -1, -1, 1]), "zi": np.diag([1, -1, 1, -1]), "iz": np.diag([1, 1, -1, -1]),
                 "s": phase(1, math.pi / 2), "sdg": phase(1, -math.pi / 2), "z": phase(1, math.pi), "i": np.eye(2)}

        def side(op: str, k: int) -> tuple:
            return (signed_measurement(k, flips, False), 0.0, 1) if op == "measure" else gate(named[op])

        return [(t.coefficient, side(t.a_op, 2), side(t.b_op, 1)) for t in ufrecht_ccz_terms()]
    adaptive = cut == "chain"

    def rotation(k: int, phi: float) -> tuple:
        return gate(phase(k, math.pi / 2 - phi))

    measure = signed_measurement(2, flips, adaptive)
    twirled = []
    for u in qudit_two_design(3):
        v = _embed(u, 1.0)
        before, after = gate(v), gate(phase(2, math.pi / 2) @ v.conj().T)
        twirled.append((after[0] @ measure @ before[0], before[1] + after[1]))
    chain = average(twirled)
    weyl = average([gate(phase(2, math.pi / 2) @ _embed(w, sign)) for w in _weyl_operators(3)[1:] for sign in (1.0, -1.0)])
    single = gate(phase(1, math.pi / 2))
    single = (single[0] @ signed_measurement(1, flips, adaptive), 0.0, 1)
    terms = []
    for half, phi in ((0.5, math.pi / 2), (-0.5, -math.pi / 2)):
        terms += [(half, chain, rotation(1, phi)), (half, rotation(2, phi), single),
                  (-half * chain_correction(2, adaptive), weyl, rotation(1, phi))]
    return terms + [(w, rotation(2, phi), rotation(1, psi))
                    for w, phi, psi in rotation_measure(math.pi, 2, 1, adaptive=adaptive)]


def channel(terms: list) -> np.ndarray:
    total = sum(c * np.kron(b[0], a[0]) for c, a, b in terms)
    return total.reshape([2, 2, 4, 4] * 2).transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape(64, 64)


def distinct(sides: list) -> int:
    """Number of different operations among the sides of all terms (a side averages ``circuits`` of them)."""
    kept: list = []
    for s in sides:
        if not any(np.abs(s[0] - t[0]).max() < 1e-9 for t in kept):
            kept.append(s)
    return sum(s[2] for s in kept)


def main() -> None:
    rng = np.random.default_rng(20261225)
    gate = superop(np.diag([1.0] * 7 + [-1.0]))
    rows = []
    for cut in CUTS:
        ideal = cut_terms(cut, False, (0.0, 0.0))
        assert np.abs(channel(ideal) - gate).max() < 1e-9, cut
        norm = sum(abs(c) for c, _, _ in ideal)
        noisy = channel(cut_terms(cut, True, (0.0, 0.0))) - gate
        readout = channel(cut_terms(cut, False, (READ_1_GIVEN_0, READ_0_GIVEN_1))) - gate
        rows.append({
            "cut": cut, "overhead": norm**2, "terms": len(ideal),
            "cx_per_shot": sum(abs(c) * a[1] for c, a, _ in ideal) / norm,
            "circuits": {"two_qubit_side": distinct([a for _, a, _ in ideal]), "one_qubit_side": distinct([b for *_, b in ideal])},
            "gate_noise_worst_bias": worst_bias(noisy, rng), "asymmetric_readout_worst_bias": worst_bias(readout, rng),
        })
        print(rows[-1], flush=True)
    design = qudit_two_design(7)
    picks = rng.choice(len(design), size=24, replace=False)
    counts = [compiled(_embed(design[i], 1.0)).count_ops().get("cx", 0) for i in picks]
    three = {"elements": len(design), "sampled": len(picks), "cx_mean": float(np.mean(counts)), "cx_max": int(max(counts))}
    print(three)
    OUT_JSON.write_text(json.dumps({"p1": P1, "p2": P2, "read_1_given_0": READ_1_GIVEN_0, "read_0_given_1": READ_0_GIVEN_1,
                                    "rows": rows, "three_qubit_side": three}, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
