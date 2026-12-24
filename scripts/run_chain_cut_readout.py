"""Effect of readout errors in the mid-circuit measurements of the ancilla-free CCZ cuts (exact, no shots).

Every mid-circuit measurement of the cut returns the wrong bit with probability p. In the adaptive chain
cut the wrong bit also decides whether the next qubit is measured. Everything else is noiseless. Cuts:
the chain cut (Gamma = 12.52), its variant that measures every gate qubit (14.97), and the cut of
Ufrecht et al. (20.25). Reported per p:

* ``worst_bias``: largest |bias| over pure input states of the three gate qubits and observables with
  norm 1, found by a multi-start search (so a lower bound on the true maximum), and
* ``benchmark_bias``: |bias| on the circuits and observables of ``run_chain_cut_dynamic.py``.

Outputs: results/racf/chain_cut_readout.json.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator, Pauli, Statevector

ROOT = Path(__file__).resolve().parents[1]
for entry in (ROOT, ROOT / "scripts"):
    if str(entry) not in sys.path:
        sys.path.insert(0, str(entry))

from certicut.costs.chain_cut import chain_correction, rotation_measure  # noqa: E402
from certicut.qiskit_bridge.zx_cut import (  # noqa: E402
    _embed,
    _split_circuit,
    _weyl_operators,
    qudit_two_design,
    ufrecht_ccz_terms,
)

OUT_JSON = ROOT / "results" / "racf" / "chain_cut_readout.json"
RATES = (0.0, 0.001, 0.005, 0.01, 0.02)
CUTS = ("chain", "chain, all measured", "ufrecht")
STARTS = 40


def superop(kraus: np.ndarray) -> np.ndarray:
    """Matrix acting on the row-major vec(rho)."""
    return np.kron(kraus, kraus.conj())


def signed_measurement(k: int, p: float, adaptive: bool) -> np.ndarray:
    """Signed instrument on k qubits (qubit 0 is measured first), -1 if every bit was read as 1."""
    dim = 2**k
    out = np.zeros((dim**2, dim**2), dtype=complex)

    def visit(q: int, kraus: np.ndarray, weight: float, all_ones: bool) -> None:
        if q == k or (adaptive and not all_ones):
            out[:] += (-weight if all_ones else weight) * superop(kraus)
            return
        for true in (0, 1):
            projected = np.diag([float((s >> q) & 1 == true) for s in range(dim)]) @ kraus
            for read, prob in ((true, 1.0 - p), (1 - true, p)):
                visit(q + 1, projected, weight * prob, all_ones and read == 1)

    visit(0, np.eye(dim), 1.0, True)
    return out


def chain_terms(p: float, adaptive: bool) -> list[tuple[float, np.ndarray, np.ndarray]]:
    """(coefficient, side with qubits 0 and 1, side with qubit 2), as superoperators."""
    s = 1.0  # sin(alpha / 2) at alpha = pi

    def rotation(k: int, phi: float) -> np.ndarray:  # after the local correction, up to phase
        return superop(np.diag([1.0] * (2**k - 1) + [np.exp(1j * (math.pi / 2 - phi))]))

    design = [superop(_embed(u, 1.0)) for u in qudit_two_design(3)]
    measured = signed_measurement(2, p, adaptive)
    twirled = rotation(2, 0.0) @ sum(v.conj().T @ measured @ v for v in design) / len(design)
    weyl = [superop(_embed(w, sign)) for w in _weyl_operators(3)[1:] for sign in (1.0, -1.0)]
    correction = rotation(2, 0.0) @ sum(weyl) / len(weyl)
    single = rotation(1, 0.0) @ signed_measurement(1, p, adaptive)
    terms = []
    for sign, phi in ((1.0, math.pi / 2), (-1.0, -math.pi / 2)):
        half = sign * s / 2.0
        terms += [(half, twirled, rotation(1, phi)), (half, rotation(2, phi), single),
                  (-half * chain_correction(2, adaptive), correction, rotation(1, phi))]
    terms += [(w, rotation(2, phi), rotation(1, psi)) for w, phi, psi in rotation_measure(math.pi, 2, 1, adaptive=adaptive)]
    return terms


def ufrecht_terms(p: float) -> list[tuple[float, np.ndarray, np.ndarray]]:
    named = {"cs": np.diag([1, 1, 1, 1j]), "csdg": np.diag([1, 1, 1, -1j]), "cz": np.diag([1, 1, 1, -1]),
             "ii": np.eye(4), "zz": np.diag([1, -1, -1, 1]), "zi": np.diag([1, -1, 1, -1]), "iz": np.diag([1, 1, -1, -1]),
             "s": np.diag([1, 1j]), "sdg": np.diag([1, -1j]), "z": np.diag([1, -1]), "i": np.eye(2)}

    def side(op: str, k: int) -> np.ndarray:
        return signed_measurement(k, p, False) if op == "measure" else superop(named[op])

    return [(t.coefficient, side(t.a_op, 2), side(t.b_op, 1)) for t in ufrecht_ccz_terms()]


def cut_channel(cut: str, p: float) -> np.ndarray:
    """The recombined map on qubits 0, 1 (one fragment) and 2, on row-major vec of the 8x8 state."""
    terms = ufrecht_terms(p) if cut == "ufrecht" else chain_terms(p, cut == "chain")
    total = sum(c * np.kron(b, a) for c, a, b in terms)
    return total.reshape([2, 2, 4, 4] * 2).transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape(64, 64)


def worst_bias(error: np.ndarray, rng: np.random.Generator) -> float:
    """max over |psi> of the trace norm of error(|psi><psi|), by alternating maximisation."""
    best = 0.0
    for _ in range(STARTS):
        psi = rng.normal(size=8) + 1j * rng.normal(size=8)
        psi /= np.linalg.norm(psi)
        for _ in range(200):
            out = (error @ np.outer(psi, psi.conj()).ravel()).reshape(8, 8)
            values, vectors = np.linalg.eigh((out + out.conj().T) / 2)
            observable = vectors @ np.diag(np.where(values >= 0, 1.0, -1.0)) @ vectors.conj().T
            pulled = (error.conj().T @ observable.ravel()).reshape(8, 8)  # adjoint map
            top, states = np.linalg.eigh((pulled + pulled.conj().T) / 2)
            psi = states[:, -1]
        best = max(best, float(top[-1]))
    return best


def benchmark_bias(error: np.ndarray, plan: dict[str, Any], observable: str) -> float:
    """|bias| of the observable when the crossing CCZ of the plan is replaced by the cut."""
    circuit: QuantumCircuit = plan["circuit"]
    n = circuit.num_qubits
    index, _, wires, _ = _split_circuit(circuit, plan["partition"], "chain")
    head, tail = QuantumCircuit(n), QuantumCircuit(n)
    for part, data in ((head, circuit.data[:index]), (tail, circuit.data[index + 1 :])):
        for inst in data:
            part.append(inst.operation, [circuit.find_bit(q).index for q in inst.qubits])
    order = [*wires["a"], *wires["b"]]  # little-endian gate qubits
    order += [q for q in range(n) if q not in order]
    psi = Statevector(head).data.reshape([2] * n).transpose([n - 1 - q for q in reversed(order)]).reshape(-1, 8)
    evolved = Operator(tail).data.conj().T @ Pauli(observable).to_matrix() @ Operator(tail).data
    axes = [n - 1 - q for q in reversed(order)]
    evolved = evolved.reshape([2] * (2 * n)).transpose(axes + [n + a for a in axes]).reshape(len(psi), 8, len(psi), 8)
    rho = np.einsum("ia,jb->ijab", psi, psi.conj())
    out = np.einsum("xy,ijy->ijx", error, rho.reshape(len(psi), len(psi), 64)).reshape(len(psi), len(psi), 8, 8)
    return abs(float(np.einsum("jbia,ijab->", evolved, out).real))


def main() -> None:
    from run_racf_phase3_finite_shot import case_builders, observables
    from run_racf_zx_finite_shot import CASES, zx_plan

    rng = np.random.default_rng(20261224)
    natives = {name: native for name, _, native in case_builders(False) if name in CASES}
    plans = {name: zx_plan(natives[name]) for name in CASES}
    gate = superop(np.diag([1.0] * 7 + [-1.0]))
    rows = []
    for cut in CUTS:
        assert np.abs(cut_channel(cut, 0.0) - gate).max() < 1e-9, cut
        for p in RATES[1:]:
            error = cut_channel(cut, p) - gate
            biases = {f"{case} / {name}": benchmark_bias(error, plans[case], obs)
                      for case in CASES for name, obs in observables(natives[case].num_qubits).items()}
            rows.append({"cut": cut, "p": p, "worst_bias": worst_bias(error, rng), "benchmark_bias": biases})
            print(f"{cut:<20} p={p:<6} worst {rows[-1]['worst_bias']:.4f} ({rows[-1]['worst_bias'] / p:.2f} p)  "
                  + "  ".join(f"{b:.4f}" for b in biases.values()), flush=True)
    OUT_JSON.write_text(json.dumps({"model": "independent flips of the cut's mid-circuit outcomes", "rows": rows}, indent=2),
                        encoding="utf-8")


if __name__ == "__main__":
    main()
