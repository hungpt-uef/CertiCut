"""Check the numerical ancilla-free cut of CCZ with outcome-conditioned operations.

The decomposition in results/racf/ccz_conditioned_cut.json was found by a column-generation
search. This script trusts only its Kraus operators and coefficients. Fragment A holds two of the
gate's qubits, fragment B one. Every term is averaged over local Z rotations, the swap of the two
qubits of A, and joint complex conjugation, and the resulting channel is compared with CCZ.
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "results" / "racf" / "ccz_conditioned_cut.json"
SWAP = {2: np.eye(2), 4: np.eye(4)[[0, 2, 1, 3]]}


def _kraus(op: dict) -> np.ndarray:
    return np.asarray(op["re"]) + 1j * np.asarray(op["im"])


def _superop(kraus: np.ndarray, signs: list[float]) -> np.ndarray:
    return sum(s * np.kron(k, k.conj()) for k, s in zip(kraus, signs))


def _joint(sa: np.ndarray, sb: np.ndarray) -> np.ndarray:
    da, db = 4, 2
    t = np.kron(sa, sb).reshape([da, da, db, db] * 2)
    return t.transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape((da * db) ** 2, (da * db) ** 2)


def _check_branches(kraus: np.ndarray, ranks: list[int]) -> None:
    """Each branch must be a projective measurement outcome, so the operation needs no ancilla.

    One Kraus operator per outcome means a unitary conditioned on that outcome. A rank-2 outcome on
    two qubits leaves one qubit of state and frees the other. The freed qubit, reset between uses,
    serves as the helper for a further channel on the state, which has four Kraus operators here.
    """
    d = kraus.shape[-1]
    if len(kraus) == len(ranks):
        sizes = [1] * len(ranks)
    else:
        sizes = [1 if (r == 1 and d > 1) or r == d else 4 for r in ranks]
    assert sum(sizes) == len(kraus)
    start = 0
    for rank, size in zip(ranks, sizes):
        gram = sum(k.conj().T @ k for k in kraus[start : start + size])
        assert np.allclose(gram @ gram, gram, atol=1e-8) and abs(np.trace(gram).real - rank) < 1e-8
        start += size


def correction_norm(error: np.ndarray, qubits: int = 3) -> float:
    """1-norm that suffices to add a map given by its superoperator (row-major vec) with local operations.

    In the Pauli basis the map is sum_PQ R_PQ (rho -> tr(Q rho) P / d). Each such map is a product over the
    fragments: measure Q, prepare a random eigenstate of P, and multiply the shot by both signs. This
    needs conditioned gates and resets but no ancilla, and has 1-norm 1, so sum |R_PQ| is enough.
    """
    single = [np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
    paulis = []
    for combo in itertools.product(single, repeat=qubits):
        p = np.eye(1)
        for factor in combo:
            p = np.kron(p, factor)
        paulis.append(p.reshape(-1))
    basis = np.array(paulis)
    return float(np.abs(basis.conj() @ error @ basis.T / 2**qubits).sum())


def verify(path: Path = DATA) -> dict[str, float]:
    """Return the 1-norm, the overhead, and the largest entrywise errors."""
    terms = json.loads(path.read_text(encoding="utf-8"))["terms"]
    total = np.zeros((64, 64), complex)
    norm = trace_error = 0.0
    for term in terms:
        norm += abs(term["coefficient"])
        ops = [(_kraus(term[side]), term[side]["signs"]) for side in ("A", "B")]
        for side, (kraus, signs) in zip(("A", "B"), ops):
            _check_branches(kraus, term[side]["branch_ranks"])
            assert set(signs) <= {-1.0, 1.0}
            gram = sum(k.conj().T @ k for k in kraus)
            trace_error = max(trace_error, float(np.abs(gram - np.eye(len(gram))).max()))
        for conjugate in (False, True):
            sides = []
            for kraus, signs in ops:
                k = kraus.conj() if conjugate else kraus
                w = SWAP[k.shape[-1]]
                sides.append((_superop(k, signs) + _superop(w @ k @ w, signs)) / 2)
            total += term["coefficient"] / 2 * _joint(*sides)
    phases = []
    for powers in itertools.product(range(4), repeat=3):
        diag = np.array([1j ** sum(p * b for p, b in zip(powers, bits)) for bits in itertools.product((0, 1), repeat=3)])
        phases.append(np.kron(diag, diag.conj()))
    total *= sum(np.outer(p, p.conj()) for p in phases) / len(phases)
    ccz = np.array([1.0] * 7 + [-1.0])
    error = total - np.diag(np.kron(ccz, ccz))
    correction = correction_norm(error)
    return {
        "terms": len(terms),
        "one_norm": norm,
        "overhead": norm**2,
        "channel_error": float(np.abs(error).max()),
        "correction_norm": correction,
        "overhead_exact_cut": (norm + correction) ** 2,
        "trace_error": trace_error,
    }


if __name__ == "__main__":
    for key, value in verify().items():
        print(f"{key}: {value:.6g}")
