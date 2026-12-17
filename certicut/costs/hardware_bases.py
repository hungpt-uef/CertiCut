"""Hardware gate-set lowering pipelines and representation-dependent interaction weights (RACF Phase 2).

Every pipeline applies the *same* compiler recipe (``transpile`` at a fixed
``optimization_level`` and ``seed_transpiler``) and differs only in the native
two-qubit entangler:

- ``ibm_cz``      : ``{rz, sx, x, cz}``   (IBM Heron)
- ``ibm_ecr``     : ``{rz, sx, x, ecr}``  (IBM Eagle)
- ``google_siswap``: ``{rz, sx, x, siswap}`` (Google Sycamore-style sqrt(iSWAP)); Qiskit has no
  standard sqrt(iSWAP) gate, so the circuit is first lowered to ``{rz, sx, x, cx}`` with the
  same recipe and every CX is then replaced by a verified two-sqrt(iSWAP) template.
- ``rzz_continuous``: ``{rz, sx, x, rzz}`` (fractional / continuous-angle RZZ(theta) devices)

Interaction weights are always the exact independent-QPD log-overhead returned by
``QPDBasis.from_instruction``. ``primitive`` weights score every native two-qubit gate
separately; ``consolidated`` weights score maximal two-qubit blocks after
``Collect2qBlocks + ConsolidateBlocks``.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations
from math import comb, exp, log
from typing import Literal, Mapping, Sequence

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.circuit import Gate
from qiskit.circuit.library import UnitaryGate
from qiskit.quantum_info import Operator
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import Collect2qBlocks, ConsolidateBlocks, Optimize1qGatesDecomposition

from certicut.costs.multi_qubit import two_qubit_qpd_log_cost

HardwareBasis = Literal["ibm_cz", "ibm_ecr", "google_siswap", "rzz_continuous"]

HARDWARE_BASES: tuple[HardwareBasis, ...] = ("ibm_cz", "ibm_ecr", "google_siswap", "rzz_continuous")

_NATIVE_BASIS_GATES: dict[str, list[str]] = {
    "ibm_cz": ["rz", "sx", "x", "cz"],
    "ibm_ecr": ["rz", "sx", "x", "ecr"],
    "google_siswap": ["rz", "sx", "x", "cx"],  # lowered to CX first, then CX -> 2 x sqrt(iSWAP)
    "rzz_continuous": ["rz", "sx", "x", "rzz"],
}

SQRT_ISWAP_MATRIX = np.array(
    [
        [1, 0, 0, 0],
        [0, 1 / np.sqrt(2), 1j / np.sqrt(2), 0],
        [0, 1j / np.sqrt(2), 1 / np.sqrt(2), 0],
        [0, 0, 0, 1],
    ],
    dtype=complex,
)


def sqrt_iswap_gate() -> Gate:
    """Return sqrt(iSWAP) as a named 2-qubit unitary gate (``name == 'siswap'``)."""
    gate = UnitaryGate(SQRT_ISWAP_MATRIX, label="siswap")
    gate.name = "siswap"
    return gate


def _u3(theta: float, phi: float, lam: float) -> np.ndarray:
    c, s = np.cos(theta / 2.0), np.sin(theta / 2.0)
    return np.array(
        [[c, -np.exp(1j * lam) * s], [np.exp(1j * phi) * s, np.exp(1j * (phi + lam)) * c]],
        dtype=complex,
    )


def _template_unitary(params: np.ndarray) -> np.ndarray:
    """(A1 x A0) S (B1 x B0) S (C1 x C0) in Qiskit little-endian order (q1 is the left factor)."""
    mats = [_u3(*params[3 * i : 3 * i + 3]) for i in range(6)]
    c_layer = np.kron(mats[1], mats[0])
    b_layer = np.kron(mats[3], mats[2])
    a_layer = np.kron(mats[5], mats[4])
    return a_layer @ SQRT_ISWAP_MATRIX @ b_layer @ SQRT_ISWAP_MATRIX @ c_layer


@lru_cache(maxsize=1)
def cx_to_sqrt_iswap_template() -> tuple[tuple[np.ndarray, ...], complex]:
    """Deterministically fit and verify CX(control=q0, target=q1) = phase * (2 x sqrt(iSWAP) template).

    Returns six single-qubit matrices ``(C0, C1, B0, B1, A0, A1)`` and the global phase.
    Verified to operator-norm residual ``<= 1e-10``.
    """
    from scipy.optimize import least_squares

    cx = QuantumCircuit(2)
    cx.cx(0, 1)
    target = Operator(cx).data

    def residual(p: np.ndarray) -> np.ndarray:
        u = _template_unitary(p)
        overlap = np.trace(target.conj().T @ u)
        phase = overlap / abs(overlap) if abs(overlap) > 1e-12 else 1.0
        diff = (u / phase - target).ravel()
        return np.concatenate([diff.real, diff.imag])

    rng = np.random.default_rng(20261216)
    best = None
    for _ in range(64):
        x0 = rng.uniform(-np.pi, np.pi, 18)
        sol = least_squares(residual, x0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=20000)
        err = float(np.linalg.norm(residual(sol.x)))
        if best is None or err < best[0]:
            best = (err, sol.x)
        if err < 1e-12:
            break
    assert best is not None
    err, params = best
    if err > 1e-10:
        raise RuntimeError(f"sqrt(iSWAP) CX template fit failed (residual {err:.3e})")
    u = _template_unitary(params)
    overlap = np.trace(target.conj().T @ u)
    phase = complex(overlap / abs(overlap))
    mats = tuple(_u3(*params[3 * i : 3 * i + 3]) for i in range(6))
    return mats, phase


def _substitute_cx_with_sqrt_iswap(qc: QuantumCircuit) -> QuantumCircuit:
    mats, phase = cx_to_sqrt_iswap_template()
    c0, c1, b0, b1, a0, a1 = mats
    out = QuantumCircuit(qc.num_qubits, qc.num_clbits, global_phase=qc.global_phase)
    for inst in qc.data:
        wires = [qc.find_bit(q).index for q in inst.qubits]
        if inst.operation.name == "cx":
            ctrl, tgt = wires
            out.append(UnitaryGate(c0), [ctrl])
            out.append(UnitaryGate(c1), [tgt])
            out.append(sqrt_iswap_gate(), [ctrl, tgt])
            out.append(UnitaryGate(b0), [ctrl])
            out.append(UnitaryGate(b1), [tgt])
            out.append(sqrt_iswap_gate(), [ctrl, tgt])
            out.append(UnitaryGate(a0), [ctrl])
            out.append(UnitaryGate(a1), [tgt])
            out.global_phase -= float(np.angle(phase))
        else:
            clbits = [qc.find_bit(c).index for c in inst.clbits]
            out.append(inst.operation, wires, clbits)
    # Merge the inserted single-qubit unitaries back into {rz, sx, x}
    merged = PassManager([Optimize1qGatesDecomposition(basis=["rz", "sx", "x"])]).run(out)
    # Carry over any transpiler layout (e.g. ElidePermutations final permutation)
    merged._layout = qc.layout  # noqa: SLF001 - preserve TranspileLayout for Operator.from_circuit
    return merged


def lower_to_hardware_basis(
    circuit: QuantumCircuit,
    basis: HardwareBasis,
    *,
    optimization_level: int = 3,
    seed_transpiler: int = 0,
) -> QuantumCircuit:
    """Lower ``circuit`` to a hardware gate set with one shared, deterministic compiler recipe."""
    if basis not in _NATIVE_BASIS_GATES:
        raise ValueError(f"Unknown hardware basis '{basis}'")
    lowered = transpile(
        circuit,
        basis_gates=_NATIVE_BASIS_GATES[basis],
        optimization_level=optimization_level,
        seed_transpiler=seed_transpiler,
    )
    if basis == "google_siswap":
        lowered = _substitute_cx_with_sqrt_iswap(lowered)
    return lowered


def consolidate_2q(circuit: QuantumCircuit) -> QuantumCircuit:
    return PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]).run(circuit)


def _edge(u: int, v: int) -> tuple[int, int]:
    return (u, v) if u < v else (v, u)


def interaction_log_weights(circuit: QuantumCircuit, *, consolidated: bool) -> dict[tuple[int, int], float]:
    """Exact independent-QPD log-overhead per qubit pair (primitive or consolidated blocks).

    Raises if the circuit still contains gates of arity >= 3.
    """
    work = consolidate_2q(circuit) if consolidated else circuit
    weights: dict[tuple[int, int], float] = {}
    for inst in work.data:
        nq = len(inst.qubits)
        if nq <= 1 or inst.operation.name in {"barrier", "measure"}:
            continue
        if nq > 2:
            raise ValueError(f"Gate '{inst.operation.name}' of arity {nq} has no 2q QPD weight")
        u, v = (work.find_bit(q).index for q in inst.qubits)
        key = _edge(u, v)
        weights[key] = weights.get(key, 0.0) + two_qubit_qpd_log_cost(inst.operation)
    return weights


def two_qubit_gate_counts(circuit: QuantumCircuit) -> int:
    return sum(1 for inst in circuit.data if len(inst.qubits) == 2 and inst.operation.name != "barrier")


# ---------------------------------------------------------------------------
# Exact balanced-bipartition enumeration and set-level cross-representation regret
# ---------------------------------------------------------------------------


def balanced_bipartitions(num_qubits: int) -> np.ndarray:
    """All balanced K=2 partitions with qubit 0 fixed to fragment 0 (orbitope representative).

    Returns an ``(m, n)`` 0/1 array. ``m = C(n, n//2)/2`` for even n, ``C(n, n//2)`` for odd n.
    """
    n = num_qubits
    small = n // 2
    rows: list[list[int]] = []
    for side_one in combinations(range(1, n), small):
        row = [0] * n
        for q in side_one:
            row[q] = 1
        rows.append(row)
    if n % 2 == 1:
        # Odd n: fragment sizes {floor, ceil}; also include the complement-size choice
        for side_one in combinations(range(1, n), small + 1):
            row = [0] * n
            for q in side_one:
                row[q] = 1
            rows.append(row)
    return np.asarray(rows, dtype=np.int8)


def partition_cost_vector(
    partitions: np.ndarray, weights: Mapping[tuple[int, int], float]
) -> np.ndarray:
    """Log-overhead of every partition row under a pair-weight map."""
    cost = np.zeros(partitions.shape[0], dtype=float)
    for (u, v), w in weights.items():
        if w != 0.0:
            cost += w * (partitions[:, u] != partitions[:, v])
    return cost


@dataclass(frozen=True)
class SetRegret:
    """Set-level transfer regret from source representation X to target representation Y.

    ``log_r_min`` = min over X-optima of target excess log-cost (best-case tie-breaking),
    ``log_r_max`` = max over X-optima (worst-case tie-breaking). ``R = exp(log_r)``.
    """

    source: str
    target: str
    num_source_optima: int
    num_target_optima: int
    log_r_min: float
    log_r_max: float

    @property
    def r_min(self) -> float:
        return exp(self.log_r_min)

    @property
    def r_max(self) -> float:
        return exp(self.log_r_max)


def set_level_regret(
    source: str,
    target: str,
    source_costs: np.ndarray,
    target_costs: np.ndarray,
    *,
    tol: float = 1e-9,
) -> SetRegret:
    src_opt = np.flatnonzero(source_costs <= source_costs.min() + tol)
    tgt_min = float(target_costs.min())
    excess = target_costs[src_opt] - tgt_min
    return SetRegret(
        source=source,
        target=target,
        num_source_optima=int(src_opt.size),
        num_target_optima=int(np.count_nonzero(target_costs <= tgt_min + tol)),
        log_r_min=max(0.0, float(excess.min())),
        log_r_max=max(0.0, float(excess.max())),
    )


def num_balanced_bipartitions(num_qubits: int) -> int:
    n = num_qubits
    if n % 2 == 0:
        return comb(n, n // 2) // 2
    return comb(n - 1, n // 2) + comb(n - 1, n // 2 + 1)


def log_to_gamma(value: float | None) -> float | None:
    if value is None:
        return None
    return exp(value) if value < 700.0 else None


def pairwise_regrets(
    costs: Mapping[str, np.ndarray], *, tol: float = 1e-9
) -> list[SetRegret]:
    names: Sequence[str] = list(costs)
    return [
        set_level_regret(src, tgt, costs[src], costs[tgt], tol=tol)
        for src in names
        for tgt in names
        if src != tgt
    ]


__all__ = [
    "HARDWARE_BASES",
    "HardwareBasis",
    "SQRT_ISWAP_MATRIX",
    "SetRegret",
    "balanced_bipartitions",
    "consolidate_2q",
    "cx_to_sqrt_iswap_template",
    "interaction_log_weights",
    "log_to_gamma",
    "lower_to_hardware_basis",
    "num_balanced_bipartitions",
    "pairwise_regrets",
    "partition_cost_vector",
    "set_level_regret",
    "sqrt_iswap_gate",
    "two_qubit_gate_counts",
]
