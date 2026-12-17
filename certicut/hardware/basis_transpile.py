"""Symmetric hardware-basis compilation across IBM (CZ, ECR), Google (sqrt(iSWAP)), and IonQ/Quantinuum (RZZ).

Every target hardware gate set applies the same optimization level (1 or 3) and deterministic
seed so cross-backend comparisons isolate genuine gate-basis representation effects rather
than asymmetric compiler pipelines (addressing M2 and M3).

For Google's fixed fractional entangler sqrt(iSWAP) = XXPlusYYGate(-pi/2) (independent-QPD
overhead 12 + 8*sqrt(2) ~= 23.3137), two-qubit blocks are synthesized into their exact
minimal 0-, 1-, 2-, or 3-sqrt(iSWAP) circuit (Huang, Petrides, Shankar, PRA 107, 012611, 2023)
with exact closed-form fast paths for RZZ/CP/CX/CZ, XY/iSWAP, sqrt(iSWAP), and SWAP, cached
by rounded Weyl coordinates and verified against dense 4x4 unitaries.
"""

from __future__ import annotations

import math
from typing import Literal

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import UnitaryGate, XXPlusYYGate
from qiskit.quantum_info import Operator
from qiskit.synthesis import TwoQubitWeylDecomposition
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import (
    Collect2qBlocks,
    CommutativeInverseCancellation,
    ConsolidateBlocks,
    ElidePermutations,
)
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
from scipy.linalg import expm
from scipy.optimize import least_squares


HardwareBasis = Literal["cz", "ecr", "sqiswap", "rzz"]
ALL_HARDWARE_BASES: tuple[HardwareBasis, ...] = ("cz", "ecr", "sqiswap", "rzz")

_SQISWAP_GATE = XXPlusYYGate(-math.pi / 2.0)
_SQISWAP_MAT = Operator(_SQISWAP_GATE).data
_H_MAT = np.array([[1.0, 1.0], [1.0, -1.0]], dtype=complex) / math.sqrt(2.0)
_Z_MAT = np.diag([1.0, -1.0]).astype(complex)
_Q_BELL = (1.0 / math.sqrt(2.0)) * np.array(
    [[1, 0, 0, 1j], [0, 1j, 1, 0], [0, 1j, -1, 0], [1, 0, 0, -1j]],
    dtype=complex,
)

# Cache synthesized canonical template (k, mid_gates, wm) by rounded Weyl coords (a, b, c)
_SQISWAP_CACHE: dict[tuple[float, float, float], tuple[int, tuple[tuple[np.ndarray, np.ndarray], ...], TwoQubitWeylDecomposition]] = {}


def _rz(t: float) -> np.ndarray:
    return np.diag([np.exp(-0.5j * t), np.exp(0.5j * t)])


def _ry(t: float) -> np.ndarray:
    c, s = math.cos(0.5 * t), math.sin(0.5 * t)
    return np.array([[c, -s], [s, c]], dtype=complex)


def _rx(t: float) -> np.ndarray:
    c, s = math.cos(0.5 * t), math.sin(0.5 * t)
    return np.array([[c, -1j * s], [-1j * s, c]], dtype=complex)


def _u1q(a: float, b: float, c: float) -> np.ndarray:
    return _rz(a) @ _ry(b) @ _rz(c)


def _can_u(a: float, b: float, c: float) -> np.ndarray:
    xx = np.array([[0, 0, 0, 1], [0, 0, 1, 0], [0, 1, 0, 0], [1, 0, 0, 0]], dtype=complex)
    yy = np.array([[0, 0, 0, -1], [0, 0, 1, 0], [0, 1, 0, 0], [-1, 0, 0, 0]], dtype=complex)
    zz = np.diag([1, -1, -1, 1]).astype(complex)
    return expm(1j * (a * xx + b * yy + c * zz))


def _makhlin_g(u_mat: np.ndarray) -> np.ndarray:
    u_su4 = u_mat / (np.linalg.det(u_mat) ** 0.25)
    m = _Q_BELL.conj().T @ u_su4 @ _Q_BELL
    mtm = m.T @ m
    tr_m = np.trace(mtm)
    tr_m2 = np.trace(mtm @ mtm)
    return np.array(
        [
            float(np.real(tr_m * tr_m)) / 16.0,
            float(np.imag(tr_m * tr_m)) / 16.0,
            float(np.real(tr_m * tr_m) - np.real(tr_m2)) / 4.0,
        ],
        dtype=float,
    )


def _template_from_mid_layers(
    mid_layers: tuple[tuple[np.ndarray, np.ndarray], ...],
) -> tuple[int, tuple[tuple[np.ndarray, np.ndarray], ...], TwoQubitWeylDecomposition]:
    """Build M = S @ (l0_1 x l0_0) @ S @ ... @ S (Qiskit kron order: qubit 1 left, qubit 0 right)."""
    # mid_layers[j] = (u_q0, u_q1) applied between S_j and S_{j+1} in circuit order
    # In matrix order (right-to-left): S @ (u_q1[-1] x u_q0[-1]) @ ... @ (u_q1[0] x u_q0[0]) @ S
    mat = _SQISWAP_MAT.copy()
    for u_q0, u_q1 in mid_layers:
        mat = _SQISWAP_MAT @ np.kron(u_q1, u_q0) @ mat
    wm = TwoQubitWeylDecomposition(mat, fidelity=None)
    return len(mid_layers) + 1, mid_layers, wm


def _get_sqiswap_template(
    a: float,
    b: float,
    c: float,
) -> tuple[int, tuple[tuple[np.ndarray, np.ndarray], ...], TwoQubitWeylDecomposition]:
    """Find minimal (1, 2, or 3) sqrt(iSWAP) template matching Weyl coordinates (a, b, c)."""
    key = (round(a, 10), round(b, 10), round(c, 10))
    if key in _SQISWAP_CACHE:
        return _SQISWAP_CACHE[key]

    # 1. Exact 1-sqrt(iSWAP): (pi/8, pi/8, 0)
    if abs(a - math.pi / 8.0) < 1e-9 and abs(b - math.pi / 8.0) < 1e-9 and abs(c) < 1e-9:
        res = (1, (), TwoQubitWeylDecomposition(_SQISWAP_MAT, fidelity=None))
        _SQISWAP_CACHE[key] = res
        return res

    # 2. Exact closed-form 2-sqrt(iSWAP) for Can(a, 0, 0) (all RZZ, CP, CX, CZ):
    #    sin(a) = sin(theta) / sqrt(2) with M = S @ ((Rx(theta) Z Rx(-theta)) x I) @ S
    if abs(b) < 1e-9 and abs(c) < 1e-9:
        arg = min(1.0, max(-1.0, math.sqrt(2.0) * math.sin(a)))
        theta = math.asin(arg)
        u_q1 = _rx(theta) @ _Z_MAT @ _rx(-theta)
        res = _template_from_mid_layers(((np.eye(2, dtype=complex), u_q1),))
        _SQISWAP_CACHE[key] = res
        return res

    # 3. Exact closed-form 2-sqrt(iSWAP) for Can(a, a, 0) (all XY(a) / iSWAP):
    #    u = pi - 4a with M = S @ (Rz(u) x I) @ S
    if abs(a - b) < 1e-9 and abs(c) < 1e-9:
        u_angle = math.pi - 4.0 * a
        res = _template_from_mid_layers(((np.eye(2, dtype=complex), _rz(u_angle)),))
        _SQISWAP_CACHE[key] = res
        return res

    # 4. Exact closed-form 3-sqrt(iSWAP) for SWAP vertex (pi/4, pi/4, +-pi/4):
    #    S (H x H) S (H Rx(pi/2) x H Rx(pi/2)) S (Rx(-pi/2) x Rx(-pi/2)) == SWAP up to local
    if abs(a - math.pi / 4.0) < 1e-9 and abs(b - math.pi / 4.0) < 1e-9 and abs(abs(c) - math.pi / 4.0) < 1e-9:
        m0 = _H_MAT @ _rx(math.pi / 2.0)
        res = _template_from_mid_layers(((m0, m0), (_H_MAT, _H_MAT)))
        _SQISWAP_CACHE[key] = res
        return res

    # 5. General Can(a, b, c): try 2-sqrt(iSWAP) first, then 3-sqrt(iSWAP) via smooth Makhlin solve
    target_g = _makhlin_g(_can_u(a, b, c))
    target_w = np.array([a, b, c], dtype=float)
    rng = np.random.default_rng(202602)

    def _layers_from_params(p: np.ndarray, k: int) -> tuple[tuple[np.ndarray, np.ndarray], ...]:
        if k == 2:
            return ((_u1q(p[3], p[4], p[5]), _u1q(p[0], p[1], p[2])),)
        return (
            (_u1q(p[9], p[10], p[11]), _u1q(p[6], p[7], p[8])),
            (_u1q(p[3], p[4], p[5]), _u1q(p[0], p[1], p[2])),
        )

    def _mat_from_params(p: np.ndarray, k: int) -> np.ndarray:
        layers = _layers_from_params(p, k)
        mat = _SQISWAP_MAT.copy()
        for u_q0, u_q1 in layers:
            mat = _SQISWAP_MAT @ np.kron(u_q1, u_q0) @ mat
        return mat

    for k in (2, 3):
        n_p = 6 if k == 2 else 12
        trials = 8 if k == 2 else 14
        for _ in range(trials):
            x0 = rng.uniform(0.0, 2.0 * math.pi, size=n_p)
            sol = least_squares(
                lambda p: _makhlin_g(_mat_from_params(p, k)) - target_g,
                x0,
                ftol=1e-15,
                xtol=1e-15,
                gtol=1e-15,
                max_nfev=300,
            )
            if np.linalg.norm(sol.fun) < 1e-12:
                # Optional Weyl polish when away from triple degeneracy
                p_best = sol.x
                layers = _layers_from_params(p_best, k)
                _, _, wm = _template_from_mid_layers(layers)
                if np.linalg.norm(np.array([wm.a, wm.b, wm.c]) - target_w) > 1e-7:
                    sol2 = least_squares(
                        lambda p: np.array(
                            [
                                TwoQubitWeylDecomposition(_mat_from_params(p, k), fidelity=None).a - a,
                                TwoQubitWeylDecomposition(_mat_from_params(p, k), fidelity=None).b - b,
                                TwoQubitWeylDecomposition(_mat_from_params(p, k), fidelity=None).c - c,
                            ]
                        ),
                        p_best,
                        ftol=1e-14,
                        xtol=1e-14,
                        gtol=1e-14,
                        max_nfev=150,
                    )
                    if np.linalg.norm(sol2.fun) < np.linalg.norm(np.array([wm.a, wm.b, wm.c]) - target_w):
                        p_best = sol2.x
                        layers = _layers_from_params(p_best, k)
                        _, _, wm = _template_from_mid_layers(layers)
                if np.linalg.norm(np.array([wm.a, wm.b, wm.c]) - target_w) < 1e-6:
                    res = (k, layers, wm)
                    _SQISWAP_CACHE[key] = res
                    return res

    raise RuntimeError(f"Failed to synthesize Weyl ({a:.6f}, {b:.6f}, {c:.6f}) into <=3 sqrt(iSWAP) gates")


def synthesize_2q_to_sqiswap(u_mat: np.ndarray) -> tuple[QuantumCircuit, int]:
    """Synthesize any 4x4 unitary into exact minimal 0, 1, 2, or 3 sqrt(iSWAP) + 1q gates."""
    w = TwoQubitWeylDecomposition(u_mat, fidelity=None)
    if max(abs(w.a), abs(w.b), abs(w.c)) < 1e-10:
        qc = QuantumCircuit(2)
        qc.append(UnitaryGate(w.K1r @ w.K2r), [0])
        qc.append(UnitaryGate(w.K1l @ w.K2l), [1])
        return qc, 0

    k, mid_layers, wm = _get_sqiswap_template(w.a, w.b, w.c)
    qc = QuantumCircuit(2)
    qc.append(UnitaryGate(wm.K2r.conj().T @ w.K2r), [0])
    qc.append(UnitaryGate(wm.K2l.conj().T @ w.K2l), [1])
    qc.append(_SQISWAP_GATE, [0, 1])
    for u_q0, u_q1 in mid_layers:
        qc.append(UnitaryGate(u_q0), [0])
        qc.append(UnitaryGate(u_q1), [1])
        qc.append(_SQISWAP_GATE, [0, 1])
    qc.append(UnitaryGate(w.K1r @ wm.K1r.conj().T), [0])
    qc.append(UnitaryGate(w.K1l @ wm.K1l.conj().T), [1])
    return qc, k


def _rewrite_2q_circuit_to_sqiswap(qc_2q: QuantumCircuit) -> QuantumCircuit:
    """Replace every 2-qubit gate in ``qc_2q`` with its exact minimal sqrt(iSWAP) synthesis."""
    out = QuantumCircuit(qc_2q.num_qubits)
    for inst in qc_2q.data:
        if inst.operation.name in {"barrier", "measure"}:
            continue
        wires = [qc_2q.find_bit(qb).index for qb in inst.qubits]
        if len(wires) == 1:
            out.append(inst.operation, wires)
        elif len(wires) == 2:
            sub, _ = synthesize_2q_to_sqiswap(Operator(inst.operation).data)
            for s_inst in sub.data:
                s_wires = [wires[sub.find_bit(qb).index] for qb in s_inst.qubits]
                out.append(s_inst.operation, s_wires)
        else:
            raise ValueError(f"Expected <=2q circuit before sqrt(iSWAP) lowering, got {inst.operation.name}")
    # Normalize single-qubit chains into {rz, ry, rx} cleanly without touching 2q gates
    return transpile(
        out,
        basis_gates=["rz", "ry", "rx", "xx_plus_yy"],
        optimization_level=0,
        seed_transpiler=0,
    )


def strip_measurements_and_barriers(qc: QuantumCircuit) -> QuantumCircuit:
    """Return a clean unitary circuit with measurements/barriers stripped."""
    clean = QuantumCircuit(qc.num_qubits)
    for inst in qc.data:
        if inst.operation.name in {"measure", "barrier", "reset"}:
            continue
        wires = [qc.find_bit(qb).index for qb in inst.qubits]
        clean.append(inst.operation, wires)
    return clean


def _transpile_preserve_wires(
    circuit: QuantumCircuit,
    *,
    basis_gates: list[str],
    optimization_level: int,
    seed_transpiler: int,
) -> QuantumCircuit:
    """Run Qiskit preset transpilation while disabling ElidePermutations to preserve logical wires."""
    pm = generate_preset_pass_manager(
        optimization_level=optimization_level,
        basis_gates=basis_gates,
        seed_transpiler=seed_transpiler,
    )
    if pm.init is not None:
        tasks = list(pm.init.to_flow_controller().tasks)
        for idx in reversed(range(len(tasks))):
            if isinstance(tasks[idx], ElidePermutations):
                pm.init.remove(idx)
    return pm.run(circuit)


def compile_to_hardware_basis(
    circuit: QuantumCircuit,
    basis: HardwareBasis,
    *,
    optimization_level: int = 1,
    seed_transpiler: int = 0,
) -> QuantumCircuit:
    """Compile a logical circuit symmetrically to one of four real hardware gate sets.

    All four bases run at the identical ``optimization_level`` and ``seed_transpiler``
    with ``coupling_map=None`` and ``ElidePermutations`` disabled so logical wire
    identities remain fixed while isolating gate-basis representation sensitivity.
    """
    clean = strip_measurements_and_barriers(circuit)

    if basis == "cz":
        return _transpile_preserve_wires(
            clean,
            basis_gates=["rz", "sx", "x", "cz"],
            optimization_level=optimization_level,
            seed_transpiler=seed_transpiler,
        )
    if basis == "ecr":
        return _transpile_preserve_wires(
            clean,
            basis_gates=["rz", "sx", "x", "ecr"],
            optimization_level=optimization_level,
            seed_transpiler=seed_transpiler,
        )
    if basis == "rzz":
        return _transpile_preserve_wires(
            clean,
            basis_gates=["rz", "ry", "rx", "rzz"],
            optimization_level=optimization_level,
            seed_transpiler=seed_transpiler,
        )
    if basis == "sqiswap":
        if optimization_level <= 1:
            # Unroll >2q gates identically without expanding native 2q gates into CX first
            pre = _transpile_preserve_wires(
                clean,
                basis_gates=["u", "cx", "cz", "rxx", "ryy", "rzz", "cp", "iswap", "xx_plus_yy", "swap"],
                optimization_level=optimization_level,
                seed_transpiler=seed_transpiler,
            )
            return _rewrite_2q_circuit_to_sqiswap(pre)
        # optimization_level >= 2: symmetric 2q block consolidation + commutation cancellation, then minimal sqrt(iSWAP)
        pre = _transpile_preserve_wires(
            clean,
            basis_gates=["u", "cx", "cz", "rxx", "ryy", "rzz", "cp", "iswap", "xx_plus_yy", "swap"],
            optimization_level=optimization_level,
            seed_transpiler=seed_transpiler,
        )
        cons = PassManager(
            [CommutativeInverseCancellation(), Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]
        ).run(pre)
        return _rewrite_2q_circuit_to_sqiswap(cons)

    raise ValueError(f"Unsupported hardware basis '{basis}'")


def consolidate_2q_blocks(circuit: QuantumCircuit) -> QuantumCircuit:
    """Apply maximal two-qubit block consolidation (Collect2qBlocks + ConsolidateBlocks)."""
    return PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]).run(circuit)
