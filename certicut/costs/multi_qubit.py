"""Multi-qubit gate candidate decomposition library and certified 3-qubit lifter for RACF.

Supports:
- 3-qubit gates: CCP(alpha), CCZ, CCX (full S_3 Sleator-Weinfurter lowering + direct ZX cut).
- 4-qubit gates: C^3P(alpha), C^3Z/MCZ(4), C^3X/MCX(4) (S_4-symmetric recursive SW lowering
  covering both 2+2 and 1+3 zero-CX cuts + direct ZX cut).
- General k-qubit (k >= 5) MCZ / MCX gates: Qiskit lowered consolidated 2q baseline + direct ZX cut.
- Certified 3-qubit pattern lifting for already-lowered circuits (including post-opt3
  consolidated Sleator-Weinfurter and 6-CX Toffoli blocks) via exact operator-Schmidt rank-2
  factorization and dense unitary verification.

Direct ZX multi-controlled cut costs follow published protocols:
- Schumann, Stollenwerk, Ciani (2025, arXiv:2503.11494v4): MCZ/MCX LO cut with 1-norm gamma = 3
  (Gamma = 9, log_cost = ln 9) per internal H-box bridge cut using 1 clean ancilla.
- Ufrecht et al. (2023, Quantum 7, 1147): ancilla-free LO ZX cut with gamma = 4.5 (Gamma = 20.25)
  for CCZ/CCX and gamma = 6 (Gamma = 36) for general MCZ/MCX (arity >= 4).

For CCP(alpha) and C^3P(alpha) with alpha != pi, the one-ancilla mode also offers an AND-ancilla
rewrite (``and_ancilla_realization``): local MCX gates compute each side's AND into a clean ancilla
and a single CP(alpha) is cut, gamma = 1 + 2 |sin(alpha / 2)|, for gates spanning two fragments.

Both direct modes also offer the ancilla-free parity cut (``parity_cut_gamma``) of any
multi-controlled phase whose qubits split m | n over two fragments:
gamma = 1 + |sin(alpha / 2)| (6 - 2^(2 - m) - 2^(2 - n)), e.g. Gamma = 16 for CCZ. It writes the
gate as a rotation about the product of the two local multi-controlled Z reflections (Mitarai and
Fujii 2021) and measures each reflection through the parities of its Z-string expansion, so it
needs mid-circuit measurement but no ancilla and no classical communication.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import permutations
from math import isclose, log, pi, sin
from typing import Literal, Sequence

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.circuit import ControlledGate, Instruction
from qiskit.circuit.library import UnitaryGate
from qiskit.quantum_info import Operator
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import Collect2qBlocks, ConsolidateBlocks

from qiskit_addon_cutting.qpd import QPDBasis

from certicut.costs.qpd import qpd_cost


def two_qubit_qpd_log_cost(operation: Instruction) -> float:
    """Return exact independent-QPD log-overhead for any 2-qubit gate including consolidated UnitaryGate."""
    if operation.num_qubits != 2:
        raise ValueError(f"Expected 2-qubit operation, got '{operation.name}' ({operation.num_qubits}q)")
    overhead = float(QPDBasis.from_instruction(operation).overhead)
    if overhead <= 1.0 + 1e-14:
        return 0.0
    return log(overhead)


DirectCutMode = Literal["none", "ufrecht", "schumann"]

LOG_CX_OVERHEAD = log(9.0)
LOG_SCHUMANN_MCZ_BRIDGE = log(9.0)       # gamma = 3, Gamma = 9 (1 clean ancilla, LO)
LOG_UFRECHT_CCZ_BRIDGE = log(20.25)      # gamma = 4.5, Gamma = 20.25 (0 ancillas, LO)
LOG_UFRECHT_MCZ_BRIDGE = log(36.0)       # gamma = 6.0, Gamma = 36.0 (0 ancillas, LO)


def canonicalize_phase(alpha: float) -> float:
    """Wrap phase angle into (-pi, pi], mapping -pi to +pi so |alpha/2| is minimized."""
    wrapped = ((float(alpha) + pi) % (2.0 * pi)) - pi
    if isclose(wrapped, -pi, abs_tol=1e-12):
        return pi
    return wrapped


def cp_log_overhead(theta: float) -> float:
    """Exact independent-QPD log-overhead of CP(theta) = diag(1, 1, 1, exp(i*theta))."""
    gamma = 1.0 + 2.0 * abs(sin(0.5 * theta))
    return 2.0 * log(gamma)


def is_pi_phase(alpha: float, tol: float = 1e-9) -> bool:
    """Return True iff alpha == pi (mod 2*pi)."""
    return abs(abs(canonicalize_phase(alpha)) - pi) <= tol


def parity_cut_gamma(alpha: float, m: int, n: int) -> float:
    """1-norm of the ancilla-free parity cut of C^(m+n-1)P(alpha) split into m and n qubits."""
    if m < 1 or n < 1:
        raise ValueError("both sides of the cut need at least one qubit")
    return 1.0 + abs(sin(0.5 * alpha)) * (6.0 - 2.0 ** (2 - m) - 2.0 ** (2 - n))


def _edge_key(u: int, v: int) -> tuple[int, int]:
    return (u, v) if u < v else (v, u)


def _append_sw_ccp(qc: QuantumCircuit, a: int, b: int, c: int, alpha: float) -> None:
    """Append the 5-gate Sleator-Weinfurter decomposition of CCP(alpha) on (a, b, c).

    Places both CX gates on edge (a, b), two CP(+-alpha/2) gates on (b, c),
    and one CP(alpha/2) gate on (a, c).
    """
    half = 0.5 * alpha
    qc.cp(half, b, c)
    qc.cx(a, b)
    qc.cp(-half, b, c)
    qc.cx(a, b)
    qc.cp(half, a, c)


def _append_sw_c3p_22(qc: QuantumCircuit, a: int, b: int, c: int, d: int, alpha: float) -> None:
    """Append recursive Barenco-Sleator-Weinfurter C^3P(alpha) isolating bipartition {a,b}|{c,d}.

    Outer CX pair sits on (a, b); all three inner CCP(+-alpha/2) gates put their heavy CX
    pairs on (c, d), so zero CX gates cross {a, b} | {c, d}.
    """
    half = 0.5 * alpha
    _append_sw_ccp(qc, c, d, b, half)
    qc.cx(a, b)
    _append_sw_ccp(qc, c, d, b, -half)
    qc.cx(a, b)
    _append_sw_ccp(qc, c, d, a, half)


def _append_sw_c3p_13(qc: QuantumCircuit, a: int, b: int, c: int, d: int, alpha: float) -> None:
    """Append recursive Barenco-Sleator-Weinfurter C^3P(alpha) isolating {a}|{b,c,d}.

    Outer CX pair sits on (b, c); inner CCPs place their heavy CX pairs on (c, d) and (b, d),
    so zero CX gates touch wire a.
    """
    half = 0.5 * alpha
    _append_sw_ccp(qc, c, d, a, half)
    qc.cx(b, c)
    _append_sw_ccp(qc, c, d, a, -half)
    qc.cx(b, c)
    _append_sw_ccp(qc, b, d, a, half)


def and_ancilla_realization(
    alpha: float,
    num_qubits: int,
    side_a: Sequence[int],
    side_b: Sequence[int],
) -> tuple[QuantumCircuit, tuple[int, ...]]:
    """C^kP(alpha) with one crossing CP(alpha) between the two sides of a bipartition.

    Each side that holds two or more of the gate's qubits computes their AND into its own clean
    ancilla with a local MCX, the single CP(alpha) acts between the two AND wires (or between an
    AND wire and the lone qubit of the other side), and the MCX is then undone, so every ancilla
    returns to |0>. Ancilla-assisted rewrites of this kind: Barenco et al. (1995); Bacci (2026).
    Returns the circuit on ``num_qubits`` data wires followed by the ancillas, and the ancilla wires.
    """
    sides = [tuple(side_a), tuple(side_b)]
    ancillas = tuple(range(num_qubits, num_qubits + sum(len(side) >= 2 for side in sides)))
    qc = QuantumCircuit(num_qubits + len(ancillas))
    free = iter(ancillas)
    wires: list[int] = []
    computes: list[tuple[tuple[int, ...], int]] = []
    for side in sides:
        if len(side) == 1:
            wires.append(side[0])
            continue
        anc = next(free)
        qc.mcx(list(side), anc)
        computes.append((side, anc))
        wires.append(anc)
    qc.cp(alpha, wires[0], wires[1])
    for side, anc in computes:
        qc.mcx(list(side), anc)
    return qc, ancillas


@dataclass(frozen=True)
class CandidateDecomposition:
    """One candidate lowering or direct-cut option for a multi-qubit gate."""

    candidate_id: str
    kind: Literal["2q_lowering", "direct_zx", "and_ancilla", "direct_parity"]
    edge_log_weights: tuple[tuple[tuple[int, int], float], ...]
    direct_bridge_log_cost: float = 0.0
    ancillas_required: int = 0
    permutation: tuple[int, ...] = ()
    strategy: str = ""
    description: str = ""
    # direct_parity only: log-cost when one fragment holds j = 1 .. arity-1 of the gate's qubits
    split_log_costs: tuple[float, ...] = ()

    def direct_log_cost(self, counts: Sequence[int]) -> float | None:
        """Log-cost of a direct candidate, given the gate qubits held by each fragment it touches.

        ``None`` if the candidate cannot span that many fragments.
        """
        counts = [c for c in counts if c > 0]
        if len(counts) <= 1:
            return 0.0
        if self.kind in ("and_ancilla", "direct_parity") and len(counts) > 2:
            return None
        if self.kind == "direct_parity":
            return self.split_log_costs[counts[0] - 1]
        return (len(counts) - 1) * self.direct_bridge_log_cost

    def weight_map(self) -> dict[tuple[int, int], float]:
        return dict(self.edge_log_weights)


@dataclass(frozen=True)
class MultiQubitGateSpec:
    """Logical multi-qubit decision gate extracted from a circuit."""

    gate_index: int
    gate_kind: Literal["ccp", "ccz", "ccx", "c3p", "c3z", "c3x", "mcz", "mcx"]
    qubits: tuple[int, ...]
    alpha: float
    target_local_index: int | None = None
    left_1q: tuple[np.ndarray, ...] | None = None
    right_1q: tuple[np.ndarray, ...] | None = None
    source_instruction_indices: tuple[int, ...] = ()
    lifted: bool = False
    candidates: tuple[CandidateDecomposition, ...] = ()


def classify_multi_qubit_instruction(
    operation: Instruction,
    qubits: tuple[int, ...],
) -> tuple[Literal["ccp", "ccz", "ccx", "c3p", "c3z", "c3x", "mcz", "mcx"], float, int | None] | None:
    """Classify a Qiskit instruction of arity >= 3 into a supported RACF family.

    Returns ``(gate_kind, canonical_alpha, target_local_index)`` where
    ``target_local_index`` is the local qubit index conjugated by Hadamard for
    X-target gates (CCX, C3X, MCX) and ``None`` for diagonal phase/Z gates.
    """
    arity = len(qubits)
    if arity < 3:
        return None
    name = operation.name.lower()

    if name == "ccx" and arity == 3:
        return ("ccx", pi, 2)
    if name == "ccz" and arity == 3:
        return ("ccz", pi, None)
    if name in {"c3x", "mcx", "mcx_gray", "mcx_recursive", "mcx_vchain"}:
        kind: Literal["ccx", "c3x", "mcx"] = "ccx" if arity == 3 else ("c3x" if arity == 4 else "mcx")
        return (kind, pi, arity - 1)
    if name in {"c3z", "mcz"}:
        kind_z: Literal["ccz", "c3z", "mcz"] = "ccz" if arity == 3 else ("c3z" if arity == 4 else "mcz")
        return (kind_z, pi, None)
    if name in {"mcphase", "mcp", "ccp", "c3p"} and len(operation.params) == 1:
        alpha = canonicalize_phase(float(operation.params[0]))
        if abs(alpha) <= 1e-12:
            return None
        if arity == 3:
            return ("ccz" if is_pi_phase(alpha) else "ccp", alpha, None)
        if arity == 4:
            return ("c3z" if is_pi_phase(alpha) else "c3p", alpha, None)
        if is_pi_phase(alpha):
            return ("mcz", pi, None)
        return None

    if isinstance(operation, ControlledGate):
        base = operation.base_gate
        base_name = base.name.lower() if base is not None else ""
        ctrl_state = operation.ctrl_state
        all_ones = (1 << operation.num_ctrl_qubits) - 1
        if ctrl_state != all_ones:
            return None
        if base_name == "x":
            kind_cx: Literal["ccx", "c3x", "mcx"] = "ccx" if arity == 3 else ("c3x" if arity == 4 else "mcx")
            return (kind_cx, pi, arity - 1)
        if base_name == "z":
            kind_cz: Literal["ccz", "c3z", "mcz"] = "ccz" if arity == 3 else ("c3z" if arity == 4 else "mcz")
            return (kind_cz, pi, None)
        if base_name in {"p", "phase", "u1"} and len(base.params) == 1:
            alpha = canonicalize_phase(float(base.params[0]))
            if abs(alpha) <= 1e-12:
                return None
            if arity == 3:
                return ("ccz" if is_pi_phase(alpha) else "ccp", alpha, None)
            if arity == 4:
                return ("c3z" if is_pi_phase(alpha) else "c3p", alpha, None)
            if is_pi_phase(alpha):
                return ("mcz", pi, None)
    return None


def _qiskit_lowered_subcircuit(arity: int, alpha: float, target_local_index: int | None) -> QuantumCircuit:
    """Consolidated Qiskit opt3 CX-basis lowering of MCX (X-target) or MCP(alpha) on local wires."""
    sub = QuantumCircuit(arity)
    if target_local_index is not None:
        controls = [q for q in range(arity) if q != target_local_index]
        sub.mcx(controls, target_local_index)
    else:
        sub.mcp(alpha, list(range(arity - 1)), arity - 1)
    lowered = transpile(sub, basis_gates=["rz", "sx", "x", "cx"], optimization_level=3, seed_transpiler=0)
    return PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]).run(lowered)


def _default_qiskit_lowered_edge_weights(
    gate_kind: str,
    qubits: tuple[int, ...],
    alpha: float,
    target_local_index: int | None,
) -> dict[tuple[int, int], float]:
    """Fallback consolidated Qiskit opt_level=3 2-qubit lowering weights for arbitrary-arity MCZ/MCX.

    Computed from exactly the circuit that ``append_candidate_to_circuit`` realizes
    (``_qiskit_lowered_subcircuit``), so modeled and realized costs coincide.
    """
    del gate_kind
    consolidated = _qiskit_lowered_subcircuit(len(qubits), alpha, target_local_index)
    weights: dict[tuple[int, int], float] = {}
    for inst in consolidated.data:
        if len(inst.qubits) == 2:
            i0 = consolidated.find_bit(inst.qubits[0]).index
            i1 = consolidated.find_bit(inst.qubits[1]).index
            ek = _edge_key(qubits[i0], qubits[i1])
            weights[ek] = weights.get(ek, 0.0) + two_qubit_qpd_log_cost(inst.operation)
    return weights


def build_candidates_for_gate(
    gate_kind: Literal["ccp", "ccz", "ccx", "c3p", "c3z", "c3x", "mcz", "mcx"],
    qubits: tuple[int, ...],
    alpha: float,
    *,
    direct_cut_mode: DirectCutMode = "schumann",
    target_local_index: int | None = None,
) -> tuple[CandidateDecomposition, ...]:
    """Construct the symmetric candidate decomposition library D_g for a multi-qubit gate."""
    alpha = canonicalize_phase(alpha)
    arity = len(qubits)
    candidates: list[CandidateDecomposition] = []

    if arity == 3:
        w_cp = cp_log_overhead(0.5 * alpha)
        for perm in permutations(qubits):
            a, b, c = perm
            weights: dict[tuple[int, int], float] = {}
            for edge, val in (
                (_edge_key(a, b), 2.0 * LOG_CX_OVERHEAD),
                (_edge_key(b, c), 2.0 * w_cp),
                (_edge_key(a, c), 1.0 * w_cp),
            ):
                weights[edge] = weights.get(edge, 0.0) + val
            candidates.append(
                CandidateDecomposition(
                    candidate_id=f"sw3_{a}_{b}_{c}",
                    kind="2q_lowering",
                    edge_log_weights=tuple(sorted(weights.items())),
                    ancillas_required=0,
                    permutation=perm,
                    strategy="sw3",
                    description=f"Sleator-Weinfurter 3q heavy CX on ({a},{b}), double CP on ({b},{c})",
                )
            )
    elif arity == 4:
        w_cp4 = cp_log_overhead(0.25 * alpha)
        seen_signatures: set[tuple[tuple[tuple[int, int], float], ...]] = set()
        # Family 1: 2+2 zero-CX bipartition splits {a,b} | {c,d} (full S_4 closure)
        for perm in permutations(qubits):
            a, b, c, d = perm
            weights = {}
            for edge, val in (
                (_edge_key(a, b), 2.0 * LOG_CX_OVERHEAD),
                (_edge_key(c, d), 6.0 * LOG_CX_OVERHEAD),
                (_edge_key(d, b), 4.0 * w_cp4),
                (_edge_key(c, b), 2.0 * w_cp4),
                (_edge_key(d, a), 2.0 * w_cp4),
                (_edge_key(c, a), 1.0 * w_cp4),
            ):
                weights[edge] = weights.get(edge, 0.0) + val
            sig = tuple((e, round(w, 12)) for e, w in sorted(weights.items()))
            if sig not in seen_signatures:
                seen_signatures.add(sig)
                candidates.append(
                    CandidateDecomposition(
                        candidate_id=f"sw4_22_{a}_{b}_{c}_{d}",
                        kind="2q_lowering",
                        edge_log_weights=tuple(sorted(weights.items())),
                        ancillas_required=0,
                        permutation=perm,
                        strategy="sw4_22",
                        description=f"Recursive SW 4q isolating {{{a},{b}}}|{{{c},{d}}}",
                    )
                )
        # Family 2: 1+3 zero-CX splits {a} | {b,c,d} (full S_4 closure)
        for perm in permutations(qubits):
            a, b, c, d = perm
            weights = {}
            for edge, val in (
                (_edge_key(b, c), 2.0 * LOG_CX_OVERHEAD),
                (_edge_key(c, d), 4.0 * LOG_CX_OVERHEAD),
                (_edge_key(b, d), 2.0 * LOG_CX_OVERHEAD),
                (_edge_key(d, a), 6.0 * w_cp4),
                (_edge_key(c, a), 2.0 * w_cp4),
                (_edge_key(b, a), 1.0 * w_cp4),
            ):
                weights[edge] = weights.get(edge, 0.0) + val
            sig = tuple((e, round(w, 12)) for e, w in sorted(weights.items()))
            if sig not in seen_signatures:
                seen_signatures.add(sig)
                candidates.append(
                    CandidateDecomposition(
                        candidate_id=f"sw4_13_{a}_{b}_{c}_{d}",
                        kind="2q_lowering",
                        edge_log_weights=tuple(sorted(weights.items())),
                        ancillas_required=0,
                        permutation=perm,
                        strategy="sw4_13",
                        description=f"Recursive SW 4q isolating {{{a}}}|{{{b},{c},{d}}}",
                    )
                )
    else:
        weights = _default_qiskit_lowered_edge_weights(gate_kind, qubits, alpha, target_local_index)
        candidates.append(
            CandidateDecomposition(
                candidate_id=f"qiskit_lowered_{arity}q",
                kind="2q_lowering",
                edge_log_weights=tuple(sorted(weights.items())),
                ancillas_required=0,
                permutation=qubits,
                strategy="qiskit_lowered",
                description=f"Consolidated Qiskit 2-qubit lowering for {arity}-qubit {gate_kind}",
            )
        )

    if direct_cut_mode not in ("none", "ufrecht", "schumann"):
        raise ValueError(f"Unknown direct_cut_mode '{direct_cut_mode}'")

    # Ancilla-free cuts are available in both direct modes, so the one-ancilla mode never loses them.
    if direct_cut_mode != "none":
        candidates.append(
            CandidateDecomposition(
                candidate_id="direct_parity",
                kind="direct_parity",
                edge_log_weights=(),
                ancillas_required=0,
                permutation=qubits,
                strategy="direct_parity",
                description="Ancilla-free parity cut of the multi-controlled phase (two fragments)",
                split_log_costs=tuple(2.0 * log(parity_cut_gamma(alpha, j, arity - j)) for j in range(1, arity)),
            )
        )

    # Published direct ZX cuts apply to MCZ / Hadamard-conjugated MCX (alpha == pi)
    if is_pi_phase(alpha) and direct_cut_mode != "none":
        if direct_cut_mode == "schumann":
            candidates.append(
                CandidateDecomposition(
                    candidate_id="direct_zx_schumann",
                    kind="direct_zx",
                    edge_log_weights=(),
                    direct_bridge_log_cost=LOG_SCHUMANN_MCZ_BRIDGE,
                    ancillas_required=1,
                    permutation=qubits,
                    strategy="direct_zx_schumann",
                    description="Direct ZX MCZ cut (Schumann et al. 2025: gamma=3 per bridge, 1 clean ancilla)",
                )
            )
        bridge_cost = LOG_UFRECHT_CCZ_BRIDGE if arity == 3 else LOG_UFRECHT_MCZ_BRIDGE
        candidates.append(
            CandidateDecomposition(
                candidate_id="direct_zx_ufrecht",
                kind="direct_zx",
                edge_log_weights=(),
                direct_bridge_log_cost=bridge_cost,
                ancillas_required=0,
                permutation=qubits,
                strategy="direct_zx_ufrecht",
                description="Ancilla-free direct ZX MCZ cut (Ufrecht et al. 2023)",
            )
        )

    # Other angles: AND-ancilla rewrite, part of the one-ancilla mode (at most one ancilla per fragment).
    if gate_kind in {"ccp", "c3p"} and not is_pi_phase(alpha) and direct_cut_mode == "schumann":
        candidates.append(
            CandidateDecomposition(
                candidate_id="and_ancilla",
                kind="and_ancilla",
                edge_log_weights=(),
                direct_bridge_log_cost=cp_log_overhead(alpha),
                ancillas_required=1,
                permutation=qubits,
                strategy="and_ancilla",
                description="AND of each side in a clean ancilla, one CP(alpha) cut (two fragments)",
            )
        )

    return tuple(candidates)


def append_candidate_to_circuit(
    qc: QuantumCircuit,
    spec: MultiQubitGateSpec,
    candidate: CandidateDecomposition,
) -> None:
    """Append the unitary-equivalent realization of a chosen candidate onto ``qc``.

    For ``2q_lowering`` candidates, appends exact 1- and 2-qubit gates matching
    the original logical unitary (including boundary single-qubit wrappers if lifted,
    or target Hadamards for CCX/C3X/MCX). For ``direct_zx`` candidates, retains the
    unlowered multi-qubit gate wrapped by its local single-qubit unitaries so downstream
    ZX cut execution can cut the multi-controlled gate directly prior to lowering.
    """
    # Left/right wrappers use circuit execution order: U_total = L @ U_core @ R,
    # so in circuit order R is applied first, then U_core, then L.
    if spec.right_1q is not None:
        for q, r_mat in zip(spec.qubits, spec.right_1q, strict=True):
            if not np.allclose(r_mat, np.eye(2), atol=1e-12):
                qc.append(UnitaryGate(r_mat), [q])

    # X-target gates are Hadamard-conjugated phase gates, except for the Qiskit-lowered candidate,
    # which lowers the MCX itself (cheaper than lowering H . MCP . H).
    h_wrap = (
        spec.target_local_index is not None
        and spec.right_1q is None
        and candidate.strategy != "qiskit_lowered"
    )
    if h_wrap:
        qc.h(spec.qubits[spec.target_local_index])

    alpha = canonicalize_phase(spec.alpha)
    if candidate.kind == "2q_lowering":
        if candidate.strategy == "sw3":
            a, b, c = candidate.permutation
            _append_sw_ccp(qc, a, b, c, alpha)
        elif candidate.strategy == "sw4_22":
            a, b, c, d = candidate.permutation
            _append_sw_c3p_22(qc, a, b, c, d, alpha)
        elif candidate.strategy == "sw4_13":
            a, b, c, d = candidate.permutation
            _append_sw_c3p_13(qc, a, b, c, d, alpha)
        elif candidate.strategy == "as_lowered":
            raise ValueError("'as_lowered' candidates are realized from the source circuit by build_realized_circuit")
        elif candidate.strategy == "qiskit_lowered":
            target_local = spec.target_local_index if spec.right_1q is None else None
            consolidated = _qiskit_lowered_subcircuit(len(spec.qubits), alpha, target_local)
            for inst in consolidated.data:
                mapped = [spec.qubits[consolidated.find_bit(qb).index] for qb in inst.qubits]
                qc.append(inst.operation, mapped)
        else:
            raise ValueError(f"Unsupported lowering strategy '{candidate.strategy}'")
    else:
        # Direct cut (ZX or AND-ancilla): preserve the unlowered multi-controlled phase/Z gate.
        # The executable AND-ancilla circuit, which has extra wires, is ``and_ancilla_realization``.
        qc.mcp(alpha, list(spec.qubits[:-1]), spec.qubits[-1])

    if h_wrap:
        qc.h(spec.qubits[spec.target_local_index])

    if spec.left_1q is not None:
        for q, l_mat in zip(spec.qubits, spec.left_1q, strict=True):
            if not np.allclose(l_mat, np.eye(2), atol=1e-12):
                qc.append(UnitaryGate(l_mat), [q])


# ---------------------------------------------------------------------------
# Certified 3-qubit local-CCP(alpha) identification & DAG pattern lifter
# ---------------------------------------------------------------------------

def _rank1_factors_from_2d_subspace(
    x1: np.ndarray,
    x2: np.ndarray,
    tol: float = 1e-6,
) -> tuple[np.ndarray, np.ndarray] | None:
    """Recover local unitaries (L, R) from a 2D span{L|0><0|R, L|1><1|R} in C^{2x2}."""
    a_coef = x1[0, 0] * x1[1, 1] - x1[0, 1] * x1[1, 0]
    c_coef = x2[0, 0] * x2[1, 1] - x2[0, 1] * x2[1, 0]
    b_coef = (
        x1[0, 0] * x2[1, 1]
        + x1[1, 1] * x2[0, 0]
        - x1[0, 1] * x2[1, 0]
        - x1[1, 0] * x2[0, 1]
    )

    pairs: list[tuple[complex, complex]] = []
    if abs(a_coef) <= 1e-12 and abs(c_coef) <= 1e-12:
        pairs = [(1.0 + 0j, 0.0 + 0j), (0.0 + 0j, 1.0 + 0j)]
    elif abs(a_coef) >= abs(c_coef):
        disc = np.sqrt(b_coef * b_coef - 4.0 * a_coef * c_coef + 0j)
        t1 = (-b_coef + disc) / (2.0 * a_coef)
        t2 = (-b_coef - disc) / (2.0 * a_coef)
        pairs = [(t1, 1.0 + 0j), (t2, 1.0 + 0j)]
    else:
        disc = np.sqrt(b_coef * b_coef - 4.0 * a_coef * c_coef + 0j)
        s1 = (-b_coef + disc) / (2.0 * c_coef)
        s2 = (-b_coef - disc) / (2.0 * c_coef)
        pairs = [(1.0 + 0j, s1), (1.0 + 0j, s2)]

    left_vecs: list[np.ndarray] = []
    right_vecs: list[np.ndarray] = []
    for c0, c1 in pairs:
        mat = c0 * x1 + c1 * x2
        u_s, s_s, vh_s = np.linalg.svd(mat)
        if s_s[0] <= tol or s_s[1] > tol * s_s[0]:
            return None
        left_vecs.append(u_s[:, 0])
        right_vecs.append(vh_s[0, :].conj())

    if abs(np.vdot(left_vecs[0], left_vecs[1])) > tol:
        return None
    if abs(np.vdot(right_vecs[0], right_vecs[1])) > tol:
        return None

    l_mat = np.column_stack([left_vecs[0], left_vecs[1]])
    r_mat = np.vstack([right_vecs[0].conj(), right_vecs[1].conj()])
    return l_mat, r_mat


def identify_local_ccp(
    unitary: np.ndarray,
    *,
    tol: float = 1e-8,
) -> tuple[float, tuple[np.ndarray, np.ndarray, np.ndarray], tuple[np.ndarray, np.ndarray, np.ndarray]] | None:
    """Certify whether an 8x8 Qiskit-ordered unitary equals (L2 x L1 x L0) CCP(alpha) (R2 x R1 x R0).

    Returns ``(alpha, (L0, L1, L2), (R0, R1, R2))`` with ``alpha in (-pi, pi]`` (nonzero)
    if verified to Frobenius error ``<= tol``, else ``None``.
    """
    if unitary.shape != (8, 8):
        return None
    tensor = unitary.reshape(2, 2, 2, 2, 2, 2)  # (o2, o1, o0, i2, i1, i0)
    base_l: list[np.ndarray] = []
    base_r: list[np.ndarray] = []

    for wire in range(3):
        ax_o = 2 - wire
        ax_i = 5 - wire
        rest = [ax for ax in range(6) if ax not in (ax_o, ax_i)]
        mat = np.transpose(tensor, [ax_o, ax_i, *rest]).reshape(4, 16)
        u_svd, s_svd, _ = np.linalg.svd(mat, full_matrices=False)
        if s_svd[0] < 1e-6 or s_svd[1] < 1e-6 or s_svd[2] > 1e-6 * s_svd[0]:
            return None
        factors = _rank1_factors_from_2d_subspace(
            u_svd[:, 0].reshape(2, 2),
            u_svd[:, 1].reshape(2, 2),
            tol=1e-5,
        )
        if factors is None:
            return None
        base_l.append(factors[0])
        base_r.append(factors[1])

    # Check if (L2^H x L1^H x L0^H) U (R2^H x R1^H x R0^H) is diagonal
    l_kron = np.kron(np.kron(base_l[2], base_l[1]), base_l[0])
    r_kron = np.kron(np.kron(base_r[2], base_r[1]), base_r[0])
    diag_mat = l_kron.conj().T @ unitary @ r_kron.conj().T
    off_diag = np.linalg.norm(diag_mat - np.diag(np.diag(diag_mat)))
    if off_diag > 1e-6:
        return None

    raw_diag = np.diag(diag_mat)
    if np.max(np.abs(np.abs(raw_diag) - 1.0)) > 1e-6:
        return None

    swap_x = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    for mask in range(8):
        flips = [(mask >> w) & 1 for w in range(3)]
        # Permuted diagonal entries under bit flips (f2, f1, f0)
        perm_diag = np.empty(8, dtype=complex)
        for idx in range(8):
            src = idx ^ mask
            perm_diag[idx] = raw_diag[src]

        # Strip global phase + single-qubit diagonal phases using basis states 000, 001, 010, 100
        g0 = perm_diag[0]
        p0 = perm_diag[1] / g0
        p1 = perm_diag[2] / g0
        p2 = perm_diag[4] / g0

        residuals = np.empty(8, dtype=complex)
        for idx in range(8):
            b0 = idx & 1
            b1 = (idx >> 1) & 1
            b2 = (idx >> 2) & 1
            expected_1q = g0 * (p0 if b0 else 1.0) * (p1 if b1 else 1.0) * (p2 if b2 else 1.0)
            residuals[idx] = perm_diag[idx] / expected_1q

        # Check all 7 entries except |111> equal 1
        if np.max(np.abs(residuals[:7] - 1.0)) > 1e-6:
            continue
        alpha = canonicalize_phase(float(np.angle(residuals[7])))
        if abs(alpha) <= 1e-6:
            continue

        # Build exact wrappers L_w, R_w absorbing flips, global phase, and 1q diagonal phases
        l_out: list[np.ndarray] = []
        r_out: list[np.ndarray] = []
        wire_phases = [p0, p1, p2]
        for w in range(3):
            lw = base_l[w] @ (swap_x if flips[w] else np.eye(2))
            rw = (swap_x if flips[w] else np.eye(2)) @ base_r[w]
            diag_w = np.diag([1.0 + 0j, wire_phases[w]])
            if w == 0:
                diag_w = g0 * diag_w
            lw = lw @ diag_w
            l_out.append(lw)
            r_out.append(rw)

        ccp_diag = np.ones(8, dtype=complex)
        ccp_diag[7] = np.exp(1j * alpha)
        reconstructed = (
            np.kron(np.kron(l_out[2], l_out[1]), l_out[0])
            @ np.diag(ccp_diag)
            @ np.kron(np.kron(r_out[2], r_out[1]), r_out[0])
        )
        if np.linalg.norm(reconstructed - unitary) <= tol:
            return (
                alpha,
                (l_out[0], l_out[1], l_out[2]),
                (r_out[0], r_out[1], r_out[2]),
            )

    return None


def _extract_contiguous_3q_block(
    qc: QuantumCircuit,
    start_idx: int,
    target_triple: frozenset[int],
    max_two_qubit_gates: int,
    consumed: set[int],
) -> tuple[list[int], int]:
    """Greedily collect a maximal contiguous subcircuit on ``target_triple`` from ``start_idx``.

    Returns ``(indices_in_block, two_qubit_gate_count)``. Stops as soon as any wire
    in ``target_triple`` interacts with a qubit outside ``target_triple`` or hits a
    previously consumed instruction. Instructions completely disjoint from
    ``target_triple`` are skipped safely without breaking contiguity.
    """
    block_indices: list[int] = []
    blocked_wires: set[int] = set()
    two_q_count = 0

    for idx in range(start_idx, len(qc.data)):
        inst = qc.data[idx]
        wires = [qc.find_bit(qb).index for qb in inst.qubits]
        wire_set = set(wires)
        if wire_set.isdisjoint(target_triple):
            continue
        if idx in consumed or not wire_set.issubset(target_triple) or not wire_set.isdisjoint(blocked_wires):
            blocked_wires.update(wire_set & target_triple)
            if blocked_wires == target_triple:
                break
            continue
        if len(wires) == 2 and two_q_count >= max_two_qubit_gates:
            break
        block_indices.append(idx)
        if len(wires) == 2:
            two_q_count += 1
    return block_indices, two_q_count


def _prefix_block_unitary(
    qc: QuantumCircuit,
    indices: Sequence[int],
    ordered_triple: tuple[int, int, int],
) -> np.ndarray:
    """Compute the 8x8 Qiskit-ordered unitary of ``indices`` on ``ordered_triple``."""
    local_map = {q: i for i, q in enumerate(ordered_triple)}
    sub = QuantumCircuit(3)
    for idx in indices:
        inst = qc.data[idx]
        mapped = [local_map[qc.find_bit(qb).index] for qb in inst.qubits]
        sub.append(inst.operation, mapped)
    return Operator(sub).data


def _as_lowered_candidate(
    qc: QuantumCircuit,
    indices: Sequence[int],
    triple: tuple[int, int, int],
) -> CandidateDecomposition:
    """Candidate that keeps a lifted window exactly as lowered (its own 2q QPD weights)."""
    weights: dict[tuple[int, int], float] = {}
    for idx in indices:
        inst = qc.data[idx]
        if len(inst.qubits) != 2:
            continue
        u, v = (qc.find_bit(qb).index for qb in inst.qubits)
        key = _edge_key(u, v)
        weights[key] = weights.get(key, 0.0) + two_qubit_qpd_log_cost(inst.operation)
    return CandidateDecomposition(
        candidate_id="as_lowered",
        kind="2q_lowering",
        edge_log_weights=tuple(sorted(weights.items())),
        ancillas_required=0,
        permutation=triple,
        strategy="as_lowered",
        description="Original lowered window kept verbatim (no re-decomposition)",
    )


@dataclass(frozen=True)
class RACFCircuitStructure:
    """Extracted background 2-qubit weights, multi-qubit decision gates, and reconstruction timeline."""

    work_circuit: QuantumCircuit
    background_edge_weights: dict[tuple[int, int], float]
    multi_qubit_gates: tuple[MultiQubitGateSpec, ...]
    timeline: tuple[tuple[str, int], ...]

    @property
    def num_qubits(self) -> int:
        return self.work_circuit.num_qubits


def extract_racf_structure(
    circuit: QuantumCircuit,
    *,
    direct_cut_mode: DirectCutMode = "schumann",
    lift_lowered_3q: bool = True,
    consolidate_background_2q: bool = True,
    verify_tol: float = 1e-8,
    include_as_lowered: bool = True,
) -> RACFCircuitStructure:
    """Decompose a circuit into fixed 2-qubit background weights and multi-qubit decision gates.

    Works seamlessly on both:
    1. Native pre-lowering circuits containing explicit 3+/4+ qubit gates (CCX, CCZ, CCP, C3P, MCZ, MCX).
    2. Already-lowered circuits (e.g., Theorem 1 SW counterexamples or post-opt3 consolidated
       circuits) when ``lift_lowered_3q=True``, certifying every lifted 3-qubit block to
       Frobenius error ``<= verify_tol``.

    With ``include_as_lowered=True`` (default) every lifted gate also keeps its original lowered
    window as an ``as_lowered`` candidate, so lifting can never increase the optimum relative to
    scoring the same lowered circuit without lifting (monotone dominance on lowered inputs).
    """
    has_native_mq = any(len(inst.qubits) >= 3 for inst in circuit.data)
    work_qc = circuit
    if not has_native_mq and consolidate_background_2q:
        work_qc = PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]).run(circuit)

    consumed: set[int] = set()
    mq_specs: list[MultiQubitGateSpec] = []
    anchor_to_mq: dict[int, int] = {}

    # Pass 1: Extract explicit native multi-qubit instructions (arity >= 3)
    for idx, inst in enumerate(work_qc.data):
        if len(inst.qubits) < 3:
            continue
        wires = tuple(work_qc.find_bit(qb).index for qb in inst.qubits)
        classified = classify_multi_qubit_instruction(inst.operation, wires)
        if classified is None:
            continue
        gate_kind, alpha, target_local = classified
        gate_idx = len(mq_specs)
        cands = build_candidates_for_gate(
            gate_kind,
            wires,
            alpha,
            direct_cut_mode=direct_cut_mode,
            target_local_index=target_local,
        )
        mq_specs.append(
            MultiQubitGateSpec(
                gate_index=gate_idx,
                gate_kind=gate_kind,
                qubits=wires,
                alpha=alpha,
                target_local_index=target_local,
                source_instruction_indices=(idx,),
                lifted=False,
                candidates=cands,
            )
        )
        consumed.add(idx)
        anchor_to_mq[idx] = gate_idx

    # Pass 2: Certified 3-qubit pattern lifting on remaining lowered 2-qubit gates
    if lift_lowered_3q:
        n_inst = len(work_qc.data)
        for start_idx in range(n_inst):
            if start_idx in consumed:
                continue
            inst0 = work_qc.data[start_idx]
            if len(inst0.qubits) != 2:
                continue
            w0 = tuple(work_qc.find_bit(qb).index for qb in inst0.qubits)
            # Find candidate third wire from the next few overlapping 2q gates
            third_wires: list[int] = []
            for probe_idx in range(start_idx + 1, min(n_inst, start_idx + 25)):
                if probe_idx in consumed:
                    continue
                p_inst = work_qc.data[probe_idx]
                if len(p_inst.qubits) != 2:
                    continue
                pw = [work_qc.find_bit(qb).index for qb in p_inst.qubits]
                shared = set(pw) & set(w0)
                if len(shared) == 1:
                    other = (set(pw) - set(w0)).pop()
                    if other not in third_wires:
                        third_wires.append(other)
            matched = False
            for third in third_wires:
                triple = tuple(sorted((*w0, third)))
                triple_set = frozenset(triple)
                block_indices, two_q_count = _extract_contiguous_3q_block(
                    work_qc, start_idx, triple_set, max_two_qubit_gates=8, consumed=consumed
                )
                if two_q_count < 4:
                    continue
                # Test prefixes ending on a 2-qubit gate with 4..8 two-qubit gates
                # Prefer the exact 5-gate SW window or minimal verified 4..8 window
                two_q_positions = [
                    pos for pos, b_idx in enumerate(block_indices)
                    if len(work_qc.data[b_idx].qubits) == 2
                ]
                # Try longest valid prefix first (captures trailing 1q gates belonging to the block)
                candidate_cuts = []
                for k_2q in range(len(two_q_positions), 3, -1):
                    end_pos = two_q_positions[k_2q - 1]
                    # Extend through immediately following 1q gates in block_indices before next 2q
                    next_2q_pos = two_q_positions[k_2q] if k_2q < len(two_q_positions) else len(block_indices)
                    candidate_cuts.append(block_indices[:next_2q_pos])
                    if next_2q_pos != end_pos + 1:
                        candidate_cuts.append(block_indices[: end_pos + 1])

                for sub_indices in candidate_cuts:
                    sub_two_q = [i for i in sub_indices if len(work_qc.data[i].qubits) == 2]
                    touched_pairs = {
                        _edge_key(*(work_qc.find_bit(qb).index for qb in work_qc.data[i].qubits))
                        for i in sub_two_q
                    }
                    if len(touched_pairs) < 2:
                        continue
                    u_mat = _prefix_block_unitary(work_qc, sub_indices, triple)
                    identified = identify_local_ccp(u_mat, tol=verify_tol)
                    if identified is None:
                        continue
                    alpha, l_mats, r_mats = identified
                    gate_kind_lifted: Literal["ccz", "ccp"] = "ccz" if is_pi_phase(alpha) else "ccp"
                    gate_idx = len(mq_specs)
                    cands = build_candidates_for_gate(
                        gate_kind_lifted,
                        triple,
                        alpha,
                        direct_cut_mode=direct_cut_mode,
                        target_local_index=None,
                    )
                    if include_as_lowered:
                        cands = (_as_lowered_candidate(work_qc, sub_indices, triple), *cands)
                    mq_specs.append(
                        MultiQubitGateSpec(
                            gate_index=gate_idx,
                            gate_kind=gate_kind_lifted,
                            qubits=triple,
                            alpha=alpha,
                            target_local_index=None,
                            left_1q=l_mats,
                            right_1q=r_mats,
                            source_instruction_indices=tuple(sub_indices),
                            lifted=True,
                            candidates=cands,
                        )
                    )
                    consumed.update(sub_indices)
                    anchor_to_mq[sub_indices[0]] = gate_idx
                    matched = True
                    break
                if matched:
                    break

    # Pass 3: Consolidate background 2-qubit gates if circuit had native MQ gates
    # (consolidate each maximal segment between multi-qubit barriers cleanly via DAG)
    background_weights: dict[tuple[int, int], float] = {}
    timeline: list[tuple[str, int]] = []

    if has_native_mq and consolidate_background_2q:
        # Build a temporary circuit with multi-qubit barriers so Collect2qBlocks never crosses MQ gates
        bg_qc = QuantumCircuit(work_qc.num_qubits)
        for idx, inst in enumerate(work_qc.data):
            if idx in anchor_to_mq:
                spec = mq_specs[anchor_to_mq[idx]]
                bg_qc.barrier(*spec.qubits)
                timeline.append(("mq", spec.gate_index))
            elif idx in consumed:
                continue
            else:
                wires = [work_qc.find_bit(qb).index for qb in inst.qubits]
                if len(wires) > 2:
                    # Unclassified multi-qubit gate: decompose before scoring
                    sub = QuantumCircuit(len(wires))
                    sub.append(inst.operation, list(range(len(wires))))
                    lowered = sub.decompose()
                    while any(len(s_inst.qubits) > 2 for s_inst in lowered.data):
                        lowered = lowered.decompose()
                    for s_inst in lowered.data:
                        s_wires = [wires[lowered.find_bit(qb).index] for qb in s_inst.qubits]
                        bg_qc.append(s_inst.operation, s_wires)
                else:
                    bg_qc.append(inst.operation, wires)
                timeline.append(("inst", idx))
        bg_consolidated = PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]).run(bg_qc)
        for inst in bg_consolidated.data:
            if inst.operation.name == "barrier" or len(inst.qubits) != 2:
                continue
            i0 = bg_consolidated.find_bit(inst.qubits[0]).index
            i1 = bg_consolidated.find_bit(inst.qubits[1]).index
            ek = _edge_key(i0, i1)
            background_weights[ek] = background_weights.get(ek, 0.0) + two_qubit_qpd_log_cost(inst.operation)
    else:
        for idx, inst in enumerate(work_qc.data):
            if idx in anchor_to_mq:
                timeline.append(("mq", anchor_to_mq[idx]))
            elif idx in consumed:
                continue
            else:
                timeline.append(("inst", idx))
                if len(inst.qubits) == 2:
                    i0 = work_qc.find_bit(inst.qubits[0]).index
                    i1 = work_qc.find_bit(inst.qubits[1]).index
                    ek = _edge_key(i0, i1)
                    background_weights[ek] = background_weights.get(ek, 0.0) + two_qubit_qpd_log_cost(inst.operation)

    return RACFCircuitStructure(
        work_circuit=work_qc,
        background_edge_weights=background_weights,
        multi_qubit_gates=tuple(mq_specs),
        timeline=tuple(timeline),
    )
