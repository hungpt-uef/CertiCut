"""Natural benchmark circuits for RACF Phase 2 (hardware gate-set comparison).

Families:
- Heisenberg XXX Trotter evolution on a 2 x (n/2) ladder with seeded non-uniform couplings.
- Transverse-field Ising Trotter evolution on a 2 x (n/2) grid with seeded couplings/fields.
- Weighted MaxCut QAOA (p = 2, 3) on seeded random 3-regular graphs with *optimized* angles.
- Toffoli adders (Cuccaro CDKM and VBE ripple-carry) from the Qiskit circuit library.
- MQT Bench algorithm-level circuits containing native C^kX / multi-controlled gates.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit.library import CDKMRippleCarryAdder, VBERippleCarryAdder, get_standard_gate_name_mapping

_KEEP_GATES = set(get_standard_gate_name_mapping()) | {"mcx", "mcphase", "mcp"}
_DROP_OPS = {"measure", "barrier", "reset", "delay"}


def ladder_edges(n: int) -> list[tuple[int, int]]:
    """Edges of a 2 x (n/2) ladder: rungs (i, i + n/2) and rails (i, i+1) on each leg."""
    if n % 2 or n < 4:
        raise ValueError("ladder needs even n >= 4")
    half = n // 2
    edges = [(i, i + half) for i in range(half)]
    edges += [(i, i + 1) for i in range(half - 1)]
    edges += [(half + i, half + i + 1) for i in range(half - 1)]
    return edges


def heisenberg_ladder_trotter(n: int, *, steps: int = 2, dt: float = 0.25, seed: int = 0) -> QuantumCircuit:
    """First-order Trotterized XXX Heisenberg evolution with couplings J_e ~ U[0.5, 1.5]."""
    rng = np.random.default_rng(seed)
    edges = ladder_edges(n)
    couplings = rng.uniform(0.5, 1.5, len(edges))
    qc = QuantumCircuit(n)
    for q in range(0, n, 2):
        qc.x(q)  # Neel-like initial state
    for _ in range(steps):
        for (u, v), j in zip(edges, couplings):
            theta = 2.0 * j * dt
            qc.rxx(theta, u, v)
            qc.ryy(theta, u, v)
            qc.rzz(theta, u, v)
    return qc


def ising_grid_trotter(n: int, *, steps: int = 2, dt: float = 0.3, seed: int = 0) -> QuantumCircuit:
    """First-order Trotterized transverse-field Ising evolution on a 2 x (n/2) grid."""
    rng = np.random.default_rng(seed)
    edges = ladder_edges(n)
    couplings = rng.uniform(0.5, 1.5, len(edges))
    fields = rng.uniform(0.5, 1.5, n)
    qc = QuantumCircuit(n)
    qc.h(range(n))
    for _ in range(steps):
        for (u, v), j in zip(edges, couplings):
            qc.rzz(2.0 * j * dt, u, v)
        for q in range(n):
            qc.rx(2.0 * fields[q] * dt, q)
    return qc


def random_regular_weighted_graph(n: int, degree: int = 3, *, seed: int = 0) -> list[tuple[int, int, float]]:
    import networkx as nx

    graph = nx.random_regular_graph(degree, n, seed=seed)
    rng = np.random.default_rng(seed)
    return [(min(u, v), max(u, v), float(rng.uniform(0.5, 1.5))) for u, v in sorted(graph.edges())]


def two_community_weighted_graph(
    n: int, *, bridges: int = 2, seed: int = 0
) -> list[tuple[int, int, float]]:
    """Two seeded random 3-regular communities on n/2 nodes joined by ``bridges`` edges, w ~ U[0.5, 1.5]."""
    import networkx as nx

    if n % 2 or (n // 2) * 3 % 2:
        raise ValueError("need even n with 3 * n/2 even")
    half = n // 2
    rng = np.random.default_rng(seed)
    edges: list[tuple[int, int]] = []
    for offset, sub_seed in ((0, seed), (half, seed + 1)):
        g = nx.random_regular_graph(3, half, seed=sub_seed)
        edges += [(offset + min(u, v), offset + max(u, v)) for u, v in g.edges()]
    left = rng.permutation(half)[:bridges]
    right = half + rng.permutation(half)[:bridges]
    edges += [(int(a), int(b)) for a, b in zip(left, right)]
    return [(u, v, float(rng.uniform(0.5, 1.5))) for u, v in sorted(edges)]


def _qaoa_circuit(n: int, edges: list[tuple[int, int, float]], gammas, betas) -> QuantumCircuit:
    qc = QuantumCircuit(n)
    qc.h(range(n))
    for gamma, beta in zip(gammas, betas):
        for u, v, w in edges:
            qc.rzz(2.0 * gamma * w, u, v)
        for q in range(n):
            qc.rx(2.0 * beta, q)
    return qc


@dataclass(frozen=True)
class OptimizedQAOA:
    circuit: QuantumCircuit
    edges: tuple[tuple[int, int, float], ...]
    gammas: tuple[float, ...]
    betas: tuple[float, ...]
    expected_cut: float
    max_cut: float

    @property
    def approximation_ratio(self) -> float:
        return self.expected_cut / self.max_cut


def optimized_weighted_qaoa(
    n: int,
    p: int,
    *,
    seed: int = 0,
    maxiter: int = 400,
    graph: Literal["regular3", "two_community"] = "two_community",
) -> OptimizedQAOA:
    """Weighted MaxCut QAOA with angles optimized by COBYLA on exact statevector expectation."""
    from scipy.optimize import minimize
    from qiskit.quantum_info import Statevector

    edges = (
        two_community_weighted_graph(n, seed=seed)
        if graph == "two_community"
        else random_regular_weighted_graph(n, 3, seed=seed)
    )
    idx = np.arange(2**n)
    bits = (idx[:, None] >> np.arange(n)[None, :]) & 1
    cut_vals = np.zeros(2**n)
    for u, v, w in edges:
        cut_vals += w * (bits[:, u] != bits[:, v])

    def neg_expectation(x: np.ndarray) -> float:
        sv = Statevector(_qaoa_circuit(n, edges, x[:p], x[p:]))
        return -float(np.dot(np.abs(sv.data) ** 2, cut_vals))

    # Deterministic linear-ramp initialization (Zhou et al. 2020 style)
    x0 = np.concatenate([0.4 * np.arange(1, p + 1) / p, 0.4 * (1 - np.arange(1, p + 1) / (p + 1))])
    res = minimize(neg_expectation, x0, method="COBYLA", options={"maxiter": maxiter, "rhobeg": 0.2})
    gammas, betas = tuple(float(g) for g in res.x[:p]), tuple(float(b) for b in res.x[p:])
    return OptimizedQAOA(
        circuit=_qaoa_circuit(n, edges, gammas, betas),
        edges=tuple(edges),
        gammas=gammas,
        betas=betas,
        expected_cut=-float(res.fun),
        max_cut=float(cut_vals.max()),
    )


def cuccaro_adder(num_bits: int) -> QuantumCircuit:
    """Cuccaro/CDKM ripple-carry adder (half kind) decomposed to explicit CCX/CX gates."""
    return flatten_to_standard_gates(CDKMRippleCarryAdder(num_bits, kind="half"))


def vbe_adder(num_bits: int) -> QuantumCircuit:
    """Vedral-Barenco-Ekert ripple-carry adder (half kind) decomposed to explicit CCX/CX gates."""
    return flatten_to_standard_gates(VBERippleCarryAdder(num_bits, kind="half"))


def flatten_to_standard_gates(circuit: QuantumCircuit, *, max_rounds: int = 20) -> QuantumCircuit:
    """Remove measurements/barriers and decompose opaque composite gates until every
    operation is a Qiskit standard gate or a native multi-controlled X / phase gate."""
    work = QuantumCircuit(circuit.num_qubits)
    for inst in circuit.data:
        if inst.operation.name in _DROP_OPS:
            continue
        work.append(inst.operation, [circuit.find_bit(q).index for q in inst.qubits])
    for _ in range(max_rounds):
        pending = {inst.operation.name for inst in work.data if inst.operation.name not in _KEEP_GATES}
        if not pending:
            return work
        work = work.decompose(gates_to_decompose=sorted(pending))
    raise RuntimeError(f"could not flatten circuit; remaining ops: {pending}")


def mqt_bench_algorithm(name: str, num_qubits: int) -> QuantumCircuit:
    """Algorithm-level (pre-lowering) MQT Bench circuit flattened to standard + MCX gates."""
    from mqt.bench import BenchmarkLevel, get_benchmark

    qc = get_benchmark(name, BenchmarkLevel.ALG, num_qubits, random_parameters=False)
    return flatten_to_standard_gates(qc)


def multi_qubit_gate_histogram(circuit: QuantumCircuit) -> dict[str, int]:
    hist: dict[str, int] = {}
    for inst in circuit.data:
        if len(inst.qubits) >= 3:
            key = f"{inst.operation.name}{len(inst.qubits)}"
            hist[key] = hist.get(key, 0) + 1
    return hist


__all__ = [
    "OptimizedQAOA",
    "cuccaro_adder",
    "flatten_to_standard_gates",
    "heisenberg_ladder_trotter",
    "ising_grid_trotter",
    "ladder_edges",
    "mqt_bench_algorithm",
    "multi_qubit_gate_histogram",
    "optimized_weighted_qaoa",
    "random_regular_weighted_graph",
    "two_community_weighted_graph",
    "vbe_adder",
]
