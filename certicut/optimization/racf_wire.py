"""RACF with wire cuts: decomposition, gate cuts and wire cuts chosen in one MIP.

A wire that carries T multi-qubit operations is split into T segments, one per operation. Every
segment gets its own fragment. Two consecutive segments in different fragments mean a wire cut at
that point, with overhead ``wire_overhead`` (16 for local operations, 9 with classical communication).
The segments are the nodes of an ordinary RACF problem in which a wire cut is an edge, so the solver of
``racf`` applies. Only the width changes: consecutive segments in one fragment share a device qubit,
and a segment that starts after a wire cut needs a fresh one. Qubits are not reused, which is also the
width model of Qiskit's cut finder. Cuts inside a two-qubit block or a multi-qubit gate are not considered.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from math import log
from typing import Sequence

from qiskit import QuantumCircuit
from qiskit.circuit.library import Barrier
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import Collect2qBlocks, ConsolidateBlocks

from certicut.costs.multi_qubit import (
    DirectCutMode,
    RACFCircuitStructure,
    _edge_key,
    extract_racf_structure,
    two_qubit_qpd_log_cost,
)
from certicut.optimization.racf import RACFResult, solve_racf_from_structure

LO_WIRE_OVERHEAD = 16.0


@dataclass(frozen=True)
class WireCutResult:
    """Best joint plan; ``segments[node] = (wire, position)``. Check ``optimal`` after a time limit."""

    racf: RACFResult
    segments: tuple[tuple[int, int], ...]
    wire_cuts: tuple[tuple[int, int], ...]  # (wire, position of the segment before the cut)
    widths: tuple[int, ...]

    @property
    def log_cost(self) -> float | None:
        return self.racf.objective_log_cost

    @property
    def optimal(self) -> bool:
        return self.racf.certificate is not None and self.racf.certificate.proven_optimal


def _operations(structure: RACFCircuitStructure) -> list[tuple[str, tuple[int, ...], float | int]]:
    """Time-ordered ("block", wires, log-cost) and ("mq", wires, gate index) entries."""
    circuit = structure.work_circuit
    marked = QuantumCircuit(circuit.num_qubits)
    for kind, idx in structure.timeline:
        if kind == "mq":
            wires = structure.multi_qubit_gates[idx].qubits
            marked.append(Barrier(len(wires), label=f"mq{idx}"), wires)
        else:
            inst = circuit.data[idx]
            wires = [circuit.find_bit(q).index for q in inst.qubits]
            if len(wires) > 2:
                raise ValueError(f"gate '{inst.operation.name}' has no candidate decompositions")
            if inst.operation.name != "barrier":
                marked.append(inst.operation, wires)
    marked = PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]).run(marked)
    out: list[tuple[str, tuple[int, ...], float | int]] = []
    for inst in marked.data:
        wires = tuple(marked.find_bit(q).index for q in inst.qubits)
        if inst.operation.name == "barrier":
            gate = int(inst.operation.label.removeprefix("mq"))
            out.append(("mq", structure.multi_qubit_gates[gate].qubits, gate))
        elif len(wires) == 2:
            cost = two_qubit_qpd_log_cost(inst.operation)
            if cost > 1e-12:
                out.append(("block", wires, cost))
    return out


def segment_structure(
    structure: RACFCircuitStructure, wire_overhead: float = LO_WIRE_OVERHEAD
) -> tuple[RACFCircuitStructure, tuple[tuple[int, int], ...]]:
    """RACF problem on wire segments, and the (wire, position) of every node."""
    if wire_overhead <= 1.0:
        raise ValueError("wire_overhead must exceed 1")
    segments: list[tuple[int, int]] = []
    last: dict[int, int] = {}
    links: list[tuple[int, int]] = []
    weights: dict[tuple[int, int], float] = {}
    gates = {}

    def advance(wire: int) -> int:
        node = len(segments)
        segments.append((wire, segments[last[wire]][1] + 1 if wire in last else 0))
        if wire in last:
            links.append((last[wire], node))
        last[wire] = node
        return node

    for kind, wires, value in _operations(structure):
        nodes = {w: advance(w) for w in wires}
        if kind == "block":
            weights[_edge_key(*nodes.values())] = float(value)
            continue
        spec = structure.multi_qubit_gates[int(value)]
        gates[spec.gate_index] = replace(
            spec,
            qubits=tuple(nodes[q] for q in spec.qubits),
            candidates=tuple(
                replace(
                    cand,
                    edge_log_weights=tuple((_edge_key(nodes[u], nodes[v]), w) for (u, v), w in cand.edge_log_weights),
                    permutation=tuple(nodes[q] for q in cand.permutation),
                )
                for cand in spec.candidates
            ),
        )
    for wire in range(structure.num_qubits):  # an idle wire still occupies one device qubit
        if wire not in last:
            advance(wire)
    for link in links:
        weights[link] = log(wire_overhead)
    expanded = RACFCircuitStructure(
        work_circuit=QuantumCircuit(len(segments)),
        background_edge_weights=weights,
        multi_qubit_gates=tuple(gates[i] for i in sorted(gates)),
        timeline=(),
        wire_links=tuple(links),
    )
    return expanded, tuple(segments)


def fragment_widths(structure: RACFCircuitStructure, partition: Sequence[int], num_fragments: int) -> tuple[int, ...]:
    widths = [list(partition).count(k) for k in range(num_fragments)]
    for u, v in structure.wire_links:
        if partition[u] == partition[v]:
            widths[partition[u]] -= 1
    return tuple(widths)


def solve_racf_with_wire_cuts(
    circuit: QuantumCircuit,
    *,
    num_fragments: int,
    max_width: int,
    direct_cut_mode: DirectCutMode = "ufrecht",
    wire_overhead: float = LO_WIRE_OVERHEAD,
    count_ancillas_in_capacity: bool = True,
    lift_lowered_3q: bool = True,
    time_limit_s: float | None = None,
    objective_limit: float | None = None,
) -> WireCutResult:
    """Exact joint optimum over at most ``num_fragments`` fragments of width at most ``max_width``."""
    structure = extract_racf_structure(circuit, direct_cut_mode=direct_cut_mode, lift_lowered_3q=lift_lowered_3q)
    expanded, segments = segment_structure(structure, wire_overhead)
    result = solve_racf_from_structure(
        expanded,
        num_fragments=num_fragments,
        lower_capacities=(0,) * num_fragments,
        upper_capacities=(max_width,) * num_fragments,
        direct_cut_mode=direct_cut_mode,
        time_limit_s=time_limit_s,
        objective_limit=objective_limit,
        build_realized=False,
        count_ancillas_in_capacity=count_ancillas_in_capacity,
    )
    if result.partition is None:
        return WireCutResult(result, segments, (), ())
    cuts = tuple(segments[u] for u, v in expanded.wire_links if result.partition[u] != result.partition[v])
    return WireCutResult(result, segments, cuts, fragment_widths(expanded, result.partition, num_fragments))
