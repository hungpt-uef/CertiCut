"""RACF with wire cuts, against exhaustive enumeration and against the gate-only MIP."""

from __future__ import annotations

import math
from itertools import product

import pytest
from qiskit import QuantumCircuit

from certicut.costs.multi_qubit import extract_racf_structure
from certicut.optimization.racf import solve_racf
from certicut.optimization.racf_wire import (
    _operations,
    fragment_widths,
    segment_structure,
    solve_racf_with_wire_cuts,
)


def _enumerate(circuit: QuantumCircuit, k: int, width: int, mode: str, overhead: float = 16.0) -> float:
    """Independent optimum: every assignment of wire segments to fragments, cheapest candidate per gate."""
    structure = extract_racf_structure(circuit, direct_cut_mode=mode)
    ops = _operations(structure)
    segments = {}  # (operation, wire) -> index
    chains: dict[int, list[int]] = {w: [] for w in range(circuit.num_qubits)}
    for i, (_, wires, _) in enumerate(ops):
        for w in wires:
            segments[i, w] = len(segments)
            chains[w].append(segments[i, w])
    count = len(segments)
    for w in chains:
        if not chains[w]:
            chains[w].append(count)
            count += 1
    best = math.inf
    for label in product(range(k), repeat=count):
        used, cost = [0] * k, 0.0
        for chain in chains.values():
            used[label[chain[0]]] += 1
            for u, v in zip(chain, chain[1:]):
                if label[u] != label[v]:
                    used[label[v]] += 1
                    cost += math.log(overhead)
        if max(used) > width or cost >= best:
            continue
        for i, (kind, wires, value) in enumerate(ops):
            side = {w: label[segments[i, w]] for w in wires}
            if len(set(side.values())) == 1:
                continue
            if kind == "block":
                cost += value
                continue
            options = []
            for cand in structure.multi_qubit_gates[value].candidates:
                if cand.kind == "2q_lowering":
                    options.append(sum(c for (u, v), c in cand.edge_log_weights if side[u] != side[v]))
                else:
                    held = tuple(list(side.values()).count(f) for f in range(k))
                    direct = cand.direct_log_cost(tuple(h for h in held if h))
                    if direct is not None:
                        options.append(direct)
            cost += min(options)
        best = min(best, cost)
    return best


def _swap_like() -> QuantumCircuit:
    """Qubit 1 works with qubit 0 first and with qubits 2, 3 later: one wire cut is the cheapest plan."""
    qc = QuantumCircuit(4)
    qc.cx(0, 1)
    qc.ry(0.4, 1)
    qc.cx(1, 0)
    qc.ccx(1, 2, 3)
    qc.rx(0.3, 2)
    qc.ccx(3, 2, 1)
    return qc


def _mixed() -> QuantumCircuit:
    qc = QuantumCircuit(4)
    qc.rzz(0.7, 0, 1)
    qc.ccz(0, 1, 2)
    qc.rx(0.3, 1)
    qc.rzz(0.4, 1, 3)
    return qc


@pytest.mark.parametrize("build", [_swap_like, _mixed])
@pytest.mark.parametrize(("k", "width", "mode"), [(2, 3, "ufrecht"), (3, 2, "none"), (2, 3, "none"), (3, 2, "ufrecht")])
def test_matches_enumeration(build, k: int, width: int, mode: str) -> None:
    circuit = build()
    result = solve_racf_with_wire_cuts(circuit, num_fragments=k, max_width=width, direct_cut_mode=mode)
    expected = _enumerate(circuit, k, width, mode)
    if math.isinf(expected):
        assert result.log_cost is None
    else:
        assert result.log_cost == pytest.approx(expected, abs=1e-6)
        assert max(result.widths) <= width


def test_finds_a_wire_cut_that_beats_gate_cuts() -> None:
    circuit = _swap_like()
    result = solve_racf_with_wire_cuts(circuit, num_fragments=2, max_width=3)
    gate_only = solve_racf(circuit, num_fragments=2, lower_capacities=(1, 1), upper_capacities=(3, 3), direct_cut_mode="ufrecht")
    assert result.wire_cuts == ((1, 0),)
    assert result.racf.gamma == pytest.approx(16.0)
    assert gate_only.gamma > 16.0


def test_expensive_wire_cuts_give_the_gate_only_optimum() -> None:
    circuit = _mixed()
    result = solve_racf_with_wire_cuts(circuit, num_fragments=2, max_width=2, wire_overhead=1e6)
    gate_only = solve_racf(circuit, num_fragments=2, direct_cut_mode="ufrecht")
    assert result.wire_cuts == ()
    assert result.log_cost == pytest.approx(gate_only.objective_log_cost, abs=1e-6)


def test_objective_limit_below_the_optimum_leaves_no_plan() -> None:
    best = solve_racf_with_wire_cuts(_swap_like(), num_fragments=2, max_width=3)
    assert best.optimal
    below = solve_racf_with_wire_cuts(_swap_like(), num_fragments=2, max_width=3, objective_limit=best.log_cost - 1e-4)
    assert below.log_cost is None and below.racf.status == "infeasible"
    for circuit in (_swap_like(), _mixed()):  # SCIP may store plans above the limit; they must not be returned
        for gap in (0.01, 0.5, 2.0):
            optimum = solve_racf_with_wire_cuts(circuit, num_fragments=3, max_width=3).log_cost
            cut = solve_racf_with_wire_cuts(circuit, num_fragments=3, max_width=3, objective_limit=optimum - gap)
            assert cut.log_cost is None and cut.racf.status == "infeasible"
    above = solve_racf_with_wire_cuts(_swap_like(), num_fragments=2, max_width=3, objective_limit=best.log_cost + 1e-4)
    assert above.log_cost == pytest.approx(best.log_cost, abs=1e-6)


def test_objective_limit_hides_worse_stored_solutions() -> None:
    from qiskit.circuit.library import CCXGate

    circuit = QuantumCircuit(5)
    for wires in ((0, 1, 2), (2, 3, 4), (0, 1, 2), (1, 2, 3)):
        circuit.append(CCXGate(), wires)
    for mode in ("none", "ufrecht", "schumann"):
        best = solve_racf_with_wire_cuts(circuit, num_fragments=3, max_width=3, direct_cut_mode=mode)
        cut = solve_racf_with_wire_cuts(circuit, num_fragments=3, max_width=3, direct_cut_mode=mode, objective_limit=best.log_cost - 1e-6)
        assert cut.log_cost is None and cut.racf.status == "infeasible"


def test_width_counts_segments_that_start_after_a_cut() -> None:
    structure, segments = segment_structure(extract_racf_structure(_swap_like(), direct_cut_mode="none"))
    assert [segments[u][0] for u, v in structure.wire_links] == [segments[v][0] for u, v in structure.wire_links]
    assert fragment_widths(structure, [0] * len(segments), 2) == (4, 0)
    with pytest.raises(ValueError):
        segment_structure(extract_racf_structure(_mixed()), wire_overhead=1.0)
