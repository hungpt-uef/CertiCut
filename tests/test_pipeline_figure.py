"""Recompute the numbers printed in the first three figures of the paper."""

from __future__ import annotations

import math
import re
import sys
from pathlib import Path

import pytest
from qiskit import QuantumCircuit, transpile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from run_racf_benchmark import consolidate, lower_to_2q_opt3_consolidated, sw_ccp_circuit  # noqa: E402

from certicut.costs.chain_cut import chain_cut_gamma  # noqa: E402
from certicut.costs.multi_qubit import two_qubit_qpd_log_cost  # noqa: E402
from certicut.qiskit_bridge.zx_cut import chain_cut_terms  # noqa: E402

TEX = (ROOT / "paper" / "figures" / "fig_pipeline.tex").read_text(encoding="utf-8")
PARTITIONS = ((0, 0, 1, 1), (0, 1, 0, 1), (0, 1, 1, 0))


def block_costs(circuit: QuantumCircuit) -> list[tuple[tuple[int, int], float]]:
    out = []
    for item in circuit.data:
        if len(item.qubits) == 2:
            i, j = sorted(circuit.find_bit(q).index for q in item.qubits)
            out.append(((i, j), math.exp(two_qubit_qpd_log_cost(item.operation))))
    return out


def overheads(circuit: QuantumCircuit) -> list[float]:
    costs = block_costs(circuit)
    return [math.prod(r for (i, j), r in costs if p[i] != p[j]) for p in PARTITIONS]


def compiled() -> QuantumCircuit:
    circuit = QuantumCircuit(4)
    circuit.ccx(0, 1, 2)
    circuit.cx(2, 3)
    return lower_to_2q_opt3_consolidated(circuit)


def ordering(perm: tuple[int, int, int]) -> QuantumCircuit:
    circuit = QuantumCircuit(4)
    circuit.h(2)
    circuit.compose(sw_ccp_circuit(4, perm, math.pi), inplace=True)
    circuit.h(2)
    circuit.cx(2, 3)
    return consolidate(circuit)


def printed_rows() -> list[list[str]]:
    cells = re.findall(r"\\cell\{[\d.]+\}\{(-[\d.]+)\}\{\d+\}\{\w+\}\{((?:[^{}]|\{,\}|\\textbf\{(?:[^{}]|\{,\})*\})*)\}", TEX)
    rows: dict[str, list[str]] = {}
    for y, value in cells:
        rows.setdefault(y, []).append(value.replace("{,}", "").removeprefix(r"\textbf{").removesuffix("}"))
    return list(rows.values())


def test_table_of_joint_choices() -> None:
    chain = chain_cut_gamma(math.pi, 2, 1) ** 2
    direct = [[g, 9 * g, 9 * g] for g in (20.25, chain)]  # the CX gate is cut in the last two partitions
    expected = [overheads(compiled())] + [overheads(ordering(p)) for p in ((0, 1, 2), (1, 2, 0), (0, 2, 1))] + direct
    rows = printed_rows()
    assert [len(r) for r in rows] == [3] * 5 + [2]
    assert TEX.count("{12.52};") == 2 and f"{chain:.2f}" == "12.52"  # drawn as a separate label
    rows[-1].insert(0, "12.52")
    for row, values in zip(rows, expected):
        for text, value in zip(row, values):
            digits = len(text.partition(".")[2])
            assert float(text) == pytest.approx(value, abs=0.5 * 10**-digits + 1e-9)


def test_drawn_gates_match_the_circuits() -> None:
    """The two-qubit gates drawn in the first four rows act on the pairs of the real circuits, in order."""
    drawn: dict[float, list[tuple[float, tuple[int, int]]]] = {}
    for x, a, b in re.findall(r"\\mc[xp]\{([\d.]+)\}\{(-[\d.]+)\}\{(-[\d.]+)\}", TEX):
        row = min((-16.5, -27.5, -36.5, -45.5), key=lambda y: abs(y - (float(a) + float(b)) / 2))
        pair = tuple(sorted(round((row + 2.3 - float(v)) / 2.3) for v in (a, b)))
        drawn.setdefault(row, []).append((float(x), pair))
    circuit = QuantumCircuit(4)
    circuit.ccx(0, 1, 2)
    lowered = transpile(circuit, basis_gates=["rz", "sx", "x", "cx"], optimization_level=3, seed_transpiler=0, qubits_initially_zero=False)
    circuits = [lowered] + [sw_ccp_circuit(4, p, math.pi) for p in ((0, 1, 2), (1, 2, 0), (0, 2, 1))]
    for (_, gates), real in zip(sorted(drawn.items(), reverse=True), circuits, strict=True):
        pairs = [tuple(sorted(real.find_bit(q).index for q in g.qubits)) for g in real.data if len(g.qubits) == 2]
        assert [pair for _, pair in sorted(gates)] == pairs


def test_ratio_and_number_of_terms() -> None:
    assert "339\\texttimes" in TEX and "10 signed terms" in TEX
    assert round(min(overheads(compiled())) / chain_cut_gamma(math.pi, 2, 1) ** 2) == 339
    assert len(chain_cut_terms(math.pi, 2, 1)) == 10


def two_representations(name: str) -> tuple[str, list[QuantumCircuit]]:
    small = math.pi / 16
    if name == "fig_certicut_architecture":
        native, expanded = QuantumCircuit(4), QuantumCircuit(4)
        native.rzz(small, 0, 1)
        expanded.cx(0, 1)
        expanded.rz(small, 1)
        expanded.cx(0, 1)
        for circuit in (native, expanded):
            circuit.cx(1, 2)
            circuit.rzz(small, 2, 3)
        circuits = [native, expanded]
    else:
        circuits = []
        for perm in ((0, 1, 2), (1, 2, 0)):
            circuit = sw_ccp_circuit(4, perm, math.pi / 4)
            circuit.rzz(small, 2, 3)
            circuits.append(consolidate(circuit))
    return (ROOT / "paper" / "figures" / f"{name}.tex").read_text(encoding="utf-8"), circuits


@pytest.mark.parametrize("name", ["fig_certicut_architecture", "fig_ccp_counterexample"])
def test_figures_with_two_representations(name: str) -> None:
    tex, circuits = two_representations(name)
    column = {"130": 0, "151": 1, "172": 2}
    halves = tex[tex.index(r"\partitionheads") :].split(r"\node[anchor=west,font=\fs\bfseries] at (0,")[1:]
    best = []
    for half, circuit in zip(halves, circuits, strict=True):
        values = overheads(circuit)
        best.append(values.index(min(values)))
        value = r"\{((?:\\textbf\{)?[\d.]+(?:\{,\})?\d*)\}?\}\{([\d.]+)\}"
        cells = re.findall(r"\\cell\{(\d+)\}\{-\d+\}\{\d+\}\{\w+\}" + value, half)
        green = re.findall(r"\\best\{(\d+)\}\{-\d+\}" + value, half)
        assert len(cells) == 2 and [column[x] for x, _, _ in green] == best[-1:]
        for x, gamma, log_gamma in cells + green:
            gamma = gamma.replace("{,}", "").removeprefix(r"\textbf{")
            digits = len(gamma.partition(".")[2])
            assert float(gamma) == pytest.approx(values[column[x]], abs=0.5 * 10**-digits + 1e-9)
            assert float(log_gamma) == pytest.approx(math.log(values[column[x]]), abs=0.005 + 1e-9)
        # drawn edges: node pair, and the printed weights
        weights: dict[tuple[int, int], float] = {}
        for pair, cost in block_costs(circuit):
            weights[pair] = weights.get(pair, 0.0) + math.log(cost)
        edges = [tuple(sorted(map(int, e))) for e in re.findall(r"\\draw\[edge,line width=[\d.]+pt\] \(n(\d)\)--\(n(\d)\)", half)]
        assert sorted(edges) == sorted(weights)
        printed = [float(v) for v in re.findall(r" \{(\d\.\d\d)\};", half.split(r"\graphnode")[1].split(r"\cell")[0].split(r"\best")[0])]
        assert sorted(printed) == pytest.approx(sorted(weights.values()), abs=0.005 + 1e-9)
    ratios = sorted(overheads(c)[best[1 - i]] / min(overheads(c)) for i, c in enumerate(circuits))
    shown = sorted(float(v) for v in re.findall(r"\{([\d.]+)\\texttimes\\ worse\}", tex))
    assert shown == pytest.approx(ratios, rel=3e-3)
