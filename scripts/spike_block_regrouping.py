"""Reproducible research spike; does not alter canonical experiment data.
Run with the project's Python environment. Outputs checkpoints after every case.
"""
from __future__ import annotations
import json
import sys
import time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from qiskit import QuantumCircuit, transpile
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import Collect2qBlocks, ConsolidateBlocks
from qiskit_addon_cutting.qpd import QPDBasis
from certicut.circuits.ingestion import ingest_mqt_pair
from run_e12_representation_placement_regret import (
    _enumerate_partitions_general, _verify_unitary_equivalence,
    build_interaction_graph, graph_partition_objective,
)

OUT = ROOT / 'results/upgrade_2026/block_regrouping_spike.json'
TOL = 1e-8


def consolidate(circuit):
    return PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]).run(circuit)


def describe(circuit):
    blocks = []
    for inst in circuit.data:
        if len(inst.qubits) == 2:
            blocks.append({'name': inst.operation.name,
                          'wires': [circuit.find_bit(q).index for q in inst.qubits],
                          'overhead': float(QPDBasis.from_instruction(inst.operation).overhead)})
    edges = {}
    for block in blocks:
        edge = tuple(sorted(block['wires']))
        edges[edge] = edges.get(edge, 0.0) + float(np.log(block['overhead']))
    return edges, blocks


def compare(a, b):
    ia = np.flatnonzero(a <= a.min() + TOL)
    ib = np.flatnonzero(b <= b.min() + TOL)
    return {'J_a': float(a.min()), 'J_b': float(b.min()),
            'argmin_a': ia.tolist(), 'argmin_b': ib.tolist(),
            'overlap': len(set(ia) & set(ib)),
            'delta_min_a_to_b': float(b[ia].min() - b.min()),
            'delta_max_a_to_b': float(b[ia].max() - b.min()),
            'delta_first_a_to_b': float(b[ia[0]] - b.min()),
            'delta_min_b_to_a': float(a[ib].min() - a.min()),
            'delta_max_b_to_a': float(a[ib].max() - a.min()),
            'edge_objectives_equal': bool(np.max(np.abs(a-b)) < TOL)}


def evaluate(name, cx, native, k=2, verify=True):
    started = time.perf_counter()
    circuits = {'cx': cx, 'native': native, 'cx_grouped': consolidate(cx),
                'native_grouped': consolidate(native)}
    partitions = _enumerate_partitions_general(cx.num_qubits, k)
    scores, details, checks = {}, {}, {}
    for key, circuit in circuits.items():
        graph, blocks = describe(circuit)
        scores[key] = np.array([sum(w for (u, v), w in graph.items() if p[u] != p[v]) for p in partitions])
        if key in ('cx', 'native'):
            reference = build_interaction_graph(circuit, cost_model='qiskit_qpd')
            assert all(abs(scores[key][i] - graph_partition_objective(reference, p)) < TOL for i, p in enumerate(partitions))
        details[key] = {'blocks': blocks, 'scores': scores[key].tolist(),
                        'edges': [[u, v, w] for (u, v), w in graph.items()]}
    if verify:
        for source in ('cx', 'native'):
            checks[source] = _verify_unitary_equivalence(circuits[source], circuits[source+'_grouped'])
            assert checks[source]['unitary_equivalence'] is True, checks[source]
        checks['pair'] = _verify_unitary_equivalence(cx, native)
        assert checks['pair']['unitary_equivalence'] is True, checks['pair']
    increases = {key: int(np.sum(scores[key+'_grouped'] > scores[key]+TOL)) for key in ('cx', 'native')}
    return {'name': name, 'n': cx.num_qubits, 'K': k, 'partitions': [list(p) for p in partitions],
            'raw': compare(scores['cx'], scores['native']),
            'grouped': compare(scores['cx_grouped'], scores['native_grouped']),
            'nonincrease_violations': increases, 'verification': checks,
            'details': details, 'seconds': time.perf_counter()-started}


def main():
    payload = {'protocol': 'Collect2qBlocks; ConsolidateBlocks(force_consolidate=True); Qiskit library QPD costs, not an assumed optimality certificate',
               'tolerance': TOL, 'records': [], 'errors': []}
    if OUT.exists():
        payload = json.loads(OUT.read_text(encoding='utf-8'))
        payload['errors'] = []
    OUT.parent.mkdir(parents=True, exist_ok=True)
    def save():
        OUT.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding='utf-8')
    def run(name, a, b, k=2):
        if any(r['name'] == name and r['K'] == k for r in payload['records']):
            return
        try:
            r = evaluate(name, a, b, k)
            payload['records'].append(r)
            print(name, k, 'raw', r['raw']['delta_min_b_to_a'], 'grouped', r['grouped']['delta_min_b_to_a'], 'overlap', r['grouped']['overlap'], flush=True)
        except Exception as exc:
            payload['errors'].append({'name': name, 'K': k, 'error': repr(exc)})
            print(name, repr(exc), flush=True)
        save()
    for family in ('qpeexact', 'qft', 'qaoa', 'grover'):
        for n in ((6, 10) if family == 'grover' else (4, 6, 8, 10, 14)):
            pair = ingest_mqt_pair(family, n)
            for k in ((2, 3) if n in (6, 14) and family != 'grover' else (2,)):
                run(f'{family}_{n}', pair['cx_normalized'][0], pair['native_qpd'][0], k)
    # Four-qubit analytic witness: edge 01 is expanded, 12 is CX, 23 stays RZZ.
    for t in range(1, 16):
        theta = t*np.pi/32
        native = QuantumCircuit(4)
        native.rzz(theta, 0, 1); native.cx(1, 2); native.rzz(np.pi/16, 2, 3)
        expanded = QuantumCircuit(4)
        expanded.cx(0, 1); expanded.rz(theta, 1); expanded.cx(0, 1)
        expanded.cx(1, 2); expanded.rzz(np.pi/16, 2, 3)
        run(f'analytic_theta_{t}_pi_over_32', expanded, native)
    # Parameterized phase estimation: not labelled QPE-exact.
    from qiskit.circuit.library import QFTGate
    for t in range(1, 16):
        native = QuantumCircuit(6)
        native.x(5)
        for q in range(5):
            native.h(q); native.cp(2*np.pi*t/32 * 2**q, q, 5)
        native.compose(QFTGate(5).inverse().definition, range(5), inplace=True)
        # Expand the inverse-QFT container, retaining supported two-qubit gates.
        from certicut.circuits.ingestion import _decompose_to_two_qubits
        native = _decompose_to_two_qubits(native)
        cx = transpile(native, basis_gates=['rz', 'sx', 'x', 'cx'], optimization_level=1, seed_transpiler=0)
        run(f'phase_estimation_phi_{t}_over_32', cx, native)
    assert not payload['errors'], payload['errors']
    print(OUT, flush=True)


if __name__ == '__main__':
    main()
