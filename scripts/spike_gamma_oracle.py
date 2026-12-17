"""One-shot Weyl oracle audit. Run: .venv/Scripts/python.exe scripts/spike_gamma_oracle.py"""
import json
from importlib.metadata import version
import numpy as np
from qiskit.quantum_info import Operator
from qiskit.synthesis import TwoQubitWeylDecomposition
from qiskit.circuit.library import CXGate, SwapGate, RZZGate
import spike_block_regrouping as spike


def gamma_star(operation):
    w = TwoQubitWeylDecomposition(Operator(operation).data, fidelity=None)
    a, b, c = w.a, w.b, w.c
    ca, cb, cc = np.cos([a, b, c])
    sa, sb, sc = np.sin([a, b, c])
    u = np.array([ca*cb*cc+1j*sa*sb*sc,
                  ca*sb*sc+1j*sa*cb*cc,
                  sa*cb*sc+1j*ca*sb*cc,
                  sa*sb*cc+1j*ca*cb*sc])
    assert np.isclose(np.sum(abs(u)**2), 1)
    return float(2*np.sum(abs(u))**2-1)


def audit(name, cx, native, k=2):
    rows = {}
    for label, circuit in [('cx', cx), ('native', native),
                           ('cx_grouped', spike.consolidate(cx)),
                           ('native_grouped', spike.consolidate(native))]:
        count = mismatches = 0
        worst = None
        max_error = 0.0
        saved = reference[(name, k)]['details'][label]['blocks']
        for inst in circuit.data:
            if len(inst.qubits) != 2:
                continue
            library = float(spike.QPDBasis.from_instruction(inst.operation).kappa)
            oracle = gamma_star(inst.operation)
            wires = [circuit.find_bit(q).index for q in inst.qubits]
            assert wires == saved[count]['wires']
            assert np.isclose(library**2, saved[count]['overhead'], rtol=1e-8, atol=1e-8)
            error = abs(library-oracle)
            count += 1
            mismatches += int(not np.isclose(library, oracle, rtol=1e-8, atol=1e-8))
            if error > max_error:
                max_error = error
                worst = dict(instruction=count-1, wires=wires, gamma_qiskit=library, gamma_star=oracle)
        assert count == len(saved)
        rows[label] = dict(blocks=count, mismatches=mismatches, max_absolute_error=max_error, worst=worst)
    print(name, k, rows, flush=True)
    return dict(name=name, K=k, variants=rows,
                raw={'delta_min_b_to_a': None},
                grouped={'delta_min_b_to_a': None, 'overlap': None})


if __name__ == '__main__':
    for gate, expected in [(CXGate(), 3), (SwapGate(), 7), (RZZGate(.1), 1+2*abs(np.sin(.1))), (RZZGate(0), 1)]:
        assert np.isclose(gamma_star(gate), expected, atol=1e-12)
    reference = {(r['name'], r['K']): r for r in json.loads(spike.OUT.read_text())['records']}
    assert len(reference) == 53
    # ponytail: reuse the spike's case generator; no new benchmark framework.
    spike.OUT = spike.ROOT/'results/upgrade_2026/gamma_oracle_audit.json'
    if spike.OUT.exists():
        # spike.main() resumes from an existing file; a rerun must start from scratch.
        print(f'regenerating {spike.OUT} (previous copy is in git)', flush=True)
        spike.OUT.unlink()
    spike.evaluate = audit
    spike.main()
    payload = json.loads(spike.OUT.read_text())
    assert {(r['name'], r['K']) for r in payload['records']} == set(reference)
    for record in payload['records']:
        del record['raw'], record['grouped']
    payload['protocol'] = 'Weyl oracle 2(sum(abs(u)))^2-1 versus QPDBasis.kappa; overhead is gamma squared; regenerated blocks checked against original 53 configurations'
    payload['versions'] = {p: version(p) for p in ['qiskit', 'qiskit-addon-cutting', 'mqt.bench']}
    payload['summary'] = {key: sum(v[key] for r in payload['records'] for v in r['variants'].values()) for key in ['blocks', 'mismatches']}
    spike.OUT.write_text(json.dumps(payload, indent=2, allow_nan=False))
    print(payload['summary'])
