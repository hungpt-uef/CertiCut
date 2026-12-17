"""Exhaustive mixed gate/wire cut search on the executable 4-qubit counterexamples.

Compares LO wire cuts (rho=16, as in qiskit-addon-cutting 0.10.0) with LOCC wire
cuts (rho=9, Brenner-Piveteau-Sutter) on the consolidated (opt-level-3 lowered +
ConsolidateBlocks) Sleator-Weinfurter representations A and B. Each qubit wire may be
split by at most MAX_WIRE_CUTS=3 wire cuts (enough: 9^4 = 6561 exceeds every gate-only optimum here) between consecutive two-qubit blocks; every
wire segment is assigned to a fragment of width <= WIDTH (number of fragments
unrestricted, as in find_cuts). Gate cuts use Qiskit's single-gate QPD overhead.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.converters import circuit_to_dag
from qiskit.quantum_info import Operator
from qiskit.transpiler import PassManager as TPM
from qiskit.transpiler.passes import Collect2qBlocks, ConsolidateBlocks
from qiskit_addon_cutting.qpd import qpdbasis_from_instruction

WIDTH = 2
MAX_WIRE_CUTS = 3


def sw_ccp(n, perm, alpha):
    a, b, c = perm
    qc = QuantumCircuit(n)
    qc.cp(alpha / 2, b, c); qc.cx(a, b); qc.cp(-alpha / 2, b, c); qc.cx(a, b); qc.cp(alpha / 2, a, c)
    return qc


def consolidated(qc):
    low = transpile(qc, basis_gates=["rz", "sx", "x", "cx"], optimization_level=3, seed_transpiler=0)
    if not Operator(low).equiv(Operator(qc), atol=1e-7):
        low = transpile(qc, basis_gates=["rz", "sx", "x", "cx"], optimization_level=2, seed_transpiler=0)
    assert Operator(low).equiv(Operator(qc), atol=1e-7)
    return TPM([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]).run(low)


def blocks(qc):
    out = []
    for inst in qc.data:
        if inst.operation.num_qubits == 2:
            q = tuple(qc.find_bit(b).index for b in inst.qubits)
            rho = float(qpdbasis_from_instruction(inst.operation).overhead)
            out.append((q, rho))
    return out


def set_partitions(n, max_block):
    """Restricted-growth strings with block size <= max_block."""
    def rec(i, labels, sizes):
        if i == n:
            yield tuple(labels); return
        for f in range(len(sizes) + 1):
            if f < len(sizes):
                if sizes[f] >= max_block:
                    continue
                sizes[f] += 1; labels.append(f)
                yield from rec(i + 1, labels, sizes)
                labels.pop(); sizes[f] -= 1
            else:
                sizes.append(1); labels.append(f)
                yield from rec(i + 1, labels, sizes)
                labels.pop(); sizes.pop()
    yield from rec(0, [], [])


def search(nq, blks, wire_rho):
    pos = {q: [k for k, (qs, _) in enumerate(blks) if q in qs] for q in range(nq)}
    slots = [(q, j) for q in range(nq) for j in range(1, len(pos[q]))]  # cut before j-th gate on q
    best = {}
    for w in range(MAX_WIRE_CUTS + 1):
        for cuts in itertools.combinations(slots, w):
            cutset = set(cuts)
            seg_of = {}
            nseg = 0
            for q in range(nq):
                s = nseg; nseg += 1
                for j, k in enumerate(pos[q]):
                    if (q, j) in cutset:
                        s = nseg; nseg += 1
                    seg_of[(q, k)] = s
            for lab in set_partitions(nseg, WIDTH):
                cost = wire_rho ** w
                ncut = 0
                for k, (qs, rho) in enumerate(blks):
                    if lab[seg_of[(qs[0], k)]] != lab[seg_of[(qs[1], k)]]:
                        cost *= rho; ncut += 1
                if w not in best or cost < best[w][0] - 1e-12:
                    best[w] = (cost, ncut, cuts, lab)
    return best


def main():
    cases = {}
    for name, alpha, tof in (("CCP(pi/4)*RZZ(pi/16)", math.pi / 4, False), ("Toffoli carry-fanout", math.pi, True)):
        for rep, perm in (("A", (0, 1, 2)), ("B", (1, 2, 0))):
            qc = QuantumCircuit(4)
            if tof:
                qc.h(2)
            qc.compose(sw_ccp(4, perm, alpha), inplace=True)
            if tof:
                qc.h(2); qc.cx(2, 3)
            else:
                qc.rzz(math.pi / 16, 2, 3)
            blks = blocks(consolidated(qc))
            row = {"blocks": [[list(q), r] for q, r in blks]}
            for label, wr in (("LO", 16.0), ("LOCC", 9.0)):
                res = search(4, blks, wr)
                row[label] = {str(w): {"Gamma": c, "gate_cuts": g, "wire_cuts": [list(x) for x in cu]} for w, (c, g, cu, _) in res.items()}
                row[label + "_best"] = min(v[0] for v in res.values())
            cases[f"{name} Rep {rep}"] = row
            print(f"{name} Rep {rep}: gate-only {row['LO']['0']['Gamma']:.4f} | best LO {row['LO_best']:.4f} | best LOCC {row['LOCC_best']:.4f}")
            for w in ("1", "2"):
                print(f"   LOCC w={w}: {row['LOCC'][w]}")
    out = Path("results/racf/locc_wire_cut_check.json")
    out.write_text(json.dumps({"width": WIDTH, "max_wire_cuts": MAX_WIRE_CUTS, "cases": cases}, indent=2))
    print("wrote", out)


if __name__ == "__main__":
    sys.exit(main())
