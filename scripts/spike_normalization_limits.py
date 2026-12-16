"""Search small counterexamples to representation-stable block extraction.
Predeclared matrix: 30 random 4-qubit circuits, 3 basis sets, 2 optimization levels.
Also audit repeated consolidation on QPE/QFT/Grover. No canonical data modified.
"""
import json
import sys
from pathlib import Path
import numpy as np
from qiskit import QuantumCircuit, transpile, qpy
from qiskit.quantum_info import Operator
from qiskit.circuit.library import UnitaryGate
from qiskit.quantum_info import random_unitary
from spike_block_regrouping import consolidate, describe, compare, _enumerate_partitions_general, ingest_mqt_pair
ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'results/upgrade_2026/normalization_limits'
D.mkdir(parents=True,exist_ok=True)


def score(c):
    edges,blocks=describe(c)
    partitions=_enumerate_partitions_general(c.num_qubits,2)
    values=np.array([sum(w for (u,v),w in edges.items() if p[u]!=p[v]) for p in partitions])
    return values,{'edges':[[u,v,w] for (u,v),w in edges.items()], 'blocks':blocks, 'scores':values.tolist(),'partitions':[list(p) for p in partitions]}


def main():
    checkpoint = D/'search.json'
    previous = json.loads(checkpoint.read_text()) if checkpoint.exists() else {}
    records=previous.get('records',[]); witnesses=previous.get('witnesses',[]); rejected=previous.get('rejected',[])
    completed={(r['seed'],r['basis'],r['optimization_level']) for r in records} | {(r['seed'],r['basis'],r['level']) for r in rejected}
    # Alternating overlapping pairs make block boundaries nontrivial.
    for seed in range(30):
        rng=np.random.default_rng(seed)
        source=QuantumCircuit(4)
        for j in range(8):
            u,v=rng.choice(4,2,replace=False)
            source.append(UnitaryGate(random_unitary(4,seed=seed*100+j)),[int(u),int(v)])
        base=consolidate(source); a,da=score(base)
        assert Operator(source).equiv(Operator(base))
        for basis in (['rz','sx','x','cx'],['rz','ry','rx','cz'],['rz','ry','rx','rxx']):
            for level in (1,3):
                if (seed,basis[-1],level) in completed:
                    continue
                compiled=transpile(source,basis_gates=basis,optimization_level=level,seed_transpiler=0)
                grouped=consolidate(compiled)
                # Respect final wire permutations introduced by optimization.
                if compiled.layout is not None:
                    permutation = compiled.layout.final_index_layout()
                    if permutation != list(range(4)):
                        fixed = QuantumCircuit(4)
                        fixed.compose(compiled, qubits=permutation, inplace=True)
                        compiled = fixed
                        grouped = consolidate(compiled)
                if not Operator(source).equiv(Operator(compiled)) or not Operator(source).equiv(Operator(grouped)):
                    rejected.append({'seed':seed,'basis':basis[-1],'level':level,'reason':'dense equivalence failed'})
                    continue
                b,db=score(grouped)
                again=consolidate(grouped); c,dc=score(again)
                assert Operator(source).equiv(Operator(again))
                r={'seed':seed,'basis':basis[-1],'optimization_level':level,'comparison':compare(a,b),'repeat_delta_max':float(np.max(np.abs(b-c))),'reference':da,'grouped':db,'regrouped':dc}
                records.append(r)
                if r['comparison']['overlap']==0:
                    name=f'seed{seed}_{basis[-1]}_level{level}'
                    with (D/(name+'.qpy')).open('wb') as f:qpy.dump([source,compiled,grouped,again],f)
                    witnesses.append(name)
                    print('DISJOINT',name,r['comparison'],flush=True)
        (D/'search.json').write_text(json.dumps({'records':records,'witnesses':witnesses,'rejected':rejected},indent=2))
    repeated_path=D/'repeated.json'
    repeated=json.loads(repeated_path.read_text()) if repeated_path.exists() else []
    for family,n in [('qpeexact',6),('qpeexact',14),('qft',6),('grover',6),('grover',10)]:
        pair=ingest_mqt_pair(family,n)
        for key in ('cx_normalized','native_qpd'):
            if any(r['family']==family and r['n']==n and r['representation']==key for r in repeated):
                continue
            circuit=pair[key][0]; stages=[]
            for iteration in range(5):
                scores,detail=score(circuit)
                stages.append({'iteration':iteration,**detail})
                circuit=consolidate(circuit)
            repeated.append({'family':family,'n':n,'representation':key,'stages':stages})
            print('REPEAT',family,n,key,[min(s['scores']) for s in stages],flush=True)
            (D/'repeated.json').write_text(json.dumps(repeated,indent=2))
    print('complete',len(records),'disjoint',len(witnesses),flush=True)

if __name__=='__main__':main()
