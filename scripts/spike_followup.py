"""Exploratory exact-term allocation and official find_cuts audit.
Run: .venv/Scripts/python.exe scripts/spike_followup.py shots|cuts
No canonical data or production implementation is modified.
"""
import json
import sys
import time
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import PauliList, Statevector
from qiskit_addon_cutting import cut_gates, partition_problem, generate_cutting_experiments, reconstruct_expectation_values
from spike_block_regrouping import consolidate, ingest_mqt_pair
from certicut.qiskit_bridge.finite_shot_prediction import TABLE_SEED_ENTROPY, run_pubs_independent
D = ROOT/'results/upgrade_2026'


def allocate(weights, budget):
    weights = np.asarray(weights, dtype=float)
    assert np.all(np.isfinite(weights)) and np.all(weights > 0)
    assert budget >= len(weights)
    quotas = (budget-len(weights))*weights/weights.sum()
    counts = 1+np.floor(quotas).astype(int)
    order = np.argsort(-(quotas-np.floor(quotas)), kind='stable')
    counts[order[:budget-int(counts.sum())]] += 1
    assert counts.sum() == budget and np.all(counts >= 1)
    return counts


def shots():
    out = D/'exact_term_shots.json'
    records = []
    for ri, representation in enumerate(('native','expanded')):
        circuit = QuantumCircuit(4)
        circuit.h(range(4)); circuit.ry(.37,0); circuit.ry(.61,2)
        if representation == 'native': circuit.rzz(np.pi/16,0,1)
        else:
            circuit.cx(0,1); circuit.rz(np.pi/16,1); circuit.cx(0,1)
        circuit.cx(1,2); circuit.rzz(np.pi/16,2,3)
        for pi, p in enumerate(((0,1,1,0),(0,0,1,1))):
            cuts=[i for i,inst in enumerate(circuit.data) if len(inst.qubits)==2 and len({p[circuit.find_bit(q).index] for q in inst.qubits})==2]
            cut,_=cut_gates(circuit,cuts)
            obs=PauliList(['ZZZZ','XIII'])
            problem=partition_problem(cut,list(p),obs)
            experiments,coeffs=generate_cutting_experiments(problem.subcircuits,problem.subobservables,np.inf)
            groups={label:transpile(group,basis_gates=['rz','sx','x','cx','measure'],optimization_level=0) for label,group in experiments.items()}
            weights=[]
            for group in groups.values():
                assert len(group)%len(coeffs)==0
                weights.extend(np.repeat([abs(c[0]) for c in coeffs],len(group)//len(coeffs)))
            reference=[float(Statevector.from_instruction(circuit).expectation_value(o).real) for o in obs]
            for policy in ('uniform','coefficient'):
                counts=allocate(np.ones(len(weights)) if policy=='uniform' else weights,4096)
                values=[]
                # One stream per (representation, plan): the two policies coincide on P1.
                point=np.random.SeedSequence(TABLE_SEED_ENTROPY,spawn_key=(6,ri,pi))
                for trial in point.spawn(100):
                    results={}; offset=0
                    for (label,group),stream in zip(groups.items(),trial.spawn(len(groups))):
                        results[label]=run_pubs_independent([(qc,None,int(n)) for qc,n in zip(group,counts[offset:offset+len(group)])],stream)
                        offset+=len(group)
                    values.append([float(v) for v in reconstruct_expectation_values(results,coeffs,problem.subobservables)])
                errors=np.asarray(values)-reference
                r={'representation':representation,'plan':pi,'policy':policy,'qpd_sampling':'exact_all_terms','term_count':len(coeffs),'fragment_experiments':len(weights),'budget':4096,'trials':100,'seed_entropy':TABLE_SEED_ENTROPY,'spawn_key':[6,ri,pi],'shots':counts.tolist(),'coefficients':[float(c[0]) for c in coeffs],'reference':reference,'estimates':values,'rmse':np.sqrt(np.mean(errors**2,axis=0)).tolist(),'bias':np.mean(errors,axis=0).tolist()}
                records.append(r);out.write_text(json.dumps(records,indent=2))
                print(representation,pi,policy,r['rmse'],flush=True)


def cuts():
    from qiskit_addon_cutting.automated_cut_finding import find_cuts, OptimizationParameters, DeviceConstraints
    pair=ingest_mqt_pair('qpeexact',14)
    variants={'cx':pair['cx_normalized'][0],'native':pair['native_qpd'][0], 'cx_grouped':consolidate(pair['cx_normalized'][0]),'native_grouped':consolidate(pair['native_qpd'][0])}
    records=[]
    for name,circuit in variants.items():
        start=time.perf_counter()
        try:
            result,metadata=find_cuts(circuit,OptimizationParameters(seed=0,max_gamma=float('inf'),max_backjumps=10000,gate_lo=True,wire_lo=False),DeviceConstraints(qubits_per_subcircuit=7))
            costs=[float(inst.operation.basis.overhead) for inst in result.data if inst.operation.name=='qpd_2q']
            records.append({'representation':name,'metadata':metadata,'seconds':time.perf_counter()-start,'recomputed_log_overhead':sum(np.log(costs)),'cut_count':len(costs),'protocol':'gate only, width <=7, max_backjumps=10000, seed=0; does not fix fragment count or exact balance'})
        except Exception as exc: records.append({'representation':name,'error':repr(exc),'seconds':time.perf_counter()-start})
        (D/'official_find_cuts.json').write_text(json.dumps(records,indent=2))
        print(records[-1],flush=True)


if __name__=='__main__':
    assert allocate([1,2,3],100).sum()==100
    {'shots':shots,'cuts':cuts}[sys.argv[1]]()
