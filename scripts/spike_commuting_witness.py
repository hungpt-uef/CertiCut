"""Dense-verified four-qubit counterexample: commuting reorder defeats block invariance."""
import json
from pathlib import Path
import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator
from spike_normalization_limits import consolidate, score, compare
D=Path(__file__).resolve().parents[1]/'results/upgrade_2026/normalization_limits'
rows=[]
for t in range(1,16):
    theta=t*np.pi/32
    a=QuantumCircuit(4)
    a.rzz(theta,0,1);a.rzz(np.pi/4,1,2);a.rzz(-theta,0,1);a.rzz(np.pi/16,2,3)
    b=QuantumCircuit(4)
    b.rzz(theta,0,1);b.rzz(-theta,0,1);b.rzz(np.pi/4,1,2);b.rzz(np.pi/16,2,3)
    assert Operator(a).equiv(Operator(b))
    ga,gb=consolidate(a),consolidate(b)
    assert Operator(a).equiv(Operator(ga)) and Operator(b).equiv(Operator(gb))
    sa,da=score(ga);sb,db=score(gb)
    x=2*np.log(1+2*abs(np.sin(theta)))
    y=2*np.log(1+2*np.sin(np.pi/4))
    z=2*np.log(1+2*np.sin(np.pi/16))
    assert np.allclose(sa,[y,2*x+y+z,2*x+z],atol=1e-8)
    assert np.allclose(sb,[y,y+z,z],atol=1e-8)
    assert (compare(sa,sb)['overlap']==0) == (2*x+z > y+1e-8)
    stages=[]
    for _ in range(3):
        ga,gb=consolidate(ga),consolidate(gb)
        aa,_=score(ga);bb,_=score(gb)
        assert np.allclose(aa,sa,atol=1e-8) and np.allclose(bb,sb,atol=1e-8)
    rows.append({'theta_multiple_pi_over_32':t,'comparison':compare(sa,sb),'a':da,'b':db})
(D/'commuting_witness.json').write_text(json.dumps(rows,indent=2))
for r in rows:
    print(r['theta_multiple_pi_over_32'],r['comparison'])
