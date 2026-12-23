"""Check budgets, summarize controlled allocation and official cut finder."""
import json
from pathlib import Path
import numpy as np
D=Path(__file__).resolve().parents[1]/'results/upgrade_2026'
rows=json.loads((D/'exact_term_shots.json').read_text())
lines=['# Follow-up: exact QPD terms and official find_cuts','',
'100 trials per plan, independent random streams; 4096 total fragment shots/trial; all QPD terms enumerated.',
'Allocation: one shot minimum per fragment experiment, remaining shots proportional to |coefficient|, largest-remainder rounding. This is not a variance-optimal allocation for products of fragment estimators.',
'Two observable groups are included; exact fragment-shot budgets are checked.', '',
'| Representation | Allocation | Observable | RMSE P0 | RMSE P1 | Ratio | Paired bootstrap 95% interval |',
'|---|---|---|---:|---:|---:|---|']
rng=np.random.default_rng(2026)
for r in rows:
    assert sum(r['shots'])==4096 and min(r['shots'])>=1
    assert len(r['estimates'])==100
for rep in ('native','expanded'):
    for policy in ('uniform','coefficient'):
        a=next(r for r in rows if (r['representation'],r['policy'],r['plan'])==(rep,policy,0))
        b=next(r for r in rows if (r['representation'],r['policy'],r['plan'])==(rep,policy,1))
        for j,obs in enumerate(('ZZZZ','XIII')):
            ea=np.array(a['estimates'])[:,j]-a['reference'][j]
            eb=np.array(b['estimates'])[:,j]-b['reference'][j]
            idx=rng.integers(0,100,(10000,100))
            ratios=np.sqrt(np.mean(ea[idx]**2,axis=1)/np.mean(eb[idx]**2,axis=1))
            lo,hi=np.quantile(ratios,[.025,.975])
            lines.append(f"| {rep} | {policy} | {obs} | {a['rmse'][j]:.6f} | {b['rmse'][j]:.6f} | {a['rmse'][j]/b['rmse'][j]:.3f} | [{lo:.3f}, {hi:.3f}] |")
lines+=['','## Official find_cuts','Gate cuts only, width <=7, seed 0, max_backjumps=10000, max_gamma=infinity.',
'This feasible space does not fix K=2 or exact balance. All searches returned minimum_reached=False; results are incumbents, not proven optima.', '',
'| Representation | Overhead | Cut count | Seconds |','|---|---:|---:|---:|']
for r in json.loads((D/'official_find_cuts.json').read_text()):
    assert 'error' not in r
    assert np.isclose(np.log(r['metadata']['sampling_overhead']),r['recomputed_log_overhead'])
    lines.append(f"| {r['representation']} | {r['metadata']['sampling_overhead']:.8g} | {r['cut_count']} | {r['seconds']:.3f} |")
lines+=['','## Grover graph support diagnostic','Differences below concern the tested extraction policy, not irreducibility.']
x=json.loads((D/'block_regrouping_spike.json').read_text())
for r in x['records']:
    if not r['name'].startswith('grover'):continue
    for stage in ('','_grouped'):
        a={(u,v):w for u,v,w in r['details']['cx'+stage]['edges'] if w>1e-8}
        b={(u,v):w for u,v,w in r['details']['native'+stage]['edges'] if w>1e-8}
        lines.append(f"- {r['name']} {stage or 'raw'}: positive-weight edges CX={len(a)}, native={len(b)}, symmetric difference={len(a.keys() ^ b.keys())}, common edges with different weights={sum(abs(a[e]-b[e])>1e-8 for e in a.keys() & b.keys())}.")
lines+=['','## Interpretation','The allocation control substantially reduces the earlier RMSE ratios. Nevertheless, native P0 remains worse for ZZZZ and better for XIII under coefficient allocation. The modeled overhead is not an exact prediction of observable-specific RMSE.',
'All-term enumeration removes QPD-term sampling variance; both allocation and estimator changes matter, so differences from the previous 20-trial pilot are not attributable to allocation alone.',
'The square-root overhead ratio is a bound-based scale, not an equality for measured RMSE. No claim of a fundamentally physical reversal is made.',
'Full-text prior-art review and optimal arbitrary-unitary cost oracle remain outstanding.']
(D/'FOLLOWUP_REPORT.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
print('\n'.join(lines));print('Checks: PASS')
