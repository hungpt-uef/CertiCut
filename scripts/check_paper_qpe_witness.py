"""Check the manuscript QPE table against archived records (no solver rerun).

Run: python3 scripts/check_paper_qpe_witness.py
"""
import json
import math
from pathlib import Path

root = Path(__file__).resolve().parents[1]
records = json.loads((root / 'results/e12_representation_placement_regret.json').read_text())
r = next(r for r in records if (r['family'], r['n'], r['K']) == ('qpeexact', 14, 2))
audit = json.loads((root / 'results/e12_qpe14_exhaustive_audit.json').read_text())
a = next(r for r in audit['records'] if r['K'] == 2)
tex = (root / 'paper/certicut.tex').read_text()
assert a['argmin_cx_count'] == a['argmin_native_count'] == 1
assert a['optimum_overlap_count'] == 0
assert [i for i, k in enumerate(r['rep_partition_a']) if k == 0] == [0, 1, 2, 6, 10, 11, 12]
assert [i for i, k in enumerate(r['rep_partition_b']) if k == 0] == [0, 1, 2, 3, 10, 11, 12]
for source, target in [('J_a_star', 'J_cx_star'), ('J_b_star', 'J_native_star'),
                       ('delta_a_to_b', 'delta_cx_to_native'), ('delta_b_to_a', 'delta_native_to_cx')]:
    assert math.isclose(r[source], a[target], abs_tol=1e-9)
values = [a['J_cx_star'], a['J_native_star'] + a['delta_cx_to_native'],
          a['J_cx_star'] + a['delta_native_to_cx'], a['J_native_star']]
for value in values:
    assert f'{value:.6f}' in tex
assert math.isclose(values[0] / math.log(9), 92)
assert math.isclose(values[2] / math.log(9), 95)
assert math.isclose(math.exp(a['delta_native_to_cx']), 729)
assert min(a['margin_cx'], a['margin_native']) > 1e-7
assert '6.17\\times10^{87}' in tex and '1.75\\times10^{12}' in tex
assert math.isclose(math.exp(a['J_cx_star']), 6.17e87, rel_tol=0.001)
assert math.isclose(math.exp(a['J_native_star']), 1.75e12, rel_tol=0.001)
print('QPE manuscript witness: PASS (archived-data consistency only)')
