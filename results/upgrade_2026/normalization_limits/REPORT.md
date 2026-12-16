# Normalization limits: exploratory search and analytic counterexample

## Controlled synthesis search

30 seeded four-qubit circuits, eight Haar-random two-qubit gates each; three bases (CX, CZ, RXX), optimization levels 1 and 3. Dense unitary checks required before inclusion.

177/180 pairs passed the implemented equivalence check. All 177 had matching consolidated placement objectives within 1e-8; none had disjoint optimal sets or an objective change on a second consolidation pass. Three seed-8 level-3 cases failed the equivalence check and were excluded. Their cause is unresolved; do not count them as representation witnesses or assert a compiler bug.

Repeated consolidation on QPE n=6,14, QFT n=6, Grover n=6 and Grover n=10 CX reached a cost fixed point after the first pass. The Grover n=10 native repeat experiment timed out; it is not reported as completed.

## Small commuting counterexample

Let gates be listed in execution order, y=pi/4, z=pi/16:

A: RZZ_01(theta), RZZ_12(y), RZZ_01(-theta), RZZ_23(z).
B: RZZ_01(theta), RZZ_01(-theta), RZZ_12(y), RZZ_23(z).

All RZZ gates commute, so A and B implement the same unitary. No multi-qubit gates, ancillas or routing are involved. The tested block collector cannot absorb the separated inverse pair in A, but cancels it in B. Both outputs are cost fixed points under three further consolidation passes.

Write x=2 log(1+2|sin(theta)|), c=2 log(1+2 sin(pi/4)), d=2 log(1+2 sin(pi/16)). For balanced partitions 01|23, 02|13, 03|12, consolidated objectives are:

A: [c, 2x+c+d, 2x+d].
B: [c, c+d, d].

Because c>d, unique disjoint optima occur whenever 2x+d>c. For theta=pi/4:

A: [1.7627471740, 5.9471089190, 4.1843617449].
B: [1.7627471740, 2.4216145709, 0.6588673969].

B-optimal transfer to A has ratio exp(4.1843617449-1.7627471740)=11.2640312181. A-optimal transfer to B has ratio exp(1.7627471740-0.6588673969), approximately 3.016.

Grid theta=t*pi/32, t=1,...,15: 14/15 have disjoint optima. Dense unitary equivalence, direct analytic objectives and repeated-pass stability are asserted by scripts/spike_commuting_witness.py.

This is a counterexample to invariance of the tested order-sensitive extraction, not to every possible two-qubit normalization. A commutation-aware simplification removes the redundant pair. The construction deliberately inserts a cancelling pair, so it is an analytic boundary case, not prevalence evidence or a claim of a newly discovered commutation principle.

## Implication

A preprocessing fixed point does not imply representation invariance. Residual dependence does not require Grover, multi-qubit synthesis, hardware noise, or an arbitrary-unitary optimal-cost oracle. The useful research target is a stated rewrite class and a normalization rule respecting it, not repeated application of an order-sensitive compiler pass.
