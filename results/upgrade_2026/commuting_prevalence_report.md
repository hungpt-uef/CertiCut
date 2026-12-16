# Commuting-region prevalence / joint placement spike

## Reproduce

`.venv/Scripts/python.exe scripts/spike_commuting_prevalence.py`

Output: `commuting_prevalence.json`. Self-checks run first (cancellation, RX boundary, 10,000 seeded angle inequalities).

## Scope and results

163 cases: 36 MQT variants, 27 explicitly constructed second-order TFIM Strang variants, 100 separately labelled synthetic weighted ZZ graphs.

MQT: qaoa/qft/qpeexact, n=4,6,8; native and CX-normalized, each before/after ConsolidateBlocks. The conservative detector found 98 nonempty diagonal runs across these 36 cases and **zero runs with repeated same-pair rotations**. This is not a claim that no broader commuting rewrite exists: the detector ends a global run at every non-diagonal instruction, even disjoint ones. Arbitrary consolidated matrices also need not remain diagonal. It therefore gives a lower bound on detectable opportunities, not a complete compiler analysis.

TFIM: n=4,6,8; 2,4,8 Strang steps. All nine native cases expose repeated pairs at half-step boundaries. For n=8, eight steps: 112 rotations become 63; seven of nine regions contain repeated pairs. Maximum reduction over balanced partitions in diagonal log-overhead J is 2.8927921399. CX-transpiled and consolidated variants expose no repeated pairs to this detector. These are constructed Strang circuits, not MQT Trotter benchmarks; no higher-than-second-order Suzuki sequence was tested.

Joint-vs-independent complete-cost comparisons are restricted to circuits whose every two-qubit instruction is diagonal (local gates may be interspersed). Non-diagonal two-qubit circuits are explicitly ineligible rather than silently dropping their costs.

Among the 12 eligible non-synthetic cases (three native MQT QAOA, nine native TFIM), **none has disjoint optimum sets**. TFIM eight-step minimum overhead: independent 224.1124911, joint 57.7844219. Same partition; joint allocation requires nine ancillas per side under the simultaneous allocation model.

The 100-case synthetic stress test has **one disjoint optimum**, seed 72. Six logical wires, twelve ZZ rotations, angles in [0.01,0.4]. Independent optimum overhead 79.01960115; joint optimum overhead 32.25663508. Independent partition index 4, joint index 7 in the script's exhaustive balanced bipartition order. Joint optimum needs seven ancillas per side, hence ten qubits per fragment including three logical wires. This proves a small-overhead placement difference exists, but is not evidence of practical benefit under a three-qubit device limit. No finite-shot experiment or joint protocol execution was performed.

`placement.J_a/J_b` store additive sums of log gamma / log(1+|sin theta|), respectively; these are not both physical log-overheads. Physical minimum overhead fields apply the appropriate transformations.

## Three short propositions (research notes, not inserted into main paper)

### 1. Invariance within fixed ZZ regions

Fix a partition-independent region segmentation, wire labels, feasible partition family, and allowed rewrites: reorder commuting ZZ factors or split/merge a factor on the same pair within a region. Define Theta[r,e] as the sum of angles on pair e in region r. Then

J_ind(P) = 2 sum_{r,e crossing P} log(1+2|sin Theta[r,e]|).

Allowed rewrites preserve each aggregate angle (up to the local-equivalence periodicity relevant to |sin|), so every partition's objective, and hence the complete argmin set, is unchanged. This is invariance under the stated rewrite family, not under arbitrary unitary equivalence, arbitrary commuting Pauli generators, or changes of region boundaries.

### 2. Aggregate first when legally possible

For x=|sin a|, y=|sin b| and z=|sin(a+b)|, z<=x+y<=x+y+xy. Thus

1+2z <= 2(1+x)(1+y)-1 <= (1+2x)(1+2y),

where the second difference is 2xy. More generally |sin(sum a_i)|<=sum |sin a_i| and product(1+x_i)>=1+sum x_i prove the first inequality for any number of factors; expanding products proves the second. Angle aggregation requires compatible generators and no noncommuting intervening operations. Same wires alone are insufficient. In particular, joint cutting can still help multiple occurrences on the same pair separated by noncommuting gates. Do not claim joint cutting is useful only between distinct pairs.

The 'optimal' joint black-box cost and the consolidated known-unitary cost optimize different access models. Cancellation giving cost one does not contradict optimality of the black-box formula.

### 3. Bipartite joint objective reduction

Assume the joint rotation protocol applies to all selected crossing rotations in a bipartition. Set X(P)=sum_{r,e crossing P} log(1+|sin Theta[r,e]|). Then gamma_joint(P)=2 exp(X(P))-1. Both this function and its square are strictly increasing for X>=0. Therefore minimizing joint overhead is equivalent to minimizing X over the **same feasible set**. Edge weight is the sum across regions, not the sine of an angle summed through mixers.

With one simultaneously allocated ancilla per crossing rotation on each side, let m(P) count nontrivial crossing rotations. Physical capacities impose |A|+m(P)<=C_A and |B|+m(P)<=C_B. Those extra cut-count constraints must be enforced; reweighting an unchanged logical-width solver alone is insufficient. Ancilla reuse would require a separately justified schedule. No K-way extension is claimed.

## Attribution / manuscript edits

Angle aggregation as compilation, optimal single-gate gamma, local-unitary invariance, submultiplicativity, ZZ/Pauli gadget costs, and joint-cut formulas are prior ingredients, not new claims. Cite Harrow--Lowe, Schmitt--Piveteau--Sutter, Ufrecht, Mitarai--Fujii and Schumann as appropriate.

Updated the Lian sentence to distinguish primary HMC reconstruction from secondary QFT decomposition. Added Schumann arXiv:2503.11494 bibliography entry and related-work distinction; Li 2410.20313 and Harrow--Lowe were already cited. Schumann full HTML was retrieved. Harrow HTML endpoint returned 404 in this pass; no new numbered lemma claim or verbatim quotation was inserted. PDF-level verification of all prior-art attributions remains a submission prerequisite. LaTeX build not run.

## Decision

This initial matrix supports the user's concern: naturally available repeated-pair opportunities are sparse in the tested MQT circuits. Strang boundaries provide a real but narrow positive example. The synthetic joint-placement witness is numerically practical in overhead but carries substantial ancilla requirements. Do not present either as finite-shot utility or a completed broad prevalence survey. Next decisive experiment: capacity-constrained joint search on weighted physical Hamiltonians, followed by actual equal-budget shot execution if feasible.
