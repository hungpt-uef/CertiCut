# Weyl oracle audit and preliminary prior-art review

## Executed audit

Run: `.venv/Scripts/python.exe scripts/spike_gamma_oracle.py`

Results: `gamma_oracle_audit.json` (compact per-configuration summary).

- All 53 configurations from `block_regrouping_spike.json` regenerated, including Grover 6/10 and repeated K settings.
- All four variants checked: cx, native, cx_grouped, native_grouped.
- 50,049 two-qubit instruction occurrences; **zero mismatches**, atol=rtol=1e-8.
- Maximum absolute gamma discrepancy: 3.552713678800501e-15.
- These are occurrences, not distinct unitaries or independent samples.
- Regenerated block wire ordering and QPD overhead checked against the original records.
- Oracle uses `TwoQubitWeylDecomposition(..., fidelity=None)` and explicit Pauli coefficients of exp(i(a XX+b YY+c ZZ)); does not reuse Qiskit's QPD coefficient generator.
- Self-checks: CX=3, SWAP=7, RZZ(0.1)=1+2|sin(0.1)|, identity=1.
- Versions: Qiskit 2.5.1, qiskit-addon-cutting 0.10.0, mqt.bench 2.2.2.
- Compare gamma to `QPDBasis.kappa`; `QPDBasis.overhead` is gamma squared.
- Numerical agreement covers this corpus only. It does not establish optimality of Qiskit's implementation for arbitrary two-qubit unitaries.

## Verified theoretical source

Schmitt, Piveteau, Sutter, *Cutting Circuits with Multiple Two-Qubit Unitaries*, Quantum 9, 1634 (2025):
https://quantum-journal.org/papers/q-2025-02-18-1634/
https://arxiv.org/html/2312.11638v4

Section 3, Corollary 3.1, Eq. (17), explicitly states
`gamma_LO(U) = gamma_LOCC(U) = 1 + 2 sum_{i != j}|u_i||u_j|`.
Since sum |u_i|^2=1, this equals `2(sum |u_i|)^2-1`.
The proof invokes Theorem 5.1; this is an optimal value, not merely an achievable upper bound. Single-gate optimality is therefore prior art, not a new contribution.

Two consequences for a precisely defined independent-block objective:

1. Local-unitary equivalence preserves the operator Schmidt coefficients, hence gamma*. For corresponding blocks on the same wire pairs with matching Weyl classes, every fixed wire partition has the same J. Arbitrary equivalent whole circuits need not admit such a correspondence.
2. Compose feasible local quasiprobability decompositions to obtain gamma*(UV) <= gamma*(U) gamma*(V). Local intervening gates cost one. A fixed wire partition cuts either every two-qubit gate of a same-pair block or none. Thus J_grouped(P) <= J_raw(P), with J=sum 2 log(gamma*). This argument is for valid contiguous/commutable block consolidation and fixed wire partitions; it does not cover arbitrary wire-cut placements or guarantee a heuristic find_cuts result improves.

These consequences follow from the mathematics, not from numerical agreement. Agreement lets the corpus's measured Qiskit costs instantiate the oracle objective within numerical tolerance.

## Prior-art triage (not a completed novelty clearance)

### Tamura et al.
https://arxiv.org/html/2603.26278

Retrieved full HTML. The method decomposes multi-controlled gates with ancillas according to a chosen partition boundary, reducing crossing basic gates. It explicitly contrasts partition-aware decomposition with conversion to basic gates before cutting. This overlaps the broad representation-aware-cost motivation. The retrieved text contains neither `find_cuts` nor `consolid`; this alone does not prove absence of an equivalent experiment. Its ancilla-assisted multi-qubit construction is not automatically identical to multiplying a fixed two-wire unitary block. Do not claim a generic first representation-aware preprocessing method.

### Froehler et al.
https://arxiv.org/html/2608.05287

Retrieved full HTML. Joint gate groups explicitly enter combined gate/wire cut optimization. Examples include cascades, parallel groups, and more complex adjacent gate constellations. Strong overlap with the broad claim that grouping reduces overhead and changes cut selection. No literal `find_cuts` or `consolid` in retrieved text. Need closer algorithm/example comparison before claiming a distinct same-pair consolidation contribution.

### Piveteau--Sutter
https://arxiv.org/html/2205.00016

Retrieved full HTML for Circuit Knitting with Classical Communication. Detailed comparison remains pending; the single-gate LO/LOCC equality needed here is directly verified in Schmitt et al. above.

### Lian et al.
https://www.nature.com/articles/s41598-023-45133-z

Endpoint returned a short page, not verified full article content. No substantive novelty conclusion drawn from it. Bibliography title is Fast Reconstruction Algorithm Based on HMC Sampling; full-text review remains pending.

### Qiskit documentation and issues
https://qiskit.github.io/qiskit-addon-cutting/apidocs/qiskit_addon_cutting.html
https://api.github.com/search/issues?q=repo:Qiskit/qiskit-addon-cutting+consolidate
https://api.github.com/search/issues?q=repo:Qiskit/qiskit-addon-cutting+%22gate+groups%22

API documentation retrieved. Limited issue searches are not an exhaustive issue/PR history audit. `consolidate` search returned PR #556, Remove transpilations inside subexperiment generation (2024), not evidence of this find_cuts benchmark. Need broader searches and source-history inspection before any absence claim.

## Decision

Oracle step complete: match on all 53 configurations. Prior-art step partial: the broad theory/grouping motivation already exists; novelty of a controlled same-pair consolidation benchmark against find_cuts is not yet established. Keep the manuscript unchanged until that comparison is finished. A practical low-overhead Trotter/finite-shot experiment remains necessary for the proposed new story.

No commit, public issue, or manuscript rewrite performed. The 143 MB source JSON was read only.
