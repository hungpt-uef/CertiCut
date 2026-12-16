# Product-of-means screen: partial run

Run: `.venv/Scripts/python.exe scripts/spike_product_variance.py`.

Budget: 4096 fragment executions, independent samples for every QPD term and fragment. Exact fragment means come from exhaustive measurement/reset branching. All three balanced four-qubit partitions are evaluated for each completed case.

For a term with coefficient c and fragment means a,b, its exact variance is
c^2[(1-a^2)b^2/n_A + (1-b^2)a^2/n_B + (1-a^2)(1-b^2)/(n_A n_B)].
This matches the independent product-of-means reconstruction model for a single observable, with no shared samples across terms. No QPD term sampling is used. The formula has a 200,000-trial seeded binomial self-check.

Allocation is numerical continuous SLSQP with n>=1 and total budget fixed, then integer rounding by marginal improvement. The continuous objective is convex: nonnegative sums of 1/n and 1/(nm), whose Hessians are positive definite on the positive orthant. A tangent-plane minimization supplies a valid continuous lower bound, also a lower bound for the integer optimum. Reported allocation is feasible, not claimed integer optimal. Each row includes its bound gap.

## Completed results at checkpoint inspection

- Existing witness, ZZZZ: disjoint gamma/variance preferred partition sets; feasible-allocation variance ratio **3.319254667**, corresponding to RMSE ratio approximately **1.822**. This is the existing witness, not an independent discovery. Ratio uses numerical integer allocations, not proven exact integer optima.
- Existing witness, XIII: ratio 1, no reversal.
- Random Ising chain, four qubits, seed 0, ZZZZ: ratio 1, no reversal.

The first optimization run hit its iteration limit after the two witness cases. Increasing the limit to 3000 allowed one further case, but the command exceeded its 200-second tool timeout. The JSON is a per-case checkpoint, not a completed survey; later records, if any, must be inspected before reporting totals. Six-qubit cases were planned, not completed at this inspection. The dense SLSQP allocation is too slow for the proposed matrix and needs replacement before scaling.

This establishes that the earlier paired-shot negative result was estimator-specific. It does not establish prevalence, pilot-shot utility, novelty, or finite-shot experimental performance. No paper changes made in this follow-up.
