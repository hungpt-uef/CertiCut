# Block regrouping spike

Exploratory results, not a new canonical paper release.
Costs: Qiskit Addon Cutting library QPD; tolerance 1e-8.
Passes: Collect2qBlocks then ConsolidateBlocks(force_consolidate=True).

| Case | K | Raw delta native to CX | Grouped delta native to CX | Grouped overlap |
|---|---:|---:|---:|---:|
| qpeexact_4 | 2 | 0 | 0 | 1 |
| qpeexact_6 | 2 | 4.3944492 | 0 | 1 |
| qpeexact_6 | 3 | 0 | 0 | 1 |
| qpeexact_8 | 2 | 0 | 0 | 1 |
| qpeexact_10 | 2 | 0 | 0 | 1 |
| qpeexact_14 | 2 | 6.5916737 | 0 | 1 |
| qpeexact_14 | 3 | 4.3944492 | 0 | 1 |
| qft_4 | 2 | 0 | 0 | 1 |
| qft_6 | 2 | 0 | 0 | 2 |
| qft_6 | 3 | 0 | 0 | 1 |
| qft_8 | 2 | 0 | 0 | 1 |
| qft_10 | 2 | 0 | 0 | 2 |
| qft_14 | 2 | 0 | 0 | 2 |
| qft_14 | 3 | 0 | 0 | 2 |
| qaoa_4 | 2 | 0 | 0 | 2 |
| qaoa_6 | 2 | 0 | 0 | 1 |
| qaoa_6 | 3 | 0 | 0 | 1 |
| qaoa_8 | 2 | 0 | 0 | 5 |
| qaoa_10 | 2 | 0 | 0 | 2 |
| qaoa_14 | 2 | 0 | 0 | 4 |
| qaoa_14 | 3 | 0 | 0 | 15 |
| analytic_theta_1_pi_over_32 | 2 | 2.856092 | 0 | 1 |
| analytic_theta_2_pi_over_32 | 2 | 2.856092 | 0 | 1 |
| analytic_theta_3_pi_over_32 | 2 | 2.856092 | 0 | 1 |
| analytic_theta_4_pi_over_32 | 2 | 2.856092 | 0 | 1 |
| analytic_theta_5_pi_over_32 | 2 | 2.856092 | 0 | 1 |
| analytic_theta_6_pi_over_32 | 2 | 2.856092 | 0 | 1 |
| analytic_theta_7_pi_over_32 | 2 | 0 | 0 | 1 |
| analytic_theta_8_pi_over_32 | 2 | 0 | 0 | 1 |
| analytic_theta_9_pi_over_32 | 2 | 0 | 0 | 1 |
| analytic_theta_10_pi_over_32 | 2 | 0 | 0 | 1 |
| analytic_theta_11_pi_over_32 | 2 | 0 | 0 | 1 |
| analytic_theta_12_pi_over_32 | 2 | 0 | 0 | 1 |
| analytic_theta_13_pi_over_32 | 2 | 0 | 0 | 1 |
| analytic_theta_14_pi_over_32 | 2 | 0 | 0 | 1 |
| analytic_theta_15_pi_over_32 | 2 | 0 | 0 | 1 |
| phase_estimation_phi_1_over_32 | 2 | 0 | 0 | 1 |
| phase_estimation_phi_2_over_32 | 2 | 0 | 0 | 1 |
| phase_estimation_phi_3_over_32 | 2 | 0 | 0 | 1 |
| phase_estimation_phi_4_over_32 | 2 | 4.3944492 | 0 | 1 |
| phase_estimation_phi_5_over_32 | 2 | 0 | 0 | 1 |
| phase_estimation_phi_6_over_32 | 2 | 0 | 0 | 1 |
| phase_estimation_phi_7_over_32 | 2 | 0 | 0 | 1 |
| phase_estimation_phi_8_over_32 | 2 | 0 | 0 | 1 |
| phase_estimation_phi_9_over_32 | 2 | 0 | 0 | 1 |
| phase_estimation_phi_10_over_32 | 2 | 0 | 0 | 1 |
| phase_estimation_phi_11_over_32 | 2 | 0 | 0 | 1 |
| phase_estimation_phi_12_over_32 | 2 | 4.3944492 | 0 | 1 |
| phase_estimation_phi_13_over_32 | 2 | 0 | 0 | 1 |
| phase_estimation_phi_14_over_32 | 2 | 0 | 0 | 1 |
| phase_estimation_phi_15_over_32 | 2 | 0 | 0 | 1 |
| grover_6 | 2 | 0 | 0 | 1 |
| grover_10 | 2 | 1494.1127 | 889.05267 | 0 |

Records: 53; raw disjoint: 12; grouped disjoint: 1.
Semantic checks: dense operators through n=9; three fixed-seed random statevectors above that size (not formal proofs).
All feasible near-balanced partitions enumerated; no monotonic-cost violations observed.

## Finite shots
20 trials; 4096 total fragment shots per plan/trial; 32 QPD samples.
Paired bootstrap RMSE ratio (plan 0 / plan 1), 10000 resamples, seed 2026. Exploratory percentile 95% intervals.

| Representation | Observable | RMSE plan 0 | RMSE plan 1 | Ratio | 95% interval |
|---|---|---:|---:|---:|---|
| native | ZZZZ | 0.06738 | 0.01507 | 4.472 | [3.015, 6.745] |
| native | XIII | 0.04552 | 0.03960 | 1.150 | [0.741, 1.753] |
| expanded | ZZZZ | 0.46733 | 0.01507 | 31.016 | [18.256, 50.361] |
| expanded | XIII | 1.71673 | 0.03960 | 43.355 | [25.285, 71.718] |

Plan 0: {0,3}|{1,2}; plan 1: {0,1}|{2,3}.
Native modeled costs: 3.73495 vs 9; expanded costs: 156.54078 vs 9.
Lower modeled overhead does not uniformly imply lower observed RMSE.

## Interpretation
All three principal QPE reversals disappear under this block policy. Grover n=10 survives, but at non-executable overheads.
This pass is not a representation-independent canonical form: Grover n=6 retains different objectives despite a shared optimum.
No theorem of Qiskit implementation optimality or general cost monotonicity is inferred from these observations.
The production graph ingestion rejects matrix-valued UnitaryGate parameters; this spike queries QPDBasis directly and cross-checks original objectives against production ingestion.

## Prior-art screen (abstracts and installed implementation only)
- https://arxiv.org/abs/2006.11174: general two-qubit decomposition; abstract states an upper bound.
- https://arxiv.org/abs/2205.00016: classical communication changes achievable overhead.
- https://arxiv.org/abs/2603.26278: boundary-conditioned multi-qubit decomposition with ancillas.
- https://arxiv.org/abs/2609.30141: starts from a known optimal two-qubit formula; KAK-based costing is not itself novel.
A full-text novelty review and a joint/LOCC placement experiment remain outstanding.
