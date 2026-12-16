# Candidate A: first falsification screen

Run `.venv/Scripts/python.exe scripts/spike_exact_variance.py`.

## Result

13 four-qubit circuits: existing native witness plus 12 seeded Ising-chain circuits with random local preparation, small ZZ angles, and local RX readout rotations. Two observables (ZZZZ, XIII); all three balanced bipartitions. Total 26 circuit/observable cases, 78 partition evaluations.

**Zero disjoint gamma/variance argmin sets. Best-tie variance regret is 1.0 in every case.** This first screen offers no evidence for the candidate. It does not support investment in a paper yet, nor rule out richer circuits or different estimators.

## Exactly what was computed

All QPD terms are enumerated. Every fragment's computational-basis measurement distribution is calculated by exhaustive statevector branching through mid-circuit measurement/reset. Fragment signed outcome means include QPD measurement parity using the installed addon's reconstruction routine. The reconstructed uncut observable is checked against its exact statevector expectation for every partition (atol 1e-9). A measurement/reset self-check runs first.

For term t with coefficient c_t, pair independent fragment outcomes into Y_t in {-1,+1}. Its exact mean is m_t=mu_A,t mu_B,t and variance is 1-m_t^2. Different terms use independent executions. With n_t paired shots,

Var(estimate) = sum_t c_t^2 (1-m_t^2)/n_t.

For continuous Neyman allocation with N=sum n_t, the optimum is (sum |c_t| sqrt(1-m_t^2))^2/N. Each pair costs two fragment executions, so the JSON reports twice this numerator as variance_times_fragment_budget.

**This is not Qiskit's product-of-fragment-sample-means estimator.** For that estimator, a term's variance is instead

(mu_A^2+sigma_A^2/n_A)(mu_B^2+sigma_B^2/n_B)-mu_A^2 mu_B^2.

It includes a finite-budget cross term, and allocation is not the same Neyman formula. Therefore this screen does not explain or invalidate the earlier 1.69 RMSE observation. Continuous allocation also omits integer minimum-shot constraints, pilot cost, and uncertainty in variance estimation. No finite-shot performance claim is made.

## Preliminary prior art from retrieved full HTML

ShotQC: https://arxiv.org/html/2412.17704

Direct text: "Accordingly, we assume that the circuit partition has been optimally determined in advance by cut-finding algorithms."

Next paragraph explicitly formulates the objective given a circuit and its partition. This distinguishes its shot allocation / cut-parameter optimization from direct variance-aware placement. Nevertheless, it already refutes the broad motivation that everyone only optimizes gamma: variance-aware reconstruction is established. No PDF equation-number citation was added.

State-dependent framework: https://arxiv.org/html/2506.05722

Retrieved text describes initial-state-dependent optimization, measure-state-dependent optimization, biased observable selection, and non-separate circuit cutting. This pass has not established whether every algorithmic choice can be distinguished from variance-aware cut placement; full close reading remains pending. Its references include Online Detection of Golden Circuit Cutting Points, another necessary lead. Two papers do not establish novelty.

## Decision

Candidate A is **unsupported by the first screen**, not definitively dead. The next discriminating check would use the actual product-of-means estimator at a fixed integer budget, then varied entangling topologies and 6-qubit circuits. This initial run is limited to four qubits and is not the requested full 4–8-qubit study. Do not reuse the paired-shot result as exact optimal variance for the existing Qiskit experiment.
