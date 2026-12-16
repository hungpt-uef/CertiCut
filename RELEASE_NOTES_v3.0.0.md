# CertiCut v3.0.0 — Reproducibility Release

This release archives the complete source code, automated test suite, and benchmark outputs accompanying the manuscript:

> **Representation-Sensitive Circuit Cutting: Block Normalization and Its Limits**
> Phung Trong Hung and Huong Bui (2026)

Concept DOI (always resolves to the latest release): `10.5281/zenodo.21991465`

## What Is Included in v3.0.0

- **Core solver & library (`certicut/`):** Log-domain independent-QPD interaction-graph modeling, two-stage lexicographic SCIP partitioning MIP with Kaibel–Pfetsch partitioning-orbitope symmetry breaking ($K\ge2$), exhaustive enumeration, and scale-invariant $\ell_1$ perturbation diagnostics.
- **Eight standalone reproduction scripts (`scripts/`):**
  1. `run_benchmarks.py` — Main 96-instance MQT Bench suite across eight circuit families ($n\in\{4..16\}, K\in\{2,3\}$) and count-vs-QPD Draper QFT adder analysis.
  2. `run_grover_statevector_check.py` — Qiskit Aer Haar-random statevector equivalence checks for deep Grover pairs ($n\in\{12,14,16\}$, completing 96/96 independent mathematical verification).
  3. `run_block_consolidation_benchmark.py` — Two-qubit block consolidation (`Collect2qBlocks` + `ConsolidateBlocks`) across 53 configurations.
  4. `run_weyl_cost_check.py` — Machine-precision cross-check of `QPDBasis.kappa` against the optimal single-gate Weyl QPD formula across 50,049 two-qubit gate occurrences ($\le 3.55\times10^{-15}$).
  5. `run_normalization_limits_benchmark.py` — 180 local-resynthesis pairs, four-pipeline commuting checks, eight-pipeline executable Sleator–Weinfurter $\mathrm{CCP}(\alpha)$ and Toffoli carry-fanout counterexamples, and certified `find_cuts` checks.
  6. `run_scale_swap_qaoa_benchmark.py` — Scale-invariant stability bounds, QPE virtual-SWAP ablations, non-uniform weighted-QAOA sweeps, and Grover relative-tolerance checks.
  7. `run_finite_shot_and_find_cuts.py` — Full-term and unbiased Monte Carlo finite-shot QPD sampling on Fig. 1 and $\mathrm{CCP}(\pi/4)$ plus Qiskit `find_cuts` integration.
  8. `run_taxonomy_and_scaling_benchmark.py` — Full 96-instance three-regime taxonomy ($\Delta^{\min}$ & $\Delta^{\max}$), orbitope B&B ablation, official `find_cuts` with `wire_lo=True`, generic four-qubit rotated state and Aer depolarizing noise Monte Carlo validations, and scalable modular $n\in\{12,16,20,24\}$ benchmarks.
- **Automated verification:** 183 passing `pytest` tests (`tests/`), pinned environment check (`reproducibility/verify_environment.py`), and SHA-256 release manifest (`results/final_manifest.json`).
