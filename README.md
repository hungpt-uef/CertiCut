# CertiCut

Code, benchmark data, and manuscript sources for **Representation-Sensitive Circuit Cutting: Block Normalization and Its Limits** (Phung Trong Hung & Huong Bui).

## Overview

Under an independent gate-level quasiprobability-decomposition (QPD) cutting model, semantically equivalent gate-level representations of the same logical unitary can induce disjoint optimal fragment placements. This repository provides:

- Exact capacitated $K$-way MIP and exhaustive partition solvers (`certicut/optimization/`),
- Set-level cross-representation regret evaluation and scale-invariant $\ell_1$ perturbation bounds,
- Two-qubit block consolidation (`Collect2qBlocks` + `ConsolidateBlocks`) and independent Weyl-decomposition single-gate QPD cost verification across 50,049 gate occurrences,
- Executable multi-qubit counterexamples—Sleator–Weinfurter $\mathrm{CCP}(\alpha)_{0,1,2}\cdot R_{ZZ}(\pi/16)_{2,3}$ and Toffoli carry-fanout $\mathrm{CCX}_{0,1,2}\cdot\mathrm{CX}_{2,3}$—across eight compiler pipelines, certified global-optimality `find_cuts` runs (`minimum_reached=True`), and unbiased Monte Carlo QPD finite-shot simulations.

## Quick start (verify all manuscript tables and claims in under 1 minute)

Validated with Python 3.11.9, Qiskit 2.5.1, Qiskit Addon Cutting 0.10.0, Qiskit Aer 0.17.2, PySCIPOpt 6.2.1, SCIP 10.0.2, MQT Bench 2.2.2, and MQT QCEC 3.10.0.

```powershell
py -3.11 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -r requirements-lock.txt
.\.venv\Scripts\python.exe reproducibility\verify_environment.py
.\.venv\Scripts\python.exe -m pytest -q
```

## Reproducing the benchmark suites

All manuscript tables and figures can be reproduced from the top-level runners in `scripts/`:

| Script | Scope |
| --- | --- |
| `scripts/run_benchmarks.py` | 96-instance MQT Bench cross-representation benchmark (Table 1 & Table 2) |
| `scripts/run_grover_statevector_check.py` | Independent Qiskit Aer Haar-random statevector equivalence check for deep Grover pairs (`n=12, 14, 16`) |
| `scripts/run_block_consolidation_benchmark.py` | 53-configuration two-qubit block consolidation evaluation (Table 3) |
| `scripts/run_weyl_cost_check.py` | Independent Weyl-decomposition QPD extent check across 50,049 gate occurrences |
| `scripts/run_normalization_limits_benchmark.py` | Commuting rewrites, $\mathrm{CCP}(\alpha)$ & Toffoli carry-fanout counterexamples across 8 pipelines, certified `find_cuts`, and seed-8 resynthesis checks (Table 4) |
| `scripts/run_scale_swap_qaoa_benchmark.py` | Scale-invariant perturbation bounds, QPE virtual-SWAP ablation, non-uniform weighted QAOA sweep, and Grover relative-tolerance checks |
| `scripts/run_finite_shot_and_find_cuts.py` | 100-trial full-term and unbiased Monte Carlo QPD ideal-Aer finite-shot simulations (Table 6) and QPE `find_cuts` comparison |
| `scripts/run_taxonomy_and_scaling_benchmark.py` | Three-regime ($\Delta^{\min}, \Delta^{\max}$) taxonomy, $K\ge3$ orbitope ablation, `wire_lo=True` `find_cuts`, generic-state and depolarizing-noise Monte Carlo (Table 7), and scalable modular $n=12$--$24$ circuits (Table 5) |

## Repository layout

```text
certicut/             Core Python package (ingestion, QPD costs, interaction graphs, MIP/exact solvers)
scripts/              Benchmark and verification runners
results/              JSON outputs and SHA-256 release manifest (results/final_manifest.json)
paper/                LaTeX manuscript (paper/certicut.tex), figures, and compiled PDF (paper/certicut.pdf)
reproducibility/      Pinned environment notes and verification script
tests/                Unit tests and manuscript-to-data regression tests (182 tests)
```

## Archive and citation

The software and data archive is maintained under Zenodo Concept DOI [`10.5281/zenodo.21991465`](https://doi.org/10.5281/zenodo.21991465). See [`CITATION.cff`](CITATION.cff) for citation metadata and `results/final_manifest.json` for SHA-256 checksums of all manuscript-critical files.
