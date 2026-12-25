# CertiCut

Code, benchmark data, and manuscript sources for **Representation-Aware Circuit Cutting: Limits of Local Normalization and Cheaper Cuts for Multi-Controlled Gates** (Trong Hung Phung).

## Overview

Under the independent gate-level quasiprobability-decomposition (QPD) model of Qiskit Addon Cutting, equivalent gate-level representations of the same unitary can have different optimal cuts. This repository provides:

- exact capacitated $K$-way partition MIPs and exhaustive solvers (`certicut/optimization/`);
- set-level regret ($\Delta$, $\Delta^{\max}$) between representations and a scale-invariant $\ell_1$ stability certificate;
- two-qubit block consolidation with Weyl-formula cost checks;
- executable four-qubit circuits on which no tested compiler pass removes the representation dependence;
- **representation-aware cut finding (RACF)**, which chooses each multi-qubit gate's decomposition (Sleator–Weinfurter orderings and Gray-code networks, ancilla-free or one-ancilla ZX cuts, an ancilla-free chain cut of multi-controlled phases, and an ancilla rewrite for controlled phases with other angles) jointly with the partition (`certicut/optimization/racf.py`);
- benchmarks on four hardware gate sets, finite-shot QPD simulations, and a QAOA amortization experiment.

## Quick start

Validated with Python 3.11.9, Qiskit 2.5.1, Qiskit Addon Cutting 0.10.0, Qiskit Aer 0.17.2, PySCIPOpt 6.2.1 (SCIP 10.0.2), MQT Bench 2.2.2, and MQT QCEC 3.10.0.

```powershell
py -3.11 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -r requirements-lock.txt
.\.venv\Scripts\python.exe reproducibility\verify_environment.py
.\.venv\Scripts\python.exe scripts\reproduce_all.py
```

`reproduce_all.py` rebuilds every table and figure from the stored results, compiles both PDFs (if `latexmk` is installed), and runs the tests. Add `--full` to rerun all experiments first (several hours), or `--list` to print which script produces each table and figure.

## Experiment runners

| Script | Paper artifact |
| --- | --- |
| `scripts/run_racf_phase2_hardware_bases.py` | Table IV: four hardware gate sets, primitive vs consolidated vs RACF |
| `scripts/run_racf_phase2_supplement.py` | Regime counts and per-gate-set `find_cuts` |
| `scripts/run_racf_benchmark.py` | Table V and the full RACF table (Appendix C) |
| `scripts/run_racf_phase3_finite_shot.py` | Fig. 4: predicted vs observed RMSE |
| `scripts/run_racf_zx_finite_shot.py` | Sect. VI-D and Appendix D: finite-shot run of the ancilla-free direct cuts (chain cut and Ufrecht et al.) |
| `scripts/run_chain_cut_dynamic.py` | Sect. VI-D and Appendix D: chain cut executed as dynamic circuits (nested `if_test`, no ancilla) |
| `scripts/run_racf_ablation.py` | Sect. VI-C: RACF against a fixed direct-cut rule and a two-stage choice |
| `scripts/run_racf_cost_checks.py` | Sect. V-D and VI-B: optimum over all two-qubit candidates after consolidation, and the CCZ cost at which each adder becomes executable |
| `scripts/run_racf_fragment_family.py` | Table VII: circuits whose controlled phases join three fragments |
| `scripts/run_racf_wire_mip.py` | Sect. VI-C and Appendix C: RACF with gate and wire cuts in one MIP (`certicut.optimization.racf_wire`) |
| `scripts/run_chain_cut_optimality.py` | Sect. V-C and Appendix A: numerical search for ancilla-free cuts cheaper than the chain cut that also use one round of adaptive measurements between two outcome-independent unitaries. For CCZ none exists; `tests/test_ccz_optimality_proof.py` checks each step of the proof |
| `scripts/run_ccz_multi_round_cut.py` | Sect. V-C and Appendix A: numerical cut of CCZ with a further unitary between two rounds of measurements (overhead 12.03); `--verify` checks the stored cut |
| `scripts/run_chain_cut_noise.py` | Sect. V-C, VI-D and Appendix D: CX count of the CCZ cuts, and their worst-case bias under gate noise and unequal readout errors |
| `scripts/run_racf_wire_mip.py --locc` | Sect. VI-C: wire cuts with classical communication (cost 9) on the 20 gate-set circuits |
| `scripts/run_chain_cut_readout.py` | Appendix D: exact effect of mid-circuit readout errors on the CCZ cuts |
| `scripts/verify_conditioned_ccz_cut.py` | Sect. V-C: checks the numerical CCZ cut with conditioned gates (overhead 11.75) |
| `scripts/run_stability_amortization.py` | Table VIII and Fig. 5: stability-certificate amortization |
| `scripts/run_normalization_limits_benchmark.py` | Table II and Fig. 3: CCP and Toffoli counterexamples across eight pipelines |
| `scripts/run_locc_wire_cut_check.py` | LOCC wire-cut enumeration |
| `scripts/run_benchmarks.py` | 96-pair MQT Bench study (regime counts in Sect. III) |
| `scripts/run_taxonomy_and_scaling_benchmark.py` | Three-regime taxonomy, modular $n=12$–$24$ circuits, noise tables |
| `scripts/run_block_consolidation_benchmark.py`, `scripts/run_weyl_cost_check.py` | Block consolidation (53 configurations) and Weyl-cost check |
| `scripts/run_scale_swap_qaoa_benchmark.py` | Weighted QAOA sweep and QPE ablations |
| `scripts/run_finite_shot_and_find_cuts.py`, `scripts/run_grover_statevector_check.py` | Earlier finite-shot tables, QPE `find_cuts`, Grover checks |
| `scripts/make_paper_tables.py`, `scripts/make_ieee_bib.py` | LaTeX tables from JSON; IEEE bibliography with DOIs |
| `scripts/verify_references.py` | Checks all references against Crossref, DataCite, and arXiv |

## Repository layout

```text
certicut/             Core package (ingestion, QPD costs, interaction graphs, MIP/exact solvers, RACF)
scripts/              Experiment runners, table generators, reproduce_all.py
results/              JSON outputs and SHA-256 release manifest (results/final_manifest.json)
paper/                Manuscript (certicut.tex, IEEEtran), figures, tables
reproducibility/      Pinned environment notes and verification script
tests/                Unit tests and manuscript-to-data regression tests
```

## Archive and citation

The software and data archive is maintained under Zenodo Concept DOI [`10.5281/zenodo.21991465`](https://doi.org/10.5281/zenodo.21991465). See [`CITATION.cff`](CITATION.cff) for citation metadata, [`RELEASE_NOTES_v4.0.0.md`](RELEASE_NOTES_v4.0.0.md) for changes, and `results/final_manifest.json` for checksums.
