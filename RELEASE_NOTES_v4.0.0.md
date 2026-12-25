# CertiCut v4.0.0 — Representation-Aware Circuit Cutting

This release accompanies the manuscript

> **Representation-Aware Circuit Cutting: Limits of Local Normalization and Cheaper Cuts for Multi-Controlled Gates**
> Trong Hung Phung (2026)

Concept DOI (resolves to the latest release): `10.5281/zenodo.21991465`

## What is new since v3.0.0

- **Representation-aware cut finding (RACF).** `certicut/optimization/racf.py` solves one MIP for the partition and for each multi-qubit gate's decomposition. Candidates: all Sleator–Weinfurter orderings of CCP/CCZ/CCX and their four-qubit recursive forms, the lowered form, ancilla-free ZX cuts (Ufrecht et al.), an ancilla-free chain cut (below), and one-ancilla ZX cuts (Schumann et al.). For CCP and C^3P with an angle other than pi, the one-ancilla mode also offers an ancilla rewrite that cuts a single CP(alpha) (`and_ancilla_realization`). Ancillas can be an extra qubit of width or, with `count_ancillas_in_capacity=True`, count against fragment capacity. `certicut/circuits/racf_natural.py` holds the benchmark circuits and a verified three-qubit lifter for already-lowered circuits. Every chosen plan is consolidated again and re-scored with Qiskit.
- **Four hardware gate sets.** `certicut/costs/hardware_bases.py` and `scripts/run_racf_phase2_hardware_bases.py` compile 20 circuits to CZ, ECR, sqrt(iSWAP), and RZZ and compare primitive, consolidated, and RACF optima. `scripts/run_racf_phase2_supplement.py` adds per-gate-set `find_cuts` and regime counts.
- **Finite-shot validation.** `scripts/run_racf_phase3_finite_shot.py` and `certicut/qiskit_bridge/finite_shot_prediction.py` compare predicted and observed RMSE for fixed and RACF plans, ideal and noisy. Each fragment circuit runs as its own Aer job; every point, trial, and job gets its own stream from `numpy.random.SeedSequence(...).spawn()` (200 trials). The first run, which reused integer seeds 0..99 for every point, is kept as `results/racf/racf_phase3_finite_shot_seeds0-99.json` (`--legacy-seeds`). A batched single-seed run is kept in `results/racf/racf_phase3_finite_shot_batched_sampler.json` to document the shared-random-number artefact.
- **RACF on the compiled circuit.** `scripts/run_racf_benchmark.py` solves every instance twice, on the logical circuit and on Qiskit's level-3 compiled circuit (the lifter turns three-qubit blocks back into logical gates and keeps Qiskit's form as a candidate), and reports the better plan, so RACF is never worse than "Compiled". Compilation uses `qubits_initially_zero=False`, so Qiskit cannot borrow idle qubits as clean helpers (this changed only the C3X bridges); the compiled circuit is checked to be unitary-equivalent to the logical one for n ≤ 12.
- **Ancilla-free chain cut.** A multi-controlled phase split m | n over two fragments is cut without ancillas or classical communication (`certicut/costs/chain_cut.py`), e.g. Gamma = ((22 + sqrt(97)) / 9)^2 = 12.52 for CCZ against 20.25 for Ufrecht et al. It needs mid-circuit measurements chosen from earlier outcomes and, on a side with two or more gate qubits, random local unitaries. It is offered in both direct-cut modes, so the one-ancilla results can no longer be worse than the ancilla-free ones for a single gate.
- **Finite-shot direct cuts.** `certicut/qiskit_bridge/zx_cut.py` executes the chain cut and the 16-term CCZ cut of Ufrecht et al.; `scripts/run_racf_zx_finite_shot.py` compares their RMSE with each other and with the two-qubit plans.
- **Seed check of the first finite-shot run.** `scripts/run_finite_shot_seed_check.py` examines the noise-free deficit of the first run (shared seeds 0..99): it samples the estimator classically from exact fragment expectations (20,000 trials per point), reruns Aer on fresh seeds (all 24 noise-free points with 100 trials, three points with 1,000), and computes the null distribution of the 24-point mean. Output: `results/racf/finite_shot_seed_check.json`.
- **Paper-number check.** `scripts/check_paper_numbers.py` regenerates every table and compares each number with `paper/tables`, and recomputes 130 numbers quoted in the text of the paper from the JSON results.
- **Optimality of the CCZ chain cut.** The paper proves that 12.52 is optimal among ancilla-free cuts with one round of measurements, no resets or conditioned gates, and no communication between fragments. `tests/test_ccz_optimality_proof.py` checks the steps numerically. `scripts/run_ccz_multi_round_cut.py` and `scripts/verify_conditioned_ccz_cut.py` verify cheaper cuts outside this class (12.03 and 11.75).
- **Gate and wire cuts in one MIP.** `scripts/run_racf_wire_mip.py` adds wire cuts, with or without classical communication between the fragments.
- **Cost checks.** `scripts/run_racf_cost_checks.py` enumerates all candidate combinations of 15 small circuits after consolidation, computes how cheap a CCZ cut must be to make a circuit executable, and bounds the numerical chain-cut cost over all rotation angles.
- **Multi-fragment circuits.** `scripts/run_racf_fragment_family.py` compares RACF with cutting every gate directly and with lowering every gate on 80 random circuits cut into three to six fragments.
- **Noise in the chain cut.** `scripts/run_chain_cut_readout.py` and `scripts/run_chain_cut_noise.py` compute the bias caused by readout errors and gate noise.
- **LOCC wire-cut check.** `scripts/run_locc_wire_cut_check.py` enumerates mixed plans with up to three LOCC wire cuts at width two.
- **Stability-certificate amortization.** `scripts/run_stability_amortization.py` replays COBYLA trajectories of weighted QAOA (n = 16, 20, 24, 28, p = 2, 3, all exact statevector) and measures how many cut-finding solves the scale-invariant certificate saves: 65–99% of steps certified, median solver-time speedup 1.8× (range 1.4–55.1×; 1.6× without the one truncated run, 1.4–1.6× at n = 24 and 28), 1,931 of 2,254 steps certified, each confirmed optimal by a fresh MIP solve. Seven of eight COBYLA runs converged; n = 20, p = 3 stopped at maxiter = 1000. The earlier n = 28 rows used transferred n = 24 angles and were replaced by exact n = 28 runs.
- **One-command reproduction.** `scripts/reproduce_all.py` regenerates all tables (`scripts/make_paper_tables.py`), copies figures, builds both PDFs, and runs the tests; `--full` reruns every experiment first; `--list` prints the artifact map.
- **Reference check.** `scripts/verify_references.py` and `scripts/audit_references_live.py` check every bibliography entry against Crossref, DataCite, and arXiv (DOI, title, authors, year, retraction flags) and write `results/reference_check.json` and `results/audits/REFERENCES_LIVE_AUDIT.md`. Set `CROSSREF_MAILTO` to use Crossref's polite pool.
- **Manuscript.** Rewritten for IEEE Transactions on Quantum Engineering (`paper/certicut.tex`, IEEEtran), with the proofs and protocols in appendices. `scripts/make_ieee_bib.py` derives `paper/references_ieee.bib` so the IEEE style prints DOIs and arXiv IDs.
- **Packaging fix.** The eight v3 benchmark runners were excluded by `.gitignore` under outdated names; they are now tracked.

## Validation

- `python -m pytest -q` (see `results/final_manifest.json` for the count at release time)
- `python scripts/reproduce_all.py` from a clean clone
- `python scripts/check_paper_numbers.py` (tables and quoted numbers against the stored results)
- SHA-256 checksums of all manuscript-critical files in `results/final_manifest.json`

## Environment

Python 3.11.9, Qiskit 2.5.1, Qiskit Addon Cutting 0.10.0, Qiskit Aer 0.17.2, PySCIPOpt 6.2.1 / SCIP 10.0.2, MQT Bench 2.2.2, MQT QCEC 3.10.0. Pinned in `requirements-lock.txt`.
