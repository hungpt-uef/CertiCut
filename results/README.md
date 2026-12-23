# Result provenance

## Canonical manuscript evidence

The representation-dependence results in the current manuscript are reconstructed from exactly one canonical row-level dataset:

```text
e12_representation_placement_regret.json
```

Its generated aggregate summary is:

```text
e12_canonical_summary.json
```

`final_manifest.json` records the release source commit and SHA-256 hashes of manuscript-critical files.

## Supporting experiments

Other result files in this directory support appendices on optimization scaling, count-versus-QPD comparisons, finite-shot checks, restricted joint-cost checks, and interval verification. They are not merged into the canonical E12 population or used to change its row counts.

## Superseded data

Historical E12 tolerance files and earlier "final evidence" manifests were removed from the current working tree. They remain recoverable through Git history. See `legacy/README.md`.

The current manuscript must not be reconstructed by combining result files from different historical protocol versions.
## QFT single-solution tie audit

`e12_qft_single_solution_tie_audit.json` reproduces the six apparent QFT representation changes obtained by cross-evaluating one optimizer-returned optimum per representation for `n=12,14,16` and `K=2,3`. The largest naive ratio is about `27740.72`. The canonical set-level E12 results for those same six records all have `Delta=0` and `R=1`; the auxiliary audit therefore documents the degeneracy artifact discussed in the manuscript rather than supplying additional positive reversals. Regenerate it with `scripts/audit_qft_single_solution_ties.py`.

## Exact audits of the central representation claims

`e12_qpe14_exhaustive_audit.json` exhaustively enumerates both `n=14` QPE records (`K=2,3`) under the release capacity policy. It independently reproduces the positive representation changes; for the headline `K=2` case it enumerates all 1,716 balanced bipartitions and obtains `R_native_to_cx = 729` with disjoint argmin sets. Regenerate it with `scripts/audit_qpe14_exact.py`.

`e12_qft_exact_set_audit.json` exhaustively enumerates all six QFT cases at `n=12,14,16` and `K=2,3`. Every case has at least one shared optimum across the two representations and zero set-level regret within `1e-10`. Regenerate it with `scripts/audit_qft_exact_sets.py`. Together with `e12_qft_single_solution_tie_audit.json`, this shows that the six large naive cross-evaluation ratios are optimizer-selection artifacts rather than representation-induced changes.

## Block consolidation, Weyl cost, and normalization-limit benchmarks (`upgrade_2026/` and `audits/`)

Files under `results/upgrade_2026/` and `results/audits/` support the block-consolidation, normalization-limit, and finite-shot evaluations in Section 5 of the manuscript:

- `upgrade_2026/block_regrouping_summary.json` (entrypoint `scripts/run_block_consolidation_benchmark.py`): 53-configuration block-consolidation evaluation (the 143 MB raw per-partition score dump is excluded from Git to stay under GitHub's 100 MB limit and is regenerated deterministically by `scripts/run_block_consolidation_benchmark.py`).
- `upgrade_2026/gamma_oracle_audit.json` (`scripts/run_weyl_cost_check.py`): independent Weyl-decomposition optimal single-gate QPD verification across all 50,049 evaluated two-qubit occurrences.
- `upgrade_2026/normalization_limits/{search,repeated,commuting_witness}.json` and `audits/normalization_limits_extended.json` (`scripts/run_normalization_limits_benchmark.py`): controlled four-qubit local-resynthesis evaluation (177/180 strict unitary-verified pairs plus exact error and retention check for the three seed-8 level-3 pairs), repeated-consolidation fixed-point checks, four-pipeline pass evaluation on the commuting example, the executable four-qubit Sleator--Weinfurter multi-qubit counterexample $\mathrm{CCP}(\alpha)_{0,1,2}\cdot R_{ZZ}(\pi/16)_{2,3}$ and Toffoli carry-fanout circuit $\mathrm{CCX}_{0,1,2}\cdot\mathrm{CX}_{2,3}$ across eight compiler pipelines, and certified global-optimality `find_cuts` (`minimum_reached=True`) runs on both executable circuits.
- `audits/scale_swap_qaoa_audit.json` (`scripts/run_scale_swap_qaoa_benchmark.py`): exact scale-invariant stability and regret bounds across all 96 benchmark instances, QPE virtual-SWAP ablations (`(6,2)`, `(14,2)`, `(14,3)`), non-uniform weighted QAOA evaluations ($p=1$ and $p=2$), and relative-tolerance SCIP Stage-2 verification on medium-tier Grover instances.
- `audits/grover_deep_statevector_check.json` (`scripts/run_grover_statevector_check.py`): independent Qiskit Aer Haar-random statevector verification (two deterministic random states per size) for all six deepest Grover pairs (`n=12, 14, 16`, $K\in\{2,3\}$, phase-aligned $\ell_2$ discrepancy $\le 3.83\times 10^{-12}$), bringing independent semantic verification coverage to 96/96 pairs.
- `audits/taxonomy_and_scaling_benchmark.json` (`scripts/run_taxonomy_and_scaling_benchmark.py`): three-regime ($\Delta^{\min},\Delta^{\max}$) taxonomy across all 96 benchmarks plus SWAP-virtualized QPE, SCIP Stage-1/Stage-2 runtimes and $K=3$ orbitope ablation, official `find_cuts` with `wire_lo=True`, generic-state and depolarizing-noise Monte Carlo validation, scalable modular $n\in\{12,16,20,24\}$ circuits, and Grover symmetric baseline control.
- `upgrade_2026/exact_term_shots.json` (`scripts/spike_followup.py shots`), `upgrade_2026/official_find_cuts.json` (`scripts/spike_followup.py cuts`), and `audits/monte_carlo_shots.json` (`scripts/run_finite_shot_and_find_cuts.py`): 100-trial, independent-random-stream full-term and standard unbiased Monte Carlo QPD ideal-Aer finite-shot checks on both the four-qubit example of Fig. 1 and the executable $\mathrm{CCP}(\pi/4)$ counterexample, plus the official Qiskit Addon Cutting `find_cuts` incumbent comparison on QPE `n=14`.
