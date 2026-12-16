# Springer Nature (`sn-jnl`) Q1 Submission Checklist

## CRITICAL PRE-SUBMISSION BLOCKERS (Must Complete Before Clicking Submit)

- [ ] **Sync GitHub & Publish Zenodo `v3.0.0` (BLOCKER):** Currently Concept DOI `10.5281/zenodo.21991465` resolves to stale `v2.0.0` (which displays the old paper title, old 15-page REVTeX description, and mentions an October 2026 Physical Review A resubmission). Before submitting anywhere:
  1. Commit all changes cleanly on Git (`.zenodo.json` and `RELEASE_NOTES_v3.0.0.md` are prepared at repo root with neutral metadata and zero PRA mention).
  2. Run `.\.venv\Scripts\python.exe scripts\generate_release_manifest.py --pytest-passed 183 --pdf-pages <N>` once on the clean commit.
  3. Push to GitHub, verify in an **Incognito** browser window that `https://github.com/hungpt-uef/CertiCut` loads publicly without login or 404, and pin `CertiCut` on `https://github.com/hungpt-uef`.
  4. Publish GitHub release **`v3.0.0`** using `RELEASE_NOTES_v3.0.0.md` so Zenodo archives the latest code/data under Concept DOI `10.5281/zenodo.21991465` (verify in Incognito that the Concept DOI now lands on `v3.0.0` with the current title and all 8 scripts).
- [ ] **Confirm Target Q1 Journal Tier:**
  - **EPJ Quantum Technology** (SCIE & Scopus **Q1**, Gold OA with waiver option): matches the current `sn-jnl` template **100%** — use `submission/final/cover_letter_epjqt.pdf` + `submission/certicut_qip_source.zip` + `paper/certicut.pdf`.
  - **ACM Transactions on Quantum Computing** (JCR **Q1**, Hybrid **0 APC** option) or **IEEE Transactions on Quantum Engineering** (SCIE & Scopus **Q1**): requires converting LaTeX template to `acmart` or `IEEEtran`.
  - **Quantum Information Processing** (Springer `sn-jnl`, Hybrid **0 APC**): ranked Q2/Q3 on 2025–2026 JCR/SCImago — use `submission/final/cover_letter_qip.pdf` only if Q2/Q3 meets your institution's requirements.
- [ ] **Upload Preprint to arXiv (`quant-ph`):** Upload `submission/arxiv/` before or alongside journal submission so referees see the public preprint immediately.

## Scientific & Reproducibility Verification

- [x] Full pytest suite passes on the pinned environment (183 passed, 0 failed).
- [x] `reproducibility/verify_environment.py` passes (Python 3.11.9, Qiskit 2.5.1, Qiskit Addon Cutting 0.10.0, SCIP 10.0.2).
- [x] Main 96-instance benchmark and Table 1 three-regime taxonomy pass regression verification with **96/96 independent mathematical semantic verification** (38 dense `Operator` + 18 MQT QCEC + 40 Haar-random statevector checks including Aer verification of deep Grover $n=12,14,16$ to $\le3.83\times10^{-12}$): 71 Regime I, 17 Regime II (QFT $R^{\max}\approx2.48\times10^8$), 8 Regime III.
- [x] Principal $n=14, K=2$ QPE instance passes `scripts/check_paper_qpe_witness.py` and matches exhaustive + QCEC checks; SWAP-virtualized QPE moves from Regime III to Regime II ($R^{\max}\approx1.14\times10^{10}$ at $(14,3)$) and collapses to Regime I under block consolidation.
- [x] Kaibel--Pfetsch partitioning-orbitope symmetry breaking (`certicut/optimization/k_partition.py`, Eq. 8) reproduces identical optima while cutting B&B nodes up to $3.1\times$ on $K=3$ QFT/QPE; SCIP Stage-1 median runtime is 0.19 s (median 3 nodes).
- [x] Tight arrow-consistent scale-invariant perturbation bounds (Proposition 1, including exact tightness, one-to-many amortization, and cardinality-aware top-$C_{\max}$ tightening remark), maximal two-qubit block-DAG invariance (Proposition 2), and $k$-qubit incompleteness hierarchy (Theorem 1, citing Sleator & Weinfurter 1995 and Barenco et al. 1995) are formally proved and archived.
- [x] Direct quantitative ZX-calculus positioning against Ufrecht et al. (2023, $\Gamma_{\mathrm{ZX}}(\mathrm{CCZ})=20.25$) and Schumann et al. (2025, $\gamma=3, \Gamma=9.00$ for arbitrary MCZ, $22\times$--$198\times$ lower than lowered CCZ/CCX) contrasted against small-angle $\mathrm{CCP}(\pi/4)$ Rep. $A$ ($\Gamma_A^*\approx7.22 < 9.00$).
- [x] Block consolidation (53 configs), Weyl-cost check (50,049 occurrences), controlled resynthesis (180 pairs), four-pipeline commuting check, eight-pipeline executable Sleator--Weinfurter $\mathrm{CCP}(\alpha)$ and Toffoli carry-fanout counterexamples, scalable modular two-cluster circuits ($n\in\{12,16,20,24\}$), certified global-optimality `find_cuts` (`minimum_reached=True`) with both gate-only and wire+gate (`wire_lo=True`, `wire_cuts=0`), and unified ideal + generic rotated state + Aer depolarizing noise Monte Carlo validation with exact pooled-shot variance and 3-subcircuit-per-draw explanation (Tables 6--7) pass `tests/test_manuscript_block_normalization_claims.py`.
- [x] `results/final_manifest.json` regenerated with SHA-256 hashes verified (0 mismatches).

## Springer Nature (`sn-jnl`) Manuscript & Editorial QA

- [x] Uses official Springer Nature LaTeX Authoring Template (`sn-jnl.cls` v3.1, `\documentclass[pdflatex,sn-mathphys-num]{sn-jnl}`, `sn-mathphys-num.bst`).
- [x] 50/50 BibTeX entries live-verified via Crossref & arXiv APIs (including Sleator & Weinfurter 1995, Barenco et al. 1995, Quartz 2022, QWeaver 2026, Liu et al. 2026, ShotQC v4 2026, and exact 8-author Mengoni et al. 2026 with spurious `et al.` removed).
- [x] Dual affiliation `[1,2]` (UEF + HUTECH) for Phung Trong Hung (`hungpt@uef.edu.vn`) and `[2]` (HUTECH) for Huong Bui (`bd.huong@hutech.edu.vn`), matching institutional email domains cleanly.
- [x] Visible prose completely scrubbed of AI-style / QA-jargon red flags (0 `witness`, 0 `audit`, 0 `corpus`, 0 `provenance`, 0 em-dash padding, clean commercial AI disclosure).
- [x] Full `pdflatex -> bibtex -> pdflatex -> pdflatex` build succeeds cleanly (0 BibTeX warnings, 0 `???`, 0 overfull boxes, 0 `Underfull \hbox (badness 10000)`, 0 drifted floats, all embedded PDF URIs intact).
- [x] Color figures (Figures 1, 2, and A1) visually verified standalone, embedded, and in grayscale print simulation (zero clipping, zero label collisions, synchronized `1.04 x 10^6` factor in Fig. A1).
- [x] `paper/certicut.pdf` and `paper/manuscript.pdf` are byte-identical; standalone `submission/certicut_qip_source.zip` (flat 8-file SNAPP bundle) and `submission/arxiv/` both build cleanly.
