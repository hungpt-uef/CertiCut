# Phase 4 Report: Online Amortization of Proposition 1 Stability Certificates

- **Median end-to-end speedup (eager $\ell_1$, incl. no-good $m_b$ MIP):** **0.50×** (max **16.32×**)
- **Median end-to-end speedup (lazy $\ell_1$, incl. no-good $m_b$ MIP):** **0.62×** (max **13.64×**)
- **False certifications across all steps & protocols:** **0**
- **Plan decision rule ($\ge 2\times$ median threshold):** `MOVE_TO_SUPPLEMENTARY`

| Trajectory | $n,K,p$ | Steps | Baseline SCIP | Eager Cert. | Eager $m_b$ | Eager Speedup | Lazy Cert. | Lazy $m_b$ | Lazy Speedup |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Clustered QAOA n=16 K=2 p=2 (COBYLA) | (16,2,2) | 60 | 0.90 s | 59/60 (98.3%) | 0.55 s | **1.61×** | 58/60 (96.7%) | 0.58 s | **1.48×** |
| Clustered QAOA n=16 K=3 p=2 (COBYLA) | (16,3,2) | 60 | 14.41 s | 59/60 (98.3%) | 0.69 s | **16.32×** | 58/60 (96.7%) | 0.56 s | **13.64×** |
| 3-Reg QAOA n=16 K=2 p=2 (COBYLA) | (16,2,2) | 60 | 10.83 s | 15/60 (25.0%) | 11.00 s | **0.56×** | 15/60 (25.0%) | 6.35 s | **0.74×** |
| Clustered QAOA n=20 K=2 p=2 (SPSA) | (20,2,2) | 40 | 0.74 s | 35/40 (87.5%) | 4.52 s | **0.16×** | 34/40 (85.0%) | 4.12 s | **0.18×** |
| Clustered QAOA n=20 K=3 p=2 (SPSA) | (20,3,2) | 40 | 33.13 s | 0/40 (0.0%) | 34.90 s | **0.50×** | 0/40 (0.0%) | 21.43 s | **0.62×** |
| 3-Reg QAOA n=20 K=2 p=2 (SPSA) | (20,2,2) | 40 | 9.80 s | 2/40 (5.0%) | 10.86 s | **0.48×** | 2/40 (5.0%) | 8.20 s | **0.56×** |
| Clustered QAOA n=24 K=2 p=2 (SPSA) | (24,2,2) | 40 | 0.75 s | 31/40 (77.5%) | 9.15 s | **0.08×** | 30/40 (75.0%) | 9.31 s | **0.08×** |
| Clustered QAOA n=24 K=3 p=2 (SPSA) | (24,3,2) | 40 | 19.03 s | 37/40 (92.5%) | 6.37 s | **2.50×** | 36/40 (90.0%) | 6.70 s | **2.28×** |
| Clustered QAOA n=30 K=2 p=3 (SPSA) | (30,2,3) | 40 | 0.96 s | 39/40 (97.5%) | 1.90 s | **0.50×** | 38/40 (95.0%) | 1.71 s | **0.55×** |
