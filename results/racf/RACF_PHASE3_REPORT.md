# RACF Phase 3 - finite-shot and noisy validation (Sec. 6.3)

Protocol: pooled multinomial QPD Monte Carlo, N_MC = 1365, 100 seeded trials (multinomial rng 10000+seed, every fragment subexperiment run as its own Aer SamplerV2 job with an independent seed). Noise: depolarizing p1 = 0.001 on rz/sx/x, p2 = 0.01 on cx, no readout error. Predicted RMSE = sqrt(exact pooled variance + bias^2) from exact (density-matrix) fragment expectations. Observed RMSE CI: 10,000-resample bootstrap (seed 2026).

## Plans

| Case | n | Plan | Partition | Gamma (optimizer) | Gamma (enumerated terms) | #terms | #cut gates |
|---|---:|---|---|---:|---:|---:|---:|
| CCP(pi/4)*RZZ | 4 | fixed | 0110 | 13.950 | 13.950 | 1296 | 4 |
| CCP(pi/4)*RZZ | 4 | racf | 0011 | 7.218 | 7.218 | 216 | 3 |
| CCP(pi/2)*RZZ | 4 | fixed | 0110 | 58.500 | 58.500 | 1296 | 4 |
| CCP(pi/2)*RZZ | 4 | racf | 0011 | 30.270 | 30.270 | 216 | 3 |
| CCZ*RZZ | 4 | fixed | 0110 | 382.645 | 382.645 | 1296 | 4 |
| CCZ*RZZ | 4 | racf | 0011 | 197.995 | 197.995 | 216 | 3 |
| Toffoli carry-fanout | 4 | fixed | 0110 | 1781.955 | 1781.955 | 1296 | 4 |
| Toffoli carry-fanout | 4 | racf | 0011 | 197.995 | 197.995 | 216 | 3 |
| Modular CCP(pi/4) n=8 | 8 | fixed | 00011011 | 13.950 | 13.950 | 1296 | 4 |
| Modular CCP(pi/4) n=8 | 8 | racf | 00001111 | 7.218 | 7.218 | 216 | 3 |
| TFIM grid n=6 (1 step) | 6 | fixed | 000111 | 72.559 | 72.559 | 216 | 3 |
| TFIM grid n=6 (1 step) | 6 | racf | 000111 | 72.559 | 72.559 | 216 | 3 |

## Predicted vs observed RMSE

| Case | Observable | Plan | Setting | Pred. RMSE | Obs. RMSE [95% CI] | inside CI | Pred. bias |
|---|---|---|---|---:|---|:---:|---:|
| CCP(pi/4)*RZZ | X_0 X_{n-1} | fixed | ideal | 0.0917 | 0.0949 [0.0792, 0.1116] | yes | -0.0000 |
| CCP(pi/4)*RZZ | X_0 X_{n-1} | fixed | noisy | 0.0912 | 0.0898 [0.0797, 0.0996] | yes | -0.0033 |
| CCP(pi/4)*RZZ | X_0 X_{n-1} | racf | ideal | 0.0397 | 0.0391 [0.0334, 0.0447] | yes | -0.0000 |
| CCP(pi/4)*RZZ | X_0 X_{n-1} | racf | noisy | 0.0387 | 0.0394 [0.0340, 0.0446] | yes | -0.0059 |
| CCP(pi/4)*RZZ | Z^n | fixed | ideal | 0.0876 | 0.0742 [0.0653, 0.0829] | NO | -0.0000 |
| CCP(pi/4)*RZZ | Z^n | fixed | noisy | 0.0888 | 0.0835 [0.0695, 0.0979] | yes | -0.0218 |
| CCP(pi/4)*RZZ | Z^n | racf | ideal | 0.0668 | 0.0567 [0.0502, 0.0628] | NO | -0.0000 |
| CCP(pi/4)*RZZ | Z^n | racf | noisy | 0.0702 | 0.0674 [0.0588, 0.0757] | yes | -0.0272 |
| CCP(pi/2)*RZZ | X_0 X_{n-1} | fixed | ideal | 0.1826 | 0.1586 [0.1362, 0.1800] | NO | +0.0000 |
| CCP(pi/2)*RZZ | X_0 X_{n-1} | fixed | noisy | 0.1814 | 0.1791 [0.1582, 0.1995] | yes | -0.0035 |
| CCP(pi/2)*RZZ | X_0 X_{n-1} | racf | ideal | 0.0763 | 0.0693 [0.0590, 0.0792] | yes | -0.0000 |
| CCP(pi/2)*RZZ | X_0 X_{n-1} | racf | noisy | 0.0745 | 0.0782 [0.0662, 0.0902] | yes | -0.0059 |
| CCP(pi/2)*RZZ | Z^n | fixed | ideal | 0.1886 | 0.1805 [0.1565, 0.2053] | yes | +0.0000 |
| CCP(pi/2)*RZZ | Z^n | fixed | noisy | 0.1872 | 0.1843 [0.1617, 0.2058] | yes | -0.0226 |
| CCP(pi/2)*RZZ | Z^n | racf | ideal | 0.1401 | 0.1383 [0.1185, 0.1572] | yes | -0.0000 |
| CCP(pi/2)*RZZ | Z^n | racf | noisy | 0.1386 | 0.1350 [0.1177, 0.1513] | yes | -0.0259 |
| CCZ*RZZ | X_0 X_{n-1} | fixed | ideal | 0.4603 | 0.4432 [0.3874, 0.4963] | yes | -0.0000 |
| CCZ*RZZ | X_0 X_{n-1} | fixed | noisy | 0.4571 | 0.4844 [0.4083, 0.5575] | yes | -0.0044 |
| CCZ*RZZ | X_0 X_{n-1} | racf | ideal | 0.1875 | 0.1800 [0.1582, 0.2015] | yes | -0.0000 |
| CCZ*RZZ | X_0 X_{n-1} | racf | noisy | 0.1842 | 0.1582 [0.1408, 0.1746] | NO | -0.0060 |
| CCZ*RZZ | Z^n | fixed | ideal | 0.4961 | 0.4911 [0.4125, 0.5742] | yes | -0.0000 |
| CCZ*RZZ | Z^n | fixed | noisy | 0.4908 | 0.4962 [0.4306, 0.5584] | yes | -0.0236 |
| CCZ*RZZ | Z^n | racf | ideal | 0.3627 | 0.3746 [0.3278, 0.4214] | yes | +0.0000 |
| CCZ*RZZ | Z^n | racf | noisy | 0.3545 | 0.3863 [0.3353, 0.4373] | yes | -0.0278 |
| Toffoli carry-fanout | X_0 X_{n-1} | fixed | ideal | 0.9571 | 0.9062 [0.8017, 1.0081] | yes | -0.0000 |
| Toffoli carry-fanout | X_0 X_{n-1} | fixed | noisy | 0.9536 | 0.9391 [0.8244, 1.0484] | yes | -0.0026 |
| Toffoli carry-fanout | X_0 X_{n-1} | racf | ideal | 0.1850 | 0.1811 [0.1578, 0.2051] | yes | +0.0000 |
| Toffoli carry-fanout | X_0 X_{n-1} | racf | noisy | 0.1815 | 0.1737 [0.1526, 0.1937] | yes | -0.0035 |
| Toffoli carry-fanout | Z^n | fixed | ideal | 0.9460 | 0.8835 [0.7612, 1.0061] | yes | -0.0000 |
| Toffoli carry-fanout | Z^n | fixed | noisy | 0.9381 | 0.8916 [0.7557, 1.0330] | yes | -0.0211 |
| Toffoli carry-fanout | Z^n | racf | ideal | 0.3341 | 0.3104 [0.2713, 0.3473] | yes | -0.0000 |
| Toffoli carry-fanout | Z^n | racf | noisy | 0.3287 | 0.3322 [0.2916, 0.3732] | yes | -0.0230 |
| Modular CCP(pi/4) n=8 | X_0 X_{n-1} | fixed | ideal | 0.0436 | 0.0464 [0.0403, 0.0523] | yes | -0.0000 |
| Modular CCP(pi/4) n=8 | X_0 X_{n-1} | fixed | noisy | 0.0433 | 0.0474 [0.0415, 0.0533] | yes | -0.0002 |
| Modular CCP(pi/4) n=8 | X_0 X_{n-1} | racf | ideal | 0.0232 | 0.0205 [0.0170, 0.0240] | yes | -0.0000 |
| Modular CCP(pi/4) n=8 | X_0 X_{n-1} | racf | noisy | 0.0229 | 0.0220 [0.0193, 0.0246] | yes | -0.0002 |
| Modular CCP(pi/4) n=8 | Z^n | fixed | ideal | 0.0762 | 0.0656 [0.0572, 0.0738] | NO | -0.0000 |
| Modular CCP(pi/4) n=8 | Z^n | fixed | noisy | 0.0739 | 0.0707 [0.0612, 0.0803] | yes | -0.0107 |
| Modular CCP(pi/4) n=8 | Z^n | racf | ideal | 0.0578 | 0.0650 [0.0562, 0.0736] | yes | +0.0000 |
| Modular CCP(pi/4) n=8 | Z^n | racf | noisy | 0.0549 | 0.0529 [0.0464, 0.0591] | yes | -0.0119 |
| TFIM grid n=6 (1 step) | X_0 X_{n-1} | fixed | ideal | 0.1489 | 0.1389 [0.1199, 0.1575] | yes | +0.0000 |
| TFIM grid n=6 (1 step) | X_0 X_{n-1} | fixed | noisy | 0.1443 | 0.1465 [0.1279, 0.1651] | yes | +0.0005 |
| TFIM grid n=6 (1 step) | X_0 X_{n-1} | racf | ideal | 0.1489 | 0.1389 [0.1199, 0.1575] | yes | +0.0000 |
| TFIM grid n=6 (1 step) | X_0 X_{n-1} | racf | noisy | 0.1443 | 0.1465 [0.1279, 0.1651] | yes | +0.0005 |
| TFIM grid n=6 (1 step) | Z^n | fixed | ideal | 0.1329 | 0.1177 [0.1035, 0.1323] | NO | -0.0000 |
| TFIM grid n=6 (1 step) | Z^n | fixed | noisy | 0.1297 | 0.1375 [0.1171, 0.1576] | yes | -0.0266 |
| TFIM grid n=6 (1 step) | Z^n | racf | ideal | 0.1329 | 0.1177 [0.1035, 0.1323] | NO | -0.0000 |
| TFIM grid n=6 (1 step) | Z^n | racf | noisy | 0.1297 | 0.1375 [0.1171, 0.1576] | yes | -0.0266 |

## RACF vs fixed representation (paired by seed)

| Case | Observable | Setting | RMSE fixed / RACF (obs.) [95% CI] | pred. ratio | Gamma ratio sqrt |
|---|---|---|---|---:|---:|
| CCP(pi/4)*RZZ | X_0 X_{n-1} | ideal | 2.427 [1.959, 3.015] | 2.312 | 1.390 |
| CCP(pi/4)*RZZ | X_0 X_{n-1} | noisy | 2.278 [1.909, 2.743] | 2.357 | 1.390 |
| CCP(pi/4)*RZZ | Z^n | ideal | 1.309 [1.126, 1.520] | 1.310 | 1.390 |
| CCP(pi/4)*RZZ | Z^n | noisy | 1.239 [1.006, 1.510] | 1.265 | 1.390 |
| CCP(pi/2)*RZZ | X_0 X_{n-1} | ideal | 2.288 [1.841, 2.857] | 2.392 | 1.390 |
| CCP(pi/2)*RZZ | X_0 X_{n-1} | noisy | 2.291 [1.896, 2.809] | 2.437 | 1.390 |
| CCP(pi/2)*RZZ | Z^n | ideal | 1.305 [1.085, 1.589] | 1.346 | 1.390 |
| CCP(pi/2)*RZZ | Z^n | noisy | 1.365 [1.146, 1.635] | 1.351 | 1.390 |
| CCZ*RZZ | X_0 X_{n-1} | ideal | 2.462 [2.056, 2.942] | 2.455 | 1.390 |
| CCZ*RZZ | X_0 X_{n-1} | noisy | 3.062 [2.514, 3.650] | 2.481 | 1.390 |
| CCZ*RZZ | Z^n | ideal | 1.311 [1.052, 1.624] | 1.368 | 1.390 |
| CCZ*RZZ | Z^n | noisy | 1.285 [1.064, 1.557] | 1.385 | 1.390 |
| Toffoli carry-fanout | X_0 X_{n-1} | ideal | 5.003 [4.227, 5.918] | 5.173 | 3.000 |
| Toffoli carry-fanout | X_0 X_{n-1} | noisy | 5.406 [4.599, 6.341] | 5.255 | 3.000 |
| Toffoli carry-fanout | Z^n | ideal | 2.847 [2.366, 3.422] | 2.831 | 3.000 |
| Toffoli carry-fanout | Z^n | noisy | 2.684 [2.177, 3.280] | 2.854 | 3.000 |
| Modular CCP(pi/4) n=8 | X_0 X_{n-1} | ideal | 2.262 [1.839, 2.819] | 1.881 | 1.390 |
| Modular CCP(pi/4) n=8 | X_0 X_{n-1} | noisy | 2.158 [1.817, 2.565] | 1.891 | 1.390 |
| Modular CCP(pi/4) n=8 | Z^n | ideal | 1.009 [0.850, 1.205] | 1.318 | 1.390 |
| Modular CCP(pi/4) n=8 | Z^n | noisy | 1.338 [1.124, 1.588] | 1.344 | 1.390 |
| TFIM grid n=6 (1 step) | X_0 X_{n-1} | ideal | 1.000 [1.000, 1.000] | 1.000 | 1.000 |
| TFIM grid n=6 (1 step) | X_0 X_{n-1} | noisy | 1.000 [1.000, 1.000] | 1.000 | 1.000 |
| TFIM grid n=6 (1 step) | Z^n | ideal | 1.000 [1.000, 1.000] | 1.000 | 1.000 |
| TFIM grid n=6 (1 step) | Z^n | noisy | 1.000 [1.000, 1.000] | 1.000 | 1.000 |

## Aggregate

- Prediction points: 48; predicted RMSE inside observed 95% CI: 41/48.
- Median |log(obs/pred)|: 0.046; max: 0.165.
- Max exact-reconstruction error of sum_i a_i prod_f mu_if vs statevector: 4.94e-15.
- Max |Gamma_terms - Gamma_optimizer| / Gamma_optimizer: 3.26e-14.

## Sampler-seeding artefact (batched single-seed protocol)

Running all subexperiments of a trial in ONE `SamplerV2(seed=seed).run(pubs)` call (the protocol of the original finite-shot audit) lets Aer derive per-circuit/per-shot random streams from overlapping seeds, i.e. common random numbers across QPD terms. With signed QPD coefficients this shrinks the observed variance below the independent-shot value: same cases, same multinomial draws, batched sampler gives observed/predicted RMSE median 0.895 (range 0.764-1.112); predicted RMSE inside the observed 95% CI on only 27/48 points. Raw data: `racf_phase3_finite_shot_batched_sampler.json`.

![parity](fig_phase3_rmse_parity.png)
