# RACF Phase 3 - finite-shot and noisy validation (Sec. 6.3)

Protocol: pooled multinomial QPD Monte Carlo, N_MC = 1365, 200 trials; seeds: SeedSequence(20261217, spawn_key=(case, plan, observable, setting)).spawn(trials); per trial one child for the multinomial draw and one per fragment for the Aer job seeds. Every fragment subexperiment runs as its own Aer SamplerV2 job with its own seed. Noise: depolarizing p1 = 0.001 on rz/sx/x, p2 = 0.01 on cx, no readout error. Predicted RMSE = sqrt(exact pooled variance + bias^2) from exact (density-matrix) fragment expectations. Observed RMSE CI: 10,000-resample bootstrap (seed 2026).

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
| CCP(pi/4)*RZZ | X_0 X_{n-1} | fixed | ideal | 0.0917 | 0.0937 [0.0841, 0.1030] | yes | -0.0000 |
| CCP(pi/4)*RZZ | X_0 X_{n-1} | fixed | noisy | 0.0912 | 0.0841 [0.0764, 0.0921] | yes | -0.0033 |
| CCP(pi/4)*RZZ | X_0 X_{n-1} | racf | ideal | 0.0397 | 0.0367 [0.0335, 0.0401] | yes | -0.0000 |
| CCP(pi/4)*RZZ | X_0 X_{n-1} | racf | noisy | 0.0387 | 0.0379 [0.0336, 0.0422] | yes | -0.0059 |
| CCP(pi/4)*RZZ | Z^n | fixed | ideal | 0.0876 | 0.0918 [0.0837, 0.0996] | yes | -0.0000 |
| CCP(pi/4)*RZZ | Z^n | fixed | noisy | 0.0888 | 0.0865 [0.0777, 0.0954] | yes | -0.0218 |
| CCP(pi/4)*RZZ | Z^n | racf | ideal | 0.0668 | 0.0709 [0.0634, 0.0792] | yes | -0.0000 |
| CCP(pi/4)*RZZ | Z^n | racf | noisy | 0.0702 | 0.0658 [0.0603, 0.0710] | yes | -0.0272 |
| CCP(pi/2)*RZZ | X_0 X_{n-1} | fixed | ideal | 0.1826 | 0.1733 [0.1562, 0.1896] | yes | +0.0000 |
| CCP(pi/2)*RZZ | X_0 X_{n-1} | fixed | noisy | 0.1814 | 0.2055 [0.1868, 0.2243] | NO | -0.0035 |
| CCP(pi/2)*RZZ | X_0 X_{n-1} | racf | ideal | 0.0763 | 0.0743 [0.0671, 0.0812] | yes | -0.0000 |
| CCP(pi/2)*RZZ | X_0 X_{n-1} | racf | noisy | 0.0745 | 0.0718 [0.0645, 0.0791] | yes | -0.0059 |
| CCP(pi/2)*RZZ | Z^n | fixed | ideal | 0.1886 | 0.1908 [0.1730, 0.2086] | yes | +0.0000 |
| CCP(pi/2)*RZZ | Z^n | fixed | noisy | 0.1872 | 0.1928 [0.1758, 0.2101] | yes | -0.0226 |
| CCP(pi/2)*RZZ | Z^n | racf | ideal | 0.1401 | 0.1463 [0.1326, 0.1598] | yes | -0.0000 |
| CCP(pi/2)*RZZ | Z^n | racf | noisy | 0.1386 | 0.1346 [0.1226, 0.1459] | yes | -0.0259 |
| CCZ*RZZ | X_0 X_{n-1} | fixed | ideal | 0.4603 | 0.4631 [0.4162, 0.5110] | yes | -0.0000 |
| CCZ*RZZ | X_0 X_{n-1} | fixed | noisy | 0.4571 | 0.4520 [0.4064, 0.4968] | yes | -0.0044 |
| CCZ*RZZ | X_0 X_{n-1} | racf | ideal | 0.1875 | 0.1772 [0.1617, 0.1924] | yes | -0.0000 |
| CCZ*RZZ | X_0 X_{n-1} | racf | noisy | 0.1842 | 0.2041 [0.1847, 0.2231] | NO | -0.0060 |
| CCZ*RZZ | Z^n | fixed | ideal | 0.4961 | 0.4995 [0.4490, 0.5490] | yes | -0.0000 |
| CCZ*RZZ | Z^n | fixed | noisy | 0.4908 | 0.4558 [0.4119, 0.4993] | yes | -0.0236 |
| CCZ*RZZ | Z^n | racf | ideal | 0.3627 | 0.3377 [0.3021, 0.3743] | yes | +0.0000 |
| CCZ*RZZ | Z^n | racf | noisy | 0.3545 | 0.3633 [0.3258, 0.4000] | yes | -0.0278 |
| Toffoli carry-fanout | X_0 X_{n-1} | fixed | ideal | 0.9571 | 0.9551 [0.8656, 1.0411] | yes | -0.0000 |
| Toffoli carry-fanout | X_0 X_{n-1} | fixed | noisy | 0.9536 | 0.9890 [0.8985, 1.0787] | yes | -0.0026 |
| Toffoli carry-fanout | X_0 X_{n-1} | racf | ideal | 0.1850 | 0.1850 [0.1695, 0.2004] | yes | +0.0000 |
| Toffoli carry-fanout | X_0 X_{n-1} | racf | noisy | 0.1815 | 0.1759 [0.1578, 0.1944] | yes | -0.0035 |
| Toffoli carry-fanout | Z^n | fixed | ideal | 0.9460 | 0.9527 [0.8564, 1.0480] | yes | -0.0000 |
| Toffoli carry-fanout | Z^n | fixed | noisy | 0.9381 | 0.9217 [0.8172, 1.0312] | yes | -0.0211 |
| Toffoli carry-fanout | Z^n | racf | ideal | 0.3341 | 0.3503 [0.3102, 0.3912] | yes | -0.0000 |
| Toffoli carry-fanout | Z^n | racf | noisy | 0.3287 | 0.3266 [0.2961, 0.3559] | yes | -0.0230 |
| Modular CCP(pi/4) n=8 | X_0 X_{n-1} | fixed | ideal | 0.0436 | 0.0441 [0.0397, 0.0487] | yes | -0.0000 |
| Modular CCP(pi/4) n=8 | X_0 X_{n-1} | fixed | noisy | 0.0433 | 0.0436 [0.0387, 0.0483] | yes | -0.0002 |
| Modular CCP(pi/4) n=8 | X_0 X_{n-1} | racf | ideal | 0.0232 | 0.0222 [0.0201, 0.0243] | yes | -0.0000 |
| Modular CCP(pi/4) n=8 | X_0 X_{n-1} | racf | noisy | 0.0229 | 0.0234 [0.0212, 0.0256] | yes | -0.0002 |
| Modular CCP(pi/4) n=8 | Z^n | fixed | ideal | 0.0762 | 0.0786 [0.0705, 0.0867] | yes | -0.0000 |
| Modular CCP(pi/4) n=8 | Z^n | fixed | noisy | 0.0739 | 0.0767 [0.0694, 0.0838] | yes | -0.0107 |
| Modular CCP(pi/4) n=8 | Z^n | racf | ideal | 0.0578 | 0.0593 [0.0537, 0.0647] | yes | +0.0000 |
| Modular CCP(pi/4) n=8 | Z^n | racf | noisy | 0.0549 | 0.0564 [0.0503, 0.0623] | yes | -0.0119 |
| TFIM grid n=6 (1 step) | X_0 X_{n-1} | fixed | ideal | 0.1489 | 0.1527 [0.1381, 0.1670] | yes | +0.0000 |
| TFIM grid n=6 (1 step) | X_0 X_{n-1} | fixed | noisy | 0.1443 | 0.1502 [0.1340, 0.1678] | yes | +0.0005 |
| TFIM grid n=6 (1 step) | X_0 X_{n-1} | racf | ideal | 0.1489 | 0.1376 [0.1244, 0.1510] | yes | +0.0000 |
| TFIM grid n=6 (1 step) | X_0 X_{n-1} | racf | noisy | 0.1443 | 0.1397 [0.1271, 0.1524] | yes | +0.0005 |
| TFIM grid n=6 (1 step) | Z^n | fixed | ideal | 0.1329 | 0.1309 [0.1186, 0.1429] | yes | -0.0000 |
| TFIM grid n=6 (1 step) | Z^n | fixed | noisy | 0.1297 | 0.1248 [0.1134, 0.1363] | yes | -0.0266 |
| TFIM grid n=6 (1 step) | Z^n | racf | ideal | 0.1329 | 0.1378 [0.1253, 0.1502] | yes | -0.0000 |
| TFIM grid n=6 (1 step) | Z^n | racf | noisy | 0.1297 | 0.1269 [0.1142, 0.1396] | yes | -0.0266 |

## RACF vs fixed representation (paired by seed)

| Case | Observable | Setting | RMSE fixed / RACF (obs.) [95% CI] | pred. ratio | Gamma ratio sqrt |
|---|---|---|---|---:|---:|
| CCP(pi/4)*RZZ | X_0 X_{n-1} | ideal | 2.549 [2.225, 2.908] | 2.312 | 1.390 |
| CCP(pi/4)*RZZ | X_0 X_{n-1} | noisy | 2.221 [1.908, 2.596] | 2.357 | 1.390 |
| CCP(pi/4)*RZZ | Z^n | ideal | 1.294 [1.131, 1.477] | 1.310 | 1.390 |
| CCP(pi/4)*RZZ | Z^n | noisy | 1.315 [1.150, 1.501] | 1.265 | 1.390 |
| CCP(pi/2)*RZZ | X_0 X_{n-1} | ideal | 2.334 [2.053, 2.650] | 2.392 | 1.390 |
| CCP(pi/2)*RZZ | X_0 X_{n-1} | noisy | 2.861 [2.519, 3.272] | 2.437 | 1.390 |
| CCP(pi/2)*RZZ | Z^n | ideal | 1.304 [1.134, 1.504] | 1.346 | 1.390 |
| CCP(pi/2)*RZZ | Z^n | noisy | 1.433 [1.261, 1.627] | 1.351 | 1.390 |
| CCZ*RZZ | X_0 X_{n-1} | ideal | 2.614 [2.281, 2.987] | 2.455 | 1.390 |
| CCZ*RZZ | X_0 X_{n-1} | noisy | 2.215 [1.926, 2.539] | 2.481 | 1.390 |
| CCZ*RZZ | Z^n | ideal | 1.479 [1.265, 1.725] | 1.368 | 1.390 |
| CCZ*RZZ | Z^n | noisy | 1.255 [1.091, 1.448] | 1.385 | 1.390 |
| Toffoli carry-fanout | X_0 X_{n-1} | ideal | 5.163 [4.594, 5.790] | 5.173 | 3.000 |
| Toffoli carry-fanout | X_0 X_{n-1} | noisy | 5.622 [4.898, 6.469] | 5.255 | 3.000 |
| Toffoli carry-fanout | Z^n | ideal | 2.720 [2.332, 3.185] | 2.831 | 3.000 |
| Toffoli carry-fanout | Z^n | noisy | 2.822 [2.430, 3.284] | 2.854 | 3.000 |
| Modular CCP(pi/4) n=8 | X_0 X_{n-1} | ideal | 1.986 [1.725, 2.288] | 1.881 | 1.390 |
| Modular CCP(pi/4) n=8 | X_0 X_{n-1} | noisy | 1.865 [1.604, 2.161] | 1.891 | 1.390 |
| Modular CCP(pi/4) n=8 | Z^n | ideal | 1.326 [1.148, 1.529] | 1.318 | 1.390 |
| Modular CCP(pi/4) n=8 | Z^n | noisy | 1.361 [1.190, 1.566] | 1.344 | 1.390 |
| TFIM grid n=6 (1 step) | X_0 X_{n-1} | ideal | 1.109 [0.962, 1.280] | 1.000 | 1.000 |
| TFIM grid n=6 (1 step) | X_0 X_{n-1} | noisy | 1.075 [0.932, 1.243] | 1.000 | 1.000 |
| TFIM grid n=6 (1 step) | Z^n | ideal | 0.950 [0.840, 1.073] | 1.000 | 1.000 |
| TFIM grid n=6 (1 step) | Z^n | noisy | 0.984 [0.867, 1.121] | 1.000 | 1.000 |

## Aggregate

- Prediction points: 48; predicted RMSE inside observed 95% CI: 46/48.
- Median |log(obs/pred)|: 0.030; max: 0.124.
- Max exact-reconstruction error of sum_i a_i prod_f mu_if vs statevector: 4.94e-15.
- Max |Gamma_terms - Gamma_optimizer| / Gamma_optimizer: 3.26e-14.

## Sampler-seeding artefact (batched single-seed protocol)

Running all subexperiments of a trial in ONE `SamplerV2(seed=seed).run(pubs)` call (the protocol of the original finite-shot audit) lets Aer derive per-circuit/per-shot random streams from overlapping seeds, i.e. common random numbers across QPD terms. With signed QPD coefficients this shrinks the observed variance below the independent-shot value: same cases, same multinomial draws, batched sampler gives observed/predicted RMSE median 0.895 (range 0.764-1.112); predicted RMSE inside the observed 95% CI on only 27/48 points. Raw data: `racf_phase3_finite_shot_batched_sampler.json`.

![parity](fig_phase3_rmse_parity.png)
