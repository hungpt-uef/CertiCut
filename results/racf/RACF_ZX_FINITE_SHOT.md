# RACF ancilla-free direct-cut plan: finite-shot and noisy validation

Protocol: pooled multinomial QPD Monte Carlo, N_MC = 1365, 200 trials; seeds: SeedSequence(20261223, spawn_key=(case, observable, setting)).spawn(trials). Noise: depolarizing p1 = 0.001, p2 = 0.01, no readout error. Cuts of the crossing CCZ: chain (10 terms, Gamma = 12.52) and Ufrecht et al. (2023), Eq. (28) (16 terms, Gamma = 20.25).

| Case | Observable | Cut | Setting | Pred. RMSE | Obs. RMSE [95% CI] | inside CI |
|---|---|---|---|---:|---|:---:|
| CCZ*RZZ | X_0 X_{n-1} | chain | ideal | 0.0396 | 0.0415 [0.0377, 0.0453] | yes |
| CCZ*RZZ | X_0 X_{n-1} | chain | noisy | 0.0384 | 0.0364 [0.0330, 0.0397] | yes |
| CCZ*RZZ | X_0 X_{n-1} | ufrecht | ideal | 0.0569 | 0.0545 [0.0496, 0.0594] | yes |
| CCZ*RZZ | X_0 X_{n-1} | ufrecht | noisy | 0.0562 | 0.0588 [0.0530, 0.0643] | yes |
| CCZ*RZZ | Z^n | chain | ideal | 0.0853 | 0.0851 [0.0778, 0.0924] | yes |
| CCZ*RZZ | Z^n | chain | noisy | 0.0845 | 0.0823 [0.0738, 0.0906] | yes |
| CCZ*RZZ | Z^n | ufrecht | ideal | 0.1080 | 0.1084 [0.0975, 0.1192] | yes |
| CCZ*RZZ | Z^n | ufrecht | noisy | 0.1059 | 0.1059 [0.0961, 0.1153] | yes |
| Toffoli carry-fanout | X_0 X_{n-1} | chain | ideal | 0.0389 | 0.0388 [0.0347, 0.0428] | yes |
| Toffoli carry-fanout | X_0 X_{n-1} | chain | noisy | 0.0376 | 0.0360 [0.0330, 0.0390] | yes |
| Toffoli carry-fanout | X_0 X_{n-1} | ufrecht | ideal | 0.0562 | 0.0564 [0.0510, 0.0619] | yes |
| Toffoli carry-fanout | X_0 X_{n-1} | ufrecht | noisy | 0.0555 | 0.0596 [0.0541, 0.0651] | yes |
| Toffoli carry-fanout | Z^n | chain | ideal | 0.0825 | 0.0878 [0.0795, 0.0961] | yes |
| Toffoli carry-fanout | Z^n | chain | noisy | 0.0823 | 0.0907 [0.0817, 0.0993] | yes |
| Toffoli carry-fanout | Z^n | ufrecht | ideal | 0.1083 | 0.1132 [0.1024, 0.1240] | yes |
| Toffoli carry-fanout | Z^n | ufrecht | noisy | 0.1073 | 0.1006 [0.0912, 0.1098] | yes |

## RMSE of the other plan over RMSE of the chain-cut plan

| Case | Observable | Setting | Other plan | Gamma | Observed ratio [95% CI] | Predicted ratio | sqrt Gamma ratio |
|---|---|---|---|---:|---|---:|---:|
| CCZ*RZZ | X_0 X_{n-1} | ideal | racf | 197.99 | 4.27 [3.77, 4.83] | 4.74 | 3.98 |
| CCZ*RZZ | X_0 X_{n-1} | noisy | racf | 197.99 | 5.61 [4.92, 6.40] | 4.80 | 3.98 |
| CCZ*RZZ | X_0 X_{n-1} | ideal | fixed | 382.65 | 11.16 [9.71, 12.74] | 11.63 | 5.53 |
| CCZ*RZZ | X_0 X_{n-1} | noisy | fixed | 382.65 | 12.43 [10.80, 14.34] | 11.90 | 5.53 |
| CCZ*RZZ | X_0 X_{n-1} | ideal | ufrecht | 20.25 | 1.31 [1.16, 1.49] | 1.44 | 1.27 |
| CCZ*RZZ | X_0 X_{n-1} | noisy | ufrecht | 20.25 | 1.62 [1.41, 1.85] | 1.46 | 1.27 |
| CCZ*RZZ | Z^n | ideal | racf | 197.99 | 3.97 [3.47, 4.54] | 4.25 | 3.98 |
| CCZ*RZZ | Z^n | noisy | racf | 197.99 | 4.42 [3.81, 5.12] | 4.20 | 3.98 |
| CCZ*RZZ | Z^n | ideal | fixed | 382.65 | 5.87 [5.09, 6.74] | 5.82 | 5.53 |
| CCZ*RZZ | Z^n | noisy | fixed | 382.65 | 5.54 [4.82, 6.37] | 5.81 | 5.53 |
| CCZ*RZZ | Z^n | ideal | ufrecht | 20.25 | 1.27 [1.11, 1.45] | 1.27 | 1.27 |
| CCZ*RZZ | Z^n | noisy | ufrecht | 20.25 | 1.29 [1.12, 1.48] | 1.25 | 1.27 |
| Toffoli carry-fanout | X_0 X_{n-1} | ideal | racf | 197.99 | 4.77 [4.17, 5.49] | 4.76 | 3.98 |
| Toffoli carry-fanout | X_0 X_{n-1} | noisy | racf | 197.99 | 4.88 [4.27, 5.58] | 4.83 | 3.98 |
| Toffoli carry-fanout | X_0 X_{n-1} | ideal | fixed | 1781.95 | 24.64 [21.37, 28.39] | 24.62 | 11.93 |
| Toffoli carry-fanout | X_0 X_{n-1} | noisy | fixed | 1781.95 | 27.46 [24.35, 30.96] | 25.37 | 11.93 |
| Toffoli carry-fanout | X_0 X_{n-1} | ideal | ufrecht | 20.25 | 1.45 [1.26, 1.68] | 1.45 | 1.27 |
| Toffoli carry-fanout | X_0 X_{n-1} | noisy | ufrecht | 20.25 | 1.66 [1.47, 1.86] | 1.48 | 1.27 |
| Toffoli carry-fanout | Z^n | ideal | racf | 197.99 | 3.99 [3.45, 4.62] | 4.05 | 3.98 |
| Toffoli carry-fanout | Z^n | noisy | racf | 197.99 | 3.60 [3.12, 4.16] | 3.99 | 3.98 |
| Toffoli carry-fanout | Z^n | ideal | fixed | 1781.95 | 10.85 [9.45, 12.45] | 11.47 | 11.93 |
| Toffoli carry-fanout | Z^n | noisy | fixed | 1781.95 | 10.17 [8.78, 11.73] | 11.39 | 11.93 |
| Toffoli carry-fanout | Z^n | ideal | ufrecht | 20.25 | 1.29 [1.13, 1.48] | 1.31 | 1.27 |
| Toffoli carry-fanout | Z^n | noisy | ufrecht | 20.25 | 1.11 [0.97, 1.27] | 1.30 | 1.27 |

## Aggregate

- Predicted RMSE inside observed 95% CI: 16/16.
- Max |log(obs/pred)|: 0.096.
- Max exact-reconstruction error: 3.93e-15.
