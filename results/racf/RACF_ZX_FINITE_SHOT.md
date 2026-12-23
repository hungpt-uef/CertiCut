# RACF ancilla-free direct-cut plan: finite-shot and noisy validation

Protocol: pooled multinomial QPD Monte Carlo, N_MC = 1365, 200 trials; seeds: SeedSequence(20261223, spawn_key=(case, observable, setting)).spawn(trials). Noise: depolarizing p1 = 0.001, p2 = 0.01, no readout error. Cuts of the crossing CCZ: parity (12 terms, Gamma = 16) and Ufrecht et al. (2023), Eq. (28) (16 terms, Gamma = 20.25).

| Case | Observable | Cut | Setting | Pred. RMSE | Obs. RMSE [95% CI] | inside CI |
|---|---|---|---|---:|---|:---:|
| CCZ*RZZ | X_0 X_{n-1} | parity | ideal | 0.0474 | 0.0487 [0.0438, 0.0534] | yes |
| CCZ*RZZ | X_0 X_{n-1} | parity | noisy | 0.0463 | 0.0470 [0.0418, 0.0520] | yes |
| CCZ*RZZ | X_0 X_{n-1} | ufrecht | ideal | 0.0569 | 0.0550 [0.0494, 0.0604] | yes |
| CCZ*RZZ | X_0 X_{n-1} | ufrecht | noisy | 0.0562 | 0.0544 [0.0493, 0.0594] | yes |
| CCZ*RZZ | Z^n | parity | ideal | 0.0993 | 0.0951 [0.0865, 0.1038] | yes |
| CCZ*RZZ | Z^n | parity | noisy | 0.0983 | 0.0986 [0.0884, 0.1092] | yes |
| CCZ*RZZ | Z^n | ufrecht | ideal | 0.1080 | 0.1030 [0.0920, 0.1139] | yes |
| CCZ*RZZ | Z^n | ufrecht | noisy | 0.1059 | 0.1054 [0.0945, 0.1158] | yes |
| Toffoli carry-fanout | X_0 X_{n-1} | parity | ideal | 0.0467 | 0.0476 [0.0430, 0.0520] | yes |
| Toffoli carry-fanout | X_0 X_{n-1} | parity | noisy | 0.0455 | 0.0462 [0.0421, 0.0503] | yes |
| Toffoli carry-fanout | X_0 X_{n-1} | ufrecht | ideal | 0.0562 | 0.0548 [0.0499, 0.0598] | yes |
| Toffoli carry-fanout | X_0 X_{n-1} | ufrecht | noisy | 0.0555 | 0.0516 [0.0456, 0.0576] | yes |
| Toffoli carry-fanout | Z^n | parity | ideal | 0.0954 | 0.0955 [0.0857, 0.1054] | yes |
| Toffoli carry-fanout | Z^n | parity | noisy | 0.0952 | 0.0957 [0.0863, 0.1048] | yes |
| Toffoli carry-fanout | Z^n | ufrecht | ideal | 0.1083 | 0.1064 [0.0956, 0.1171] | yes |
| Toffoli carry-fanout | Z^n | ufrecht | noisy | 0.1073 | 0.1186 [0.1073, 0.1298] | NO |

## RMSE of the other plan over RMSE of the parity-cut plan

| Case | Observable | Setting | Other plan | Gamma | Observed ratio [95% CI] | Predicted ratio | sqrt Gamma ratio |
|---|---|---|---|---:|---|---:|---:|
| CCZ*RZZ | X_0 X_{n-1} | ideal | racf | 197.99 | 3.64 [3.19, 4.17] | 3.95 | 3.52 |
| CCZ*RZZ | X_0 X_{n-1} | noisy | racf | 197.99 | 4.34 [3.76, 5.04] | 3.98 | 3.52 |
| CCZ*RZZ | X_0 X_{n-1} | ideal | fixed | 382.65 | 9.52 [8.27, 10.97] | 9.71 | 4.89 |
| CCZ*RZZ | X_0 X_{n-1} | noisy | fixed | 382.65 | 9.61 [8.33, 11.15] | 9.88 | 4.89 |
| CCZ*RZZ | X_0 X_{n-1} | ideal | ufrecht | 20.25 | 1.13 [0.99, 1.30] | 1.20 | 1.12 |
| CCZ*RZZ | X_0 X_{n-1} | noisy | ufrecht | 20.25 | 1.16 [1.01, 1.33] | 1.21 | 1.12 |
| CCZ*RZZ | Z^n | ideal | racf | 197.99 | 3.55 [3.08, 4.10] | 3.65 | 3.52 |
| CCZ*RZZ | Z^n | noisy | racf | 197.99 | 3.68 [3.15, 4.29] | 3.61 | 3.52 |
| CCZ*RZZ | Z^n | ideal | fixed | 382.65 | 5.25 [4.60, 5.98] | 4.99 | 4.89 |
| CCZ*RZZ | Z^n | noisy | fixed | 382.65 | 4.62 [4.01, 5.34] | 4.99 | 4.89 |
| CCZ*RZZ | Z^n | ideal | ufrecht | 20.25 | 1.08 [0.95, 1.24] | 1.09 | 1.12 |
| CCZ*RZZ | Z^n | noisy | ufrecht | 20.25 | 1.07 [0.92, 1.24] | 1.08 | 1.12 |
| Toffoli carry-fanout | X_0 X_{n-1} | ideal | racf | 197.99 | 3.89 [3.44, 4.42] | 3.96 | 3.52 |
| Toffoli carry-fanout | X_0 X_{n-1} | noisy | racf | 197.99 | 3.80 [3.31, 4.37] | 3.99 | 3.52 |
| Toffoli carry-fanout | X_0 X_{n-1} | ideal | fixed | 1781.95 | 20.07 [17.60, 22.93] | 20.49 | 10.55 |
| Toffoli carry-fanout | X_0 X_{n-1} | noisy | fixed | 1781.95 | 21.39 [18.86, 24.26] | 20.96 | 10.55 |
| Toffoli carry-fanout | X_0 X_{n-1} | ideal | ufrecht | 20.25 | 1.15 [1.01, 1.32] | 1.20 | 1.12 |
| Toffoli carry-fanout | X_0 X_{n-1} | noisy | ufrecht | 20.25 | 1.12 [0.97, 1.28] | 1.22 | 1.12 |
| Toffoli carry-fanout | Z^n | ideal | racf | 197.99 | 3.67 [3.13, 4.30] | 3.50 | 3.52 |
| Toffoli carry-fanout | Z^n | noisy | racf | 197.99 | 3.41 [2.98, 3.92] | 3.45 | 3.52 |
| Toffoli carry-fanout | Z^n | ideal | fixed | 1781.95 | 9.98 [8.65, 11.48] | 9.92 | 10.55 |
| Toffoli carry-fanout | Z^n | noisy | fixed | 1781.95 | 9.63 [8.27, 11.25] | 9.85 | 10.55 |
| Toffoli carry-fanout | Z^n | ideal | ufrecht | 20.25 | 1.11 [0.96, 1.29] | 1.14 | 1.12 |
| Toffoli carry-fanout | Z^n | noisy | ufrecht | 20.25 | 1.24 [1.08, 1.42] | 1.13 | 1.12 |

## Aggregate

- Predicted RMSE inside observed 95% CI: 15/16.
- Max |log(obs/pred)|: 0.100.
- Max exact-reconstruction error: 3.91e-15.
