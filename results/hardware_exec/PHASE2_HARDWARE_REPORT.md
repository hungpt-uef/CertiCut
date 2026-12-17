# Phase 2 Report: Executable Natural Benchmarks Across Four Hardware Gate Sets

Executable threshold: $\Gamma^* \le 10^4$ (for at least one hardware basis or RACF). All 4 hardware bases (`CZ`, `ECR`, `$\sqrt{\mathrm{iSWAP}}$`, `RZZ(θ)`) compiled with **identical `optimization_level`** and verified 100% semantically equivalent.

## 1. Regime I / II / III Summary (Strictly Executable Subset, $\Gamma^* \le 10^4$)

| Compiler Level & Stage | Hardware Pair | Exec. Inst. | Regime I / II / III | % II+III | % III | Median / Max $R^{\min}$ (III) | Max $R^{\max}$ (II+III) |
|---|---|---:|---|---:|---:|---:|---:|
| `opt_level=1` Raw | `cz_vs_rzz` | 28 | 19 / 6 / 3 | 32.1% | 10.7% | 81.00 / 4.30e+07 | 4.30e+07 |
| `opt_level=1` Raw | `cz_vs_sqiswap` | 28 | 26 / 2 / 0 | 7.1% | 0.0% | — | 8.73e+10 |
| `opt_level=1` Raw | `sqiswap_vs_rzz` | 28 | 21 / 4 / 3 | 25.0% | 10.7% | 2.95e+05 / 8.73e+10 | 8.73e+10 |
| `opt_level=1` Raw | `cz_vs_ecr` | 28 | 26 / 1 / 1 | 7.1% | 3.6% | 9.00 / 9.00 | 81.00 |
| `opt_level=1` + 2q Cons. | `cz_vs_rzz` | 28 | 26 / 0 / 2 | 7.1% | 7.1% | 45.00 / 81.00 | 81.00 |
| `opt_level=1` + 2q Cons. | `cz_vs_sqiswap` | 28 | 28 / 0 / 0 | 0.0% | 0.0% | — | — |
| `opt_level=1` + 2q Cons. | `sqiswap_vs_rzz` | 28 | 26 / 0 / 2 | 7.1% | 7.1% | 45.00 / 81.00 | 81.00 |
| `opt_level=1` + 2q Cons. | `cz_vs_ecr` | 28 | 28 / 0 / 0 | 0.0% | 0.0% | — | — |
| `opt_level=3` Raw | `cz_vs_rzz` | 28 | 16 / 6 / 6 | 42.9% | 21.4% | 6561.00 / 2.29e+13 | 2.29e+13 |
| `opt_level=3` Raw | `cz_vs_sqiswap` | 28 | 24 / 3 / 1 | 14.3% | 3.6% | 2.95e+05 / 2.95e+05 | 8.73e+10 |
| `opt_level=3` Raw | `sqiswap_vs_rzz` | 28 | 19 / 5 / 4 | 32.1% | 14.3% | 1.48e+05 / 8.73e+10 | 8.73e+10 |
| `opt_level=3` Raw | `cz_vs_ecr` | 28 | 28 / 0 / 0 | 0.0% | 0.0% | — | — |
| `opt_level=3` + 2q Cons. | `cz_vs_rzz` | 28 | 26 / 0 / 2 | 7.1% | 7.1% | 45.00 / 81.00 | 81.00 |
| `opt_level=3` + 2q Cons. | `cz_vs_sqiswap` | 28 | 28 / 0 / 0 | 0.0% | 0.0% | — | — |
| `opt_level=3` + 2q Cons. | `sqiswap_vs_rzz` | 28 | 26 / 0 / 2 | 7.1% | 7.1% | 45.00 / 81.00 | 81.00 |
| `opt_level=3` + 2q Cons. | `cz_vs_ecr` | 28 | 28 / 0 / 0 | 0.0% | 0.0% | — | — |

## 2. Per-Instance Executable Benchmark Table (`optimization_level=1`, Symmetric Across All 4 Hardware Bases)

| Benchmark | Family | $n,K$ | Exec? | CZ $\Gamma^*$ | ECR $\Gamma^*$ | $\sqrt{\mathrm{iSWAP}}$ $\Gamma^*$ | RZZ $\Gamma^*$ | 2q-Cons (CZ) $\Gamma^*$ | RACF (Sch) $\Gamma^*$ | CZ/RZZ (Raw→Cons) | CZ/sqI (Raw→Cons) | Max $R^{\min}$ (Raw) |
|---|---|---:|---|---:|---:|---:|---:|---:|---:|---|---|---:|
| Heisenberg clustered n=6 K=2 | trotter | (6,2) | Yes | 2.82e+11 | 2.82e+11 | 2.58e+16 | 4.21 | 3.89 | 3.89 | I→I | I→I | 1.00 |
| Heisenberg clustered n=8 K=2 | trotter | (8,2) | Yes | 2.82e+11 | 2.82e+11 | 2.58e+16 | 3.20 | 3.04 | 3.04 | I→I | I→I | 1.00 |
| Heisenberg clustered n=10 K=2 | trotter | (10,2) | Yes | 2.82e+11 | 2.82e+11 | 2.58e+16 | 3.20 | 3.04 | 3.04 | I→I | I→I | 1.00 |
| Heisenberg clustered n=12 K=2 | trotter | (12,2) | Yes | 2.82e+11 | 2.82e+11 | 2.58e+16 | 3.20 | 3.04 | 3.04 | I→I | I→I | 1.00 |
| XY+ZZ mixed clustered n=6 K=2 | trotter | (6,2) | Yes | 6,561.00 | 6,561.00 | 12,671.68 | 41.48 | 28.46 | 28.46 | I→I | I→I | 1.00 |
| XY+ZZ mixed clustered n=8 K=2 | trotter | (8,2) | Yes | 6,561.00 | 6,561.00 | 12,671.68 | 41.48 | 28.46 | 28.46 | II→I | II→I | 1.00 |
| Ising clustered n=8 K=2 (r=2) | trotter | (8,2) | Yes | 4.30e+07 | 4.30e+07 | 8.73e+10 | 2.61 | 2.61 | 2.61 | I→I | I→I | 1.00 |
| Ising clustered n=9 K=3 (r=2) | trotter | (9,3) | Yes | 1.85e+15 | 1.85e+15 | 7.62e+21 | 6.79 | 6.79 | 6.79 | I→I | I→I | 1.00 |
| Ising dimer ladder n=8 K=2 (r=2) | trotter | (8,2) | Yes | 4.30e+07 | 4.30e+07 | 8.73e+10 | 3.06 | 3.06 | 3.06 | I→I | I→I | 1.00 |
| Ising dimer ladder n=10 K=2 (r=2) | trotter | (10,2) | Yes | 2.82e+11 | 2.82e+11 | 2.58e+16 | 19.34 | 19.34 | 19.34 | III→I | I→I | 8.73e+10 |
| QAOA-opt clus n=6 K=2 p=2 (s=10) | qaoa_opt | (6,2) | Yes | 4.30e+07 | 4.30e+07 | 8.73e+10 | 142.16 | 142.16 | 142.16 | I→I | I→I | 1.00 |
| QAOA-opt clus n=6 K=2 p=3 (s=11) | qaoa_opt | (6,2) | Yes | 2.82e+11 | 2.82e+11 | 2.58e+16 | 26.57 | 26.57 | 26.57 | I→I | I→I | 1.00 |
| QAOA-opt ring n=6 K=2 p=2 (s=12) | qaoa_opt | (6,2) | Yes | 1.22e+19 | 1.22e+19 | 2.25e+27 | 589.03 | 589.03 | 589.03 | II→I | I→I | 1.00 |
| QAOA-opt ring n=6 K=3 p=2 (s=13) | qaoa_opt | (6,3) | No | 7.98e+22 | 7.98e+22 | 6.65e+32 | 6.73e+05 | 6.73e+05 | 6.73e+05 | II→I | I→I | 1.00 |
| QAOA-opt clus n=8 K=2 p=2 (s=20) | qaoa_opt | (8,2) | Yes | 2.82e+11 | 2.82e+11 | 2.58e+16 | 36.49 | 36.49 | 36.49 | I→I | I→I | 1.00 |
| QAOA-opt clus n=8 K=2 p=3 (s=21) | qaoa_opt | (8,2) | Yes | 1.50e+17 | 1.50e+17 | 4.14e+24 | 766.55 | 766.55 | 766.55 | I→I | I→I | 1.00 |
| QAOA-opt ring n=8 K=2 p=2 (s=22) | qaoa_opt | (8,2) | Yes | 1.85e+15 | 1.85e+15 | 7.62e+21 | 2,086.82 | 2,086.82 | 2,086.82 | II→I | I→I | 1.00 |
| QAOA-opt clus n=9 K=3 p=2 (s=30) | qaoa_opt | (9,3) | No | 7.98e+22 | 7.98e+22 | 6.65e+32 | 5.14e+06 | 5.14e+06 | 5.14e+06 | III→I | I→I | 2.95e+05 |
| QAOA-opt clus n=10 K=2 p=2 (s=40) | qaoa_opt | (10,2) | Yes | 2.82e+11 | 2.82e+11 | 2.58e+16 | 267.30 | 267.30 | 267.30 | I→I | I→I | 1.00 |
| QAOA-opt clus n=10 K=2 p=3 (s=41) | qaoa_opt | (10,2) | No | 1.50e+17 | 1.50e+17 | 4.14e+24 | 1.50e+05 | 1.50e+05 | 1.50e+05 | I→I | I→I | 1.00 |
| MQT full_adder (n=4) | arithmetic | (4,2) | Yes | 5.31e+05 | 3.87e+08 | 2.58e+16 | 4.90e+06 | 5.31e+05 | 729.00 | III→III | I→I | 543.53 |
| MQT half_adder (n=5) | arithmetic | (5,2) | Yes | 5.31e+05 | 4.30e+07 | 2.58e+16 | 39,202.00 | 5.31e+05 | 81.00 | III→III | I→I | 2.95e+05 |
| MQT modular_adder (n=4) | arithmetic | (4,2) | Yes | 5.31e+05 | 5.31e+05 | 1.61e+08 | 472.10 | 472.10 | 472.10 | I→I | I→I | 1.00 |
| Ctrl-Draper 2b (n=5) | arithmetic | (5,2) | Yes | 2.82e+11 | 2.82e+11 | 7.62e+21 | 4.05e+06 | 4.05e+06 | 2,451.86 | II→I | II→I | 1.00 |
| MQT multiplier (n=4) | arithmetic | (4,2) | No | 2.82e+11 | 2.82e+11 | 6.65e+32 | 8.52e+09 | 6.33e+10 | 3.87e+08 | I→III | I→I | 1.00 |
| Grover 1-iter MCZ (n=4) | mqt_ckx_exec | (4,2) | Yes | 7.98e+22 | 7.98e+22 | 4.42e+65 | 7.98e+22 | 2.08e+19 | 81.00 | I→I | I→I | 1.00 |
| Grover 1-iter MCZ (n=5) | mqt_ckx_exec | (5,2) | Yes | 1.48e+38 | 1.48e+38 | 2.56e+109 | 1.48e+38 | 2.60e+37 | 81.00 | I→I | I→I | 1.00 |
| Grover 1-iter MCZ (n=6) | mqt_ckx_exec | (6,2) | Yes | 1.43e+80 | 1.43e+80 | 5.74e+229 | 1.43e+80 | 3.25e+72 | 81.00 | I→I | I→I | 1.00 |
| MQT qft (n=4) | mqt_ckx_exec | (4,2) | Yes | 4.30e+07 | 4.30e+07 | 8.73e+10 | 109.40 | 109.40 | 109.40 | II→I | I→I | 1.00 |
| MQT qft (n=6) | mqt_ckx_exec | (6,2) | Yes | 1.50e+17 | 1.50e+17 | 4.14e+24 | 1,008.34 | 1,008.34 | 1,008.34 | II→I | I→I | 1.00 |
| MQT qpeexact (n=4) | mqt_ckx_exec | (4,2) | Yes | 6,561.00 | 6,561.00 | 2.95e+05 | 18.16 | 18.16 | 18.16 | I→I | I→I | 1.00 |
| MQT wstate (n=6) | mqt_ckx_exec | (6,2) | Yes | 81.00 | 81.00 | 2.95e+05 | 81.00 | 81.00 | 81.00 | I→I | I→I | 1.00 |
