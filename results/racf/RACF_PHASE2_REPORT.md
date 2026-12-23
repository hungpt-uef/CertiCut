# RACF Phase 2: Natural Benchmarks Across Hardware Gate Sets

Same compiler recipe for every basis: `transpile(optimization_level=3, seed_transpiler=0)`; √iSWAP = CX-basis lowering followed by a verified 2×√iSWAP CX template. K = 2, balanced capacities. All Γ* values are exact (exhaustive enumeration, cross-checked against SCIP).

## Table 2a — Primitive vs. consolidated optimum per gate set, and RACF

| Benchmark | n | Γ*prim CZ | ECR | √iSWAP | RZZ | Γ*cons CZ | ECR | √iSWAP | RZZ | RACF-native SW (0 anc) | RACF-2q portfolio (0 anc) | RACF Ufr (0 anc) | RACF Sch (1 anc) | Exec. |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| Heisenberg ladder n=8 | 8 | 10^11.5 | 10^11.5 | 10^32.8 | 514.97 | 267.50 | 267.50 | 267.50 | 267.50 | 267.50 | 267.50 | 267.50 | 267.50 | ✓ |
| TFIM grid n=8 | 8 | 10^7.6 | 10^7.6 | 10^21.9 | 142.89 | 142.89 | 142.89 | 142.89 | 142.89 | 142.89 | 142.89 | 142.89 | 142.89 | ✓ |
| Heisenberg ladder n=12 | 12 | 10^11.5 | 10^11.5 | 10^32.8 | 4,610.46 | 1,468.47 | 1,468.47 | 1,468.47 | 1,468.47 | 1,468.47 | 1,468.47 | 1,468.47 | 1,468.47 | ✓ |
| TFIM grid n=12 | 12 | 10^7.6 | 10^7.6 | 10^21.9 | 475.88 | 475.88 | 475.88 | 475.88 | 475.88 | 475.88 | 475.88 | 475.88 | 475.88 | ✓ |
| Weighted QAOA n=8 p=2 | 8 | 10^7.6 | 10^7.6 | 10^21.9 | 914.37 | 914.37 | 914.37 | 914.37 | 914.37 | 914.37 | 914.37 | 914.37 | 914.37 | ✓ |
| Weighted QAOA n=8 p=3 | 8 | 10^11.5 | 10^11.5 | 10^32.8 | 2,002.49 | 2,002.49 | 2,002.49 | 2,002.49 | 2,002.49 | 2,002.49 | 2,002.49 | 2,002.49 | 2,002.49 | ✓ |
| Weighted QAOA n=12 p=2 | 12 | 10^7.6 | 10^7.6 | 10^21.9 | 234.06 | 234.06 | 234.06 | 234.06 | 234.06 | 234.06 | 234.06 | 234.06 | 234.06 | ✓ |
| Weighted QAOA n=12 p=3 | 12 | 10^11.5 | 10^11.5 | 10^32.8 | 31,902.76 | 31,902.76 | 31,902.76 | 31,902.76 | 31,902.76 | 31,902.76 | 31,902.76 | 31,902.76 | 31,902.76 | — |
| Cuccaro adder 2b | 6 | 10^10.5 | 10^10.5 | 10^30.1 | 10^8.2 | 10^8.2 | 10^8.2 | 10^8.2 | 10^8.0 | 10^7.5 | 10^7.5 | 10^5.1 | 59,049.00 | — |
| VBE adder 2b | 6 | 729.00 | 729.00 | 10^8.2 | 4,248.92 | 729.00 | 729.00 | 729.00 | 4,248.92 | 1,781.95 | 729.00 | 112.71 | 81.00 | ✓ |
| Cuccaro adder 3b | 8 | 10^10.5 | 10^10.5 | 10^30.1 | 10^7.5 | 10^9.2 | 10^9.2 | 10^9.2 | 10^7.3 | 10^7.5 | 10^7.3 | 10^5.1 | 59,049.00 | — |
| VBE adder 3b | 9 | 10^9.5 | 10^9.5 | 10^27.4 | 10^8.2 | 10^8.4 | 10^8.4 | 10^8.4 | 10^8.2 | 10^7.8 | 10^7.8 | 17,674.64 | 6,561.00 | ✓ |
| MQT qwalk n=5 | 5 | 10^160.3 | 10^160.3 | 10^459.5 | 10^99.8 | 10^108.3 | 10^108.3 | 10^108.3 | 10^99.8 | 10^83.9 | 10^83.9 | 10^14.4 | 10^11.5 | — |
| MQT qwalk n=6 | 6 | 10^372.2 | 10^372.2 | 10^1066.7 | 10^343.6 | 10^343.6 | 10^343.6 | 10^343.6 | 10^343.6 | 10^301.5 | 10^237.0 | 10^22.2 | 10^17.2 | — |
| MQT grover n=5 | 5 | 10^80.2 | 10^80.2 | 10^229.8 | 10^74.5 | 10^74.3 | 10^74.3 | 10^74.3 | 10^74.3 | 10^66.3 | 10^61.4 | 10^7.2 | 10^5.7 | — |
| MQT grover n=6 | 6 | 10^244.3 | 10^244.3 | 10^700.2 | 10^197.0 | 10^197.0 | 10^197.0 | 10^197.0 | 10^197.0 | 10^196.6 | 10^159.0 | 10^10.2 | 10^7.6 | — |
| MQT vbe_ripple_carry_adder n=7 | 7 | 729.00 | 729.00 | 10^8.2 | 4,248.92 | 729.00 | 729.00 | 729.00 | 4,248.92 | 1,781.95 | 729.00 | 112.71 | 81.00 | ✓ |
| MQT full_adder n=8 | 8 | 10^10.5 | 10^10.5 | 10^30.1 | 10^7.5 | 10^9.2 | 10^9.2 | 10^9.2 | 10^7.3 | 10^7.5 | 10^7.3 | 10^5.1 | 59,049.00 | — |
| MQT half_adder n=7 | 7 | 10^9.5 | 10^9.5 | 10^27.4 | 10^6.5 | 10^9.4 | 10^9.4 | 10^9.4 | 10^6.5 | 10^6.5 | 10^6.5 | 12,702.54 | 6,561.00 | ✓ |
| MQT hrs_cumulative_multiplier n=5 | 5 | 10^49.6 | 10^49.6 | 10^131.3 | 10^30.9 | 10^36.5 | 10^36.5 | 10^37.8 | 10^30.9 | 10^27.2 | 10^27.2 | 10^14.0 | 10^12.4 | — |

## Table 2b — Exact set-level cross-gate-set regret (max over ordered basis pairs)

| Benchmark | Prim. R^min | Prim. R^max | Prim. regime | Cons. R^min | Cons. R^max | Cons. regime | RACF-lifted SW best (over bases) |
|---|---:|---:|---|---:|---:|---|---:|
| Heisenberg ladder n=8 | 1.00 | 1.00 | I_strict_equivalence | 1.00 | 1.00 | I_strict_equivalence | 267.50 |
| TFIM grid n=8 | 1.00 | 1.00 | I_strict_equivalence | 1.00 | 1.00 | I_strict_equivalence | 142.89 |
| Heisenberg ladder n=12 | 1.00 | 1.00 | I_strict_equivalence | 1.00 | 1.00 | I_strict_equivalence | 1,468.47 |
| TFIM grid n=12 | 1.00 | 1.00 | I_strict_equivalence | 1.00 | 1.00 | I_strict_equivalence | 475.88 |
| Weighted QAOA n=8 p=2 | 1.00 | 1.00 | I_strict_equivalence | 1.00 | 1.00 | I_strict_equivalence | 914.37 |
| Weighted QAOA n=8 p=3 | 1.00 | 1.00 | I_strict_equivalence | 1.00 | 1.00 | I_strict_equivalence | 2,002.49 |
| Weighted QAOA n=12 p=2 | 1.00 | 1.00 | I_strict_equivalence | 1.00 | 1.00 | I_strict_equivalence | 234.06 |
| Weighted QAOA n=12 p=3 | 1.00 | 1.00 | I_strict_equivalence | 1.00 | 1.00 | I_strict_equivalence | 31,902.76 |
| Cuccaro adder 2b | 1.00 | 1.00 | I_strict_equivalence | 1.00 | 1.00 | I_strict_equivalence | 10^7.5 |
| VBE adder 2b | 1.00 | 1.00 | I_strict_equivalence | 1.00 | 1.00 | I_strict_equivalence | 729.00 |
| Cuccaro adder 3b | 1.00 | 1.00 | I_strict_equivalence | 51.17 | 51.17 | III_disjoint_optima | 10^7.3 |
| VBE adder 3b | 543.53 | 4,144.69 | III_disjoint_optima | 125.08 | 1,738.24 | III_disjoint_optima | 10^8.0 |
| MQT qwalk n=5 | 1.00 | 1.00 | I_strict_equivalence | 10^13.1 | 10^13.1 | III_disjoint_optima | 10^93.1 |
| MQT qwalk n=6 | 10^114.9 | 10^114.9 | III_disjoint_optima | 1.00 | 1.00 | I_strict_equivalence | 10^237.0 |
| MQT grover n=5 | 10^32.8 | 10^32.8 | III_disjoint_optima | 1.00 | 1.00 | I_strict_equivalence | 10^61.4 |
| MQT grover n=6 | 10^26.0 | 10^35.1 | III_disjoint_optima | 1.00 | 1.00 | I_strict_equivalence | 10^159.0 |
| MQT vbe_ripple_carry_adder n=7 | 1.00 | 1.00 | I_strict_equivalence | 1.00 | 1.00 | I_strict_equivalence | 729.00 |
| MQT full_adder n=8 | 1.00 | 1.00 | I_strict_equivalence | 51.17 | 51.17 | III_disjoint_optima | 10^7.3 |
| MQT half_adder n=7 | 1.00 | 1.00 | I_strict_equivalence | 4,144.69 | 4,144.69 | III_disjoint_optima | 10^6.5 |
| MQT hrs_cumulative_multiplier n=5 | 1.00 | 10^7.9 | II_degeneracy_inflation | 10^7.9 | 10^7.9 | III_disjoint_optima | 10^28.8 |

## Aggregate findings

- 2q-only circuits (8): primitive Γ* differs across gate sets on 8/8; consolidated Γ* identical across all four gate sets on 8/8.
- 2q-only circuits: consolidated cross-basis regime I (strict equivalence) on 8/8; primitive regime III (disjoint optima) on 0/8.
- Multi-qubit circuits (12): consolidated Γ* still differs across gate sets on 9/12; RACF-native SW-only (0 ancillas) ≤ best consolidated gate set on 8/12 (strictly lower on 7/12); RACF-2q portfolio (native SW ∪ lifted-from-each-gate-set, still pure 2q gate-QPD) strictly lower on 7/12 and never higher (guaranteed by `as_lowered` candidates).
- Multi-qubit circuits: Γ*(best consolidated gate set) / Γ*(RACF-2q portfolio) ranges 1–3.65e+106 (geometric mean 6.72e+14).
- Executable (best RACF Γ* ≤ 10^4): 11/20 instances.

*Prim.* = every native 2q gate scored separately; *Cons.* = after `Collect2qBlocks + ConsolidateBlocks`. R^min / R^max = best-/worst-case tie-breaking set-level transfer regret (Sec. 3). Regimes: I strict equivalence, II degeneracy inflation, III disjoint optima.
