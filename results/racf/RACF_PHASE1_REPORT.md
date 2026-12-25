# RACF Phase 1 Benchmark Report

Every column starts from the same logical circuit. Compiled = transpile(opt3, rz/sx/x/cx, no clean helper qubits) + ConsolidateBlocks; `find_cuts` runs on that compiled circuit. Best fixed SW = better of Rep. A / Rep. B. Sch (counted) places the ancilla inside a fragment of the same width; Sch (+1) lets it widen one fragment.

| Benchmark | $n$ | Compiled | `find_cuts` | Best fixed SW | RACF SW (0 anc) | RACF Ufr (0 anc) | RACF Sch (counted) | RACF Sch (+1 width) | Tamura `dec2A` | SCIP time (Sch) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CCP(pi/4)*RZZ | 4 | 302.53 | 302.53 | 7.22 | 7.22 | 3.98 | 3.98 | 3.12 | — | 0.005 s |
| CCP(pi/2)*RZZ | 4 | 487.86 | 487.86 | 30.27 | 30.27 | 7.90 | 7.90 | 5.83 | — | 0.005 s |
| CCZ*RZZ | 4 | 912.39 | 912.39 | 197.99 | 197.99 | 12.52 | 12.52 | 9.00 | 156.54 | 0.007 s |
| Toffoli carry-fanout | 4 | 4,248.92 | 4,248.92 | 197.99 | 197.99 | 12.52 | 12.52 | 9.00 | 729.00 | 0.005 s |
| Modular CCP(pi/4) n=12 | 12 | 302.53 | 256.00 | 7.22 | 7.22 | 3.98 | 3.98 | 3.12 | — | 0.045 s |
| Modular CCP(pi/4) n=16 | 16 | 302.53 | — | 7.22 | 7.22 | 3.98 | 3.98 | 3.12 | — | 0.039 s |
| Modular CCP(pi/4) n=20 | 20 | 302.53 | — | 7.22 | 7.22 | 3.98 | 3.98 | 3.12 | — | 0.050 s |
| Modular CCP(pi/4) n=24 | 24 | 302.53 | — | 7.22 | 7.22 | 3.98 | 3.98 | 3.12 | — | 0.077 s |
| Modular Toffoli n=12 | 12 | 4,248.92 | 256.00 | 197.99 | 197.99 | 12.52 | 12.52 | 9.00 | 729.00 | 0.043 s |
| Modular Toffoli n=16 | 16 | 4,248.92 | — | 197.99 | 197.99 | 12.52 | 12.52 | 9.00 | 729.00 | 0.169 s |
| Modular Toffoli n=20 | 20 | 4,248.92 | — | 197.99 | 197.99 | 12.52 | 12.52 | 9.00 | 729.00 | 0.097 s |
| Modular Toffoli n=24 | 24 | 4,248.92 | — | 197.99 | 197.99 | 12.52 | 12.52 | 9.00 | 729.00 | 0.141 s |
| Cuccaro adder 2b (n=6) | 6 | 1.62e+08 | 5.90e+05 | — | 2.86e+07 | 1.14e+05 | 1.14e+05 | 59,049.00 | 4.78e+06 | 0.278 s |
| Cuccaro adder 3b (n=8) | 8 | 1.46e+09 | 65,536.00 | — | 2.86e+07 | 1.14e+05 | 1.14e+05 | 59,049.00 | 4.30e+07 | 0.351 s |
| Cuccaro adder 4b (n=10) | 10 | 1.62e+08 | — | — | 2.86e+07 | 1.14e+05 | 1.14e+05 | 59,049.00 | 4.78e+06 | 0.223 s |
| Cuccaro adder 5b (n=12) | 12 | 1.46e+09 | — | — | 2.86e+07 | 1.14e+05 | 1.14e+05 | 59,049.00 | 4.30e+07 | 0.424 s |
| Ctrl-Draper 2b (n=5) | 5 | 4.05e+06 | 1.37e+05 | — | 2.04e+05 | 1,239.32 | 472.10 | 472.10 | — | 1.118 s |
| Ctrl-Draper 3b (n=7) | 7 | 2.91e+12 | 1.05e+15* | — | 2.83e+09 | 4.88e+05 | 77,179.19 | 77,179.19 | — | 0.593 s |
| Ctrl-Draper 4b (n=9) | 9 | 8.01e+19 | — | — | 5.94e+13 | 4.39e+08 | 2.44e+07 | 2.44e+07 | — | 1.495 s |
| Grover 1-iter (n=4) | 4 | 2.08e+19 | 2.08e+19* | — | 7.69e+08 | 282.04 | 282.04 | 81.00 | 6,561.00 | 0.071 s |
| Grover 1-iter (n=5) | 5 | 2.60e+37 | 1.48e+38* | — | 1.23e+20 | 333.65 | 81.00 | 81.00 | 6,561.00 | 0.715 s |
| Grover 1-iter (n=6) | 6 | 3.25e+72 | — | — | 2.35e+55 | 391.30 | 391.30 | 81.00 | 6,561.00 | 1.817 s |
| C3P(pi/4) bridge (n=6) | 6 | 1.03e+06 | 40,074.44 | — | 12.26 | 4.28 | 4.28 | 3.12 | — | 0.658 s |
| C3P(pi/4) bridge (n=8) | 8 | 1.93 | — | — | 1.93 | 1.93 | 1.93 | 1.93 | — | 0.054 s |
| C3X bridge (n=6) | 6 | 1.66e+06 | 9.45e+05 | — | 2,451.86 | 13.86 | 13.86 | 9.00 | 6,561.00 | 0.075 s |
| C3X bridge (n=8) | 8 | 9.00 | — | — | 9.00 | 9.00 | 9.00 | 9.00 | 9.00 | 0.100 s |

*Note:* `*` on `find_cuts` indicates `minimum_reached=False` at `max_backjumps=10,000`.
