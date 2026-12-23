# RACF representation + Qiskit gate/LO-wire cut finder (sequential proxy)

Gamma = sampling overhead. `*` = finder did not certify its minimum within the backjump limit.

| circuit | n | width | compiled: finder gate+wire | RACF circuit: finder gate+wire | RACF circuit: finder gate only | RACF 2q-only MIP (gate only) |
|---|---|---|---|---|---|---|
| Cuccaro adder 2b (n=6) | 6 | 3 | 5.898e+05 (4w/1g) | 1.662e+05 (1w/4g) | 2.858e+07* (0w/9g) | 2.858e+07 |
| Cuccaro adder 3b (n=8) | 8 | 4 | 6.554e+04 (4w/0g) | 6.554e+04 (4w/0g) | 3.574e+09* (0w/9g) | 2.858e+07 |
| Grover 1 iteration (n=4) | 4 | 2 | 2.077e+19* (0w/22g) | 1.649e+19* (0w/24g) | 1.649e+19* (0w/24g) | 7.692e+08 |
| Grover 1 iteration (n=5) | 5 | 3 | 1.478e+38* (0w/40g) | 1.231e+20* (0w/30g) | 1.231e+20* (0w/30g) | 1.231e+20 |
| Controlled Draper core (n=5) | 5 | 3 | 1.372e+05 (1w/5g) | 1.645e+04 (1w/5g) | 2.036e+05 (0w/8g) | 2.036e+05 |
