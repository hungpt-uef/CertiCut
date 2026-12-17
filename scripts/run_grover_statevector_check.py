"""Independent Qiskit Aer Haar-random statevector verification for deep Grover pairs (n=12, 14, 16).

Verifies exact semantic equivalence up to global phase between CX-normalized and native-QPD
MQT Bench Grover circuits across two deterministic Haar-random initial statevectors per size.

Output: results/audits/grover_deep_statevector_check.json
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit_aer import AerSimulator

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from certicut.circuits.ingestion import ingest_mqt_pair

OUT_PATH = ROOT / "results" / "audits" / "grover_deep_statevector_check.json"


def haar_state(n: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    vec = rng.normal(size=1 << n) + 1j * rng.normal(size=1 << n)
    vec /= np.linalg.norm(vec)
    return vec


def evolve_aer(qc: QuantumCircuit, psi0: np.ndarray, sim: AerSimulator) -> np.ndarray:
    run_qc = QuantumCircuit(qc.num_qubits)
    run_qc.set_statevector(psi0)
    run_qc.compose(qc, inplace=True)
    run_qc.save_statevector()
    res = sim.run(run_qc).result()
    return np.asarray(res.get_statevector(), dtype=complex)


def main() -> None:
    sim = AerSimulator(method="statevector", max_parallel_threads=1)
    records = []
    for n in (12, 14, 16):
        t0 = time.perf_counter()
        pair = ingest_mqt_pair("grover", n)
        qc_cx, aud_cx = pair["cx_normalized"]
        qc_nat, aud_nat = pair["native_qpd"]
        print(
            f"n={n}: ingested in {time.perf_counter() - t0:.2f}s "
            f"(2q: CX={aud_cx.transpiled_two_qubit_count}, nat={aud_nat.transpiled_two_qubit_count})",
            flush=True,
        )
        state_checks = []
        for seed in (202600 + n, 202650 + n):
            psi0 = haar_state(n, seed)
            t1 = time.perf_counter()
            v_cx = evolve_aer(qc_cx, psi0, sim)
            v_nat = evolve_aer(qc_nat, psi0, sim)
            dt = time.perf_counter() - t1
            ov = np.vdot(v_cx, v_nat)
            phase = ov / abs(ov)
            diff_l2 = float(np.linalg.norm(v_cx - np.conj(phase) * v_nat))
            state_checks.append({
                "seed": seed,
                "abs_overlap": float(abs(ov)),
                "one_minus_abs_overlap": float(1.0 - abs(ov)),
                "phase_aligned_l2_error": diff_l2,
                "sim_seconds": round(dt, 3),
            })
        records.append({
            "family": "grover",
            "n": n,
            "source_fingerprint": aud_cx.source_fingerprint,
            "two_qubit_count_cx": aud_cx.transpiled_two_qubit_count,
            "two_qubit_count_native": aud_nat.transpiled_two_qubit_count,
            "method": "aer_haar_statevector",
            "state_checks": state_checks,
            "max_phase_aligned_l2_error": max(c["phase_aligned_l2_error"] for c in state_checks),
            "passed": all(c["phase_aligned_l2_error"] < 1e-8 for c in state_checks),
        })
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps({"records": records}, indent=2), encoding="utf-8")
    print("Wrote", OUT_PATH, flush=True)


if __name__ == "__main__":
    main()
