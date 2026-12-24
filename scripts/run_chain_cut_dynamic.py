"""Run the chain cut as real dynamic circuits (nested ``if_test``, no ancilla) in Qiskit Aer.

Same plans, observables, shot budget, trials and noise model as ``run_racf_zx_finite_shot.py``. There
the chain's conditional measurements are deferred onto record qubits and shots are drawn from the exact
outcome distribution. Here every shot is executed: the fragment measures its first gate qubit, measures
the next one only if the outcome was 1, keeps using the measured qubits, and gets one random unitary
of the 2-design. The run checks two things:

* the mean of every term on every fragment against its exact value (chi-square test), and
* the RMSE of the final estimate against the prediction.

The point with the smallest p-value is then repeated with fresh seeds and more shots. A real mismatch
would show up more strongly there.

Outputs: results/racf/chain_cut_dynamic.json.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parents[1]
for entry in (ROOT, ROOT / "scripts"):
    if str(entry) not in sys.path:
        sys.path.insert(0, str(entry))

from certicut.qiskit_bridge.finite_shot_prediction import (  # noqa: E402
    bootstrap_rmse_ci,
    depolarizing_noise_model,
    predict_rmse,
)
from certicut.qiskit_bridge.zx_cut import (  # noqa: E402
    build_zx_plan_terms,
    exact_zx_expectations,
    run_dynamic_trials,
)
from run_racf_phase3_finite_shot import N_MC, NUM_TRIALS, P1, P2, case_builders, observables  # noqa: E402
from run_racf_zx_finite_shot import CASES, SETTINGS, zx_plan  # noqa: E402

OUT_JSON = ROOT / "results" / "racf" / "chain_cut_dynamic.json"
SEED_ROOT = 20261224
REPLICAS, REPLICA_TRIALS = 5, 800


def term_mean_test(mu: np.ndarray, means: np.ndarray, shots: np.ndarray) -> tuple[int, float, float]:
    """Chi-square test of sampled term means against exact values: (number of means, statistic, p)."""
    variance = (1.0 - mu**2) / shots[:, None]
    random = variance > 1e-12  # a term whose shots are all equal has no variance
    if np.any(np.abs(means - mu)[~random] > 1e-6):
        raise RuntimeError("a deterministic term has the wrong value")
    statistic = float(((means - mu)[random] ** 2 / variance[random]).sum())
    return int(random.sum()), statistic, float(chi2.sf(statistic, int(random.sum())))


def _job(payload: dict[str, Any]) -> dict[str, Any]:
    started = time.time()
    plan, observable, setting = payload["plan"], payload["observable"], payload["setting"]
    noise = depolarizing_noise_model(P1, P2) if setting == "noisy" else None
    args = (plan["circuit"], plan["partition"], observable)
    exact = build_zx_plan_terms(*args, decomposition="chain")
    exact.mu_ideal = exact_zx_expectations(exact)
    mu = exact.mu_ideal
    if noise is not None:
        mu = exact.mu_noisy = exact_zx_expectations(exact, noise_model=noise)
    predicted = predict_rmse(exact, N_MC, noisy=noise is not None).rmse
    dynamic = build_zx_plan_terms(*args, decomposition="chain", dynamic=True)
    circuits = [qc for label in dynamic.labels for group in dynamic.experiments[label] for qc in group]
    seed = np.random.SeedSequence(SEED_ROOT, spawn_key=payload["seed_key"])
    estimates, means, shots = run_dynamic_trials(
        dynamic, n_mc=N_MC, trials=payload["trials"], seed=seed, noise_model=noise
    )
    tested, statistic, p_value = term_mean_test(mu, means, shots)
    errors = estimates - exact.reference
    lo, hi = bootstrap_rmse_ci(errors)
    return {
        "case": payload["case"], "observable_name": payload["observable_name"], "setting": setting,
        "fragment_qubits": sorted({qc.num_qubits for qc in circuits}),
        "circuits_with_if_test": sum("if_else" in qc.count_ops() for qc in circuits),
        "shots": int(2 * shots.sum()),
        "term_means_tested": tested,
        "term_means_chi2": statistic,
        "term_means_p_value": p_value,
        "exact_term_means": mu.tolist(),
        "sampled_term_means": means.tolist(),
        "term_shots": shots.tolist(),
        "predicted_rmse": predicted,
        "observed_rmse": float(np.sqrt(np.mean(errors**2))),
        "observed_rmse_ci95": [lo, hi],
        "prediction_inside_ci": bool(lo <= predicted <= hi),
        "runtime_s": time.time() - started,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--trials", type=int, default=NUM_TRIALS)
    parser.add_argument("--output", type=Path, default=OUT_JSON)
    args = parser.parse_args()
    os.environ["OMP_NUM_THREADS"] = "1"
    natives = {name: native for name, _, native in case_builders(False) if name in CASES}
    payloads = []
    for c, case in enumerate(CASES):
        plan = zx_plan(natives[case])
        for o, (obs_name, obs) in enumerate(observables(natives[case].num_qubits).items()):
            for s, setting in enumerate(SETTINGS):
                payloads.append({"case": case, "observable_name": obs_name, "observable": obs, "setting": setting,
                                 "plan": plan, "trials": args.trials, "seed_key": (c, o, s)})
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        records = list(pool.map(_job, payloads))
        worst = int(np.argmin([r["term_means_p_value"] for r in records]))
        again = [{**payloads[worst], "trials": REPLICA_TRIALS, "seed_key": (*payloads[worst]["seed_key"], 1 + i)}
                 for i in range(REPLICAS)]
        replicas = list(pool.map(_job, again))
    shots = np.sum([r["term_shots"] for r in replicas], axis=0)
    means = sum(np.array(r["sampled_term_means"]) * np.array(r["term_shots"])[:, None] for r in replicas) / shots[:, None]
    pooled = term_mean_test(np.array(replicas[0]["exact_term_means"]), means, shots)
    for r in records:
        print(f"{r['case']:<22} {r['observable_name']:<12} {r['setting']:<6} pred {r['predicted_rmse']:.4f} "
              f"obs {r['observed_rmse']:.4f} [{r['observed_rmse_ci95'][0]:.4f}, {r['observed_rmse_ci95'][1]:.4f}] "
              f"p={r['term_means_p_value']:.3f} qubits={r['fragment_qubits']} if={r['circuits_with_if_test']} "
              f"({r['runtime_s']:.0f}s)")
    data = {
        "protocol": {"N_MC": N_MC, "trials": args.trials, "p1": P1, "p2": P2,
                     "seeds": f"SeedSequence({SEED_ROOT}, spawn_key=(case, observable, setting))"},
        "versions": {pkg: version(pkg) for pkg in ("qiskit", "qiskit-aer", "numpy")},
        "records": records,
        "replication": {
            **{k: records[worst][k] for k in ("case", "observable_name", "setting")},
            "runs": REPLICAS, "trials_per_run": REPLICA_TRIALS, "shots": sum(r["shots"] for r in replicas),
            "p_values": [r["term_means_p_value"] for r in replicas], "pooled_p_value": pooled[2],
        },
        "summary": {
            "inside_ci": sum(r["prediction_inside_ci"] for r in records), "num_points": len(records),
            "min_p_value": min(r["term_means_p_value"] for r in records),
            "total_shots": sum(r["shots"] for r in records),
            "max_abs_log_ratio": max(abs(math.log(r["observed_rmse"] / r["predicted_rmse"])) for r in records),
        },
    }
    args.output.write_text(json.dumps(data, indent=2), encoding="utf-8")
    print(json.dumps({**data["summary"], "replication": data["replication"]}, indent=2))


if __name__ == "__main__":
    main()
