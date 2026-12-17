"""Diagnose the noise-free MSE deficit of the finite-shot study (main-text Fig. 4).

The 24 noise-free points of ``run_racf_phase3_finite_shot.py`` give a mean observed-to-predicted
MSE ratio of about 0.90. This script separates the two possible causes.

1. Classical sampling.  For every one of the 24 noise-free points it draws the pooled multinomial
   QPD estimator directly from the exact fragment expectations: each of the ``n_t`` shots of term
   ``t`` on fragment ``f`` is an independent +-1 outcome with mean ``mu_{t,f}``.  No simulator is
   involved, so the observed MSE must match the pooled-variance formula if the formula is right.
2. Aer with more trials.  For three noise-free points it reruns the Aer protocol of the main
   study with 1,000 fresh trials (trial seeds disjoint from the main run).

Output: results/racf/finite_shot_seed_check.json
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
for p in (ROOT, ROOT / "scripts"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from certicut.qiskit_bridge.finite_shot_prediction import (  # noqa: E402
    build_cut_plan_terms,
    exact_fragment_expectations,
    predict_rmse,
    run_mc_trials,
)
from run_racf_phase3_finite_shot import N_MC, case_builders, observables, plan_circuits  # noqa: E402

OUT = ROOT / "results" / "racf" / "finite_shot_seed_check.json"
CLASSICAL_TRIALS = 20_000
AER_TRIALS = 1_000
AER_SEED_START = 100_000  # first run used trial seeds 0..99
FRESH_BLOCK_START = 200_000
NULL_REPLICATES = 2_000
MAIN_TRIALS = 100
# This check concerns the first finite-shot run (integer seeds 0..99 shared by every point).
_MAIN = json.loads((ROOT / "results" / "racf" / "racf_phase3_finite_shot_seeds0-99.json").read_text(encoding="utf-8"))
MAIN_RATIO = {(r["case"], r["plan"], r["observable_name"]):
              float(np.mean(np.square(r["ideal"]["errors"])) / r["ideal"]["predicted_rmse"] ** 2)
              for r in _MAIN["records"]}
MAIN_IDEAL_RATIOS = list(MAIN_RATIO.values())
AER_POINTS = [
    ("CCP(pi/4)*RZZ", "fixed", "Z^n"),
    ("CCP(pi/4)*RZZ", "racf", "Z^n"),
    ("TFIM grid n=6 (1 step)", "fixed", "Z^n"),
]


def classical_estimates(coeffs: np.ndarray, mu: np.ndarray, n_mc: int, trials: int, seed: int) -> np.ndarray:
    """Pooled multinomial QPD estimator with independent +-1 shots drawn from exact means."""
    rng = np.random.default_rng(seed)
    abs_a = np.abs(coeffs)
    gamma = float(abs_a.sum())
    counts = rng.multinomial(n_mc, abs_a / gamma, size=trials)  # (T, M)
    prod = np.ones(counts.shape, dtype=float)
    safe = np.maximum(counts, 1)
    for f in range(mu.shape[1]):
        p_plus = np.clip((1.0 + mu[:, f]) / 2.0, 0.0, 1.0)
        k = rng.binomial(counts, np.broadcast_to(p_plus, counts.shape))
        prod *= 2.0 * k / safe - 1.0
    prod[counts == 0] = 0.0
    return (np.sign(coeffs) * gamma / n_mc * counts * prod).sum(axis=1)


def _aer_chunk(payload: dict[str, Any]) -> list[float]:
    os.environ["OMP_NUM_THREADS"] = "1"
    terms = build_cut_plan_terms(payload["circuit"], payload["partition"], payload["observable"])
    return run_mc_trials(terms, n_mc=N_MC, seeds=payload["seeds"]).tolist()


def ratio_stats(err: np.ndarray, pred_mse: float, seed: int = 2026) -> dict[str, float]:
    sq = err**2 / pred_mse
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, sq.size, (10_000, sq.size))
    lo, hi = np.quantile(sq[idx].mean(axis=1), [0.025, 0.975])
    return {"mse_ratio": float(sq.mean()), "se": float(sq.std(ddof=1) / np.sqrt(sq.size)),
            "ci95": [float(lo), float(hi)], "trials": int(sq.size)}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--skip-aer", action="store_true")
    ap.add_argument("--fresh-block", action="store_true", help="rerun all 24 noise-free points on fresh seeds")
    args = ap.parse_args()
    t0 = time.time()

    points: dict[tuple[str, str, str], dict[str, Any]] = {}
    for name, _family, native in case_builders(quick=False):
        plans = plan_circuits(native)
        for plan, info in plans.items():
            for obs_name, obs in observables(native.num_qubits).items():
                terms = build_cut_plan_terms(info["circuit"], info["partition"], obs)
                terms.mu_ideal = exact_fragment_expectations(terms)
                points[(name, plan, obs_name)] = {"terms": terms, "circuit": info["circuit"],
                                                  "partition": info["partition"], "observable": obs}
        print(f"built {name}", flush=True)

    classical = []
    for i, (key, pt) in enumerate(points.items()):
        terms = pt["terms"]
        pred = predict_rmse(terms, N_MC, noisy=False)
        est = classical_estimates(terms.coefficients, terms.mu_ideal, N_MC, CLASSICAL_TRIALS, seed=500_000 + i)
        st = ratio_stats(est - terms.reference, pred.rmse**2)
        classical.append({"case": key[0], "plan": key[1], "observable_name": key[2],
                          "predicted_rmse": pred.rmse, **st})
        print(f"classical {key}: MSE ratio {st['mse_ratio']:.3f} +- {st['se']:.3f}", flush=True)
    cl_ratios = np.array([c["mse_ratio"] for c in classical])

    # Null distribution of the 24-point mean MSE ratio when every point uses only 100 trials,
    # as in the main study.  Points that share a QPD plan (both observables of one plan, and the
    # two identical TFIM plans) share the multinomial stream, as they share trial seeds there.
    plan_key = {}
    for key in points:
        case, plan, _ = key
        same = case.startswith("TFIM")  # RACF keeps the fixed plan on TFIM
        plan_key[key] = (case, "fixed" if same else plan)
    stream = {k: 700_000 + i for i, k in enumerate(dict.fromkeys(plan_key.values()))}
    batch = np.zeros((NULL_REPLICATES, len(points)))
    for j, (key, pt) in enumerate(points.items()):
        terms = pt["terms"]
        pred = predict_rmse(terms, N_MC, noisy=False)
        chunk = 50  # replicates per call, to bound memory (trials x terms)
        for c in range(NULL_REPLICATES // chunk):
            est = classical_estimates(terms.coefficients, terms.mu_ideal, N_MC, chunk * MAIN_TRIALS,
                                      seed=[stream[plan_key[key]], c])
            sq = ((est - terms.reference) ** 2 / pred.rmse**2).reshape(chunk, MAIN_TRIALS)
            batch[c * chunk:(c + 1) * chunk, j] = sq.mean(axis=1)
    means = batch.mean(axis=1)
    main_mean = float(np.mean(MAIN_IDEAL_RATIOS)) if MAIN_IDEAL_RATIOS else None
    null = {
        "replicates": NULL_REPLICATES,
        "trials_per_point": MAIN_TRIALS,
        "median_single_point_ratio": float(np.median(batch)),
        "mean_of_24_quantiles": {q: float(np.quantile(means, q)) for q in (0.01, 0.025, 0.05, 0.5)},
    }
    print("null:", json.dumps(null), flush=True)

    aer = []
    if not args.skip_aer:
        seeds = list(range(AER_SEED_START, AER_SEED_START + AER_TRIALS))
        chunks = np.array_split(seeds, args.workers)
        os.environ["OMP_NUM_THREADS"] = "1"
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            futs = {key: [pool.submit(_aer_chunk, {"circuit": points[key]["circuit"],
                                                   "partition": points[key]["partition"],
                                                   "observable": points[key]["observable"],
                                                   "seeds": [int(s) for s in ch]}) for ch in chunks]
                    for key in AER_POINTS}
            for key, fs in futs.items():
                est = np.array([v for f in fs for v in f.result()])
                terms = points[key]["terms"]
                pred = predict_rmse(terms, N_MC, noisy=False)
                st = ratio_stats(est - terms.reference, pred.rmse**2)
                aer.append({"case": key[0], "plan": key[1], "observable_name": key[2],
                            "predicted_rmse": pred.rmse, "observed_rmse": float(np.sqrt(np.mean((est - terms.reference) ** 2))),
                            **st, "errors": (est - terms.reference).tolist()})
                print(f"aer {key}: MSE ratio {st['mse_ratio']:.3f} CI {st['ci95']}", flush=True)

    elif OUT.exists():
        aer = json.loads(OUT.read_text(encoding="utf-8")).get("aer", [])

    # Repeat the main study on all 24 noise-free points with a fresh block of 100 trial seeds
    # (same seed structure as the main run: every point uses the same trial seeds).
    block = json.loads(OUT.read_text(encoding="utf-8")).get("aer_fresh_block") if OUT.exists() else None
    if args.fresh_block:
        seeds = [int(s) for s in range(FRESH_BLOCK_START, FRESH_BLOCK_START + MAIN_TRIALS)]
        os.environ["OMP_NUM_THREADS"] = "1"
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            futs = {key: pool.submit(_aer_chunk, {"circuit": pt["circuit"], "partition": pt["partition"],
                                                  "observable": pt["observable"], "seeds": seeds})
                    for key, pt in points.items()}
            rows = []
            for key, f in futs.items():
                est = np.array(f.result())
                terms = points[key]["terms"]
                pred = predict_rmse(terms, N_MC, noisy=False)
                r = float(np.mean((est - terms.reference) ** 2) / pred.rmse**2)
                rows.append({"case": key[0], "plan": key[1], "observable_name": key[2], "mse_ratio": r,
                             "main_run_mse_ratio": MAIN_RATIO[key]})
                print(f"fresh block {key}: {r:.3f} (main {MAIN_RATIO[key]:.3f})", flush=True)
        vals = np.array([r["mse_ratio"] for r in rows])
        block = {"trial_seeds": [seeds[0], seeds[-1]], "points": rows, "mean_mse_ratio": float(vals.mean()),
                 "se": float(vals.std(ddof=1) / np.sqrt(vals.size))}
        print("fresh block mean", block["mean_mse_ratio"], flush=True)
    main_ratio = MAIN_RATIO
    null["main_run_mean"] = main_mean
    null["p_mean_at_or_below_main"] = float(np.mean(means <= main_mean)) if main_mean is not None else None
    for a in aer:
        a["main_run_mse_ratio_100_trials"] = main_ratio[(a["case"], a["plan"], a["observable_name"])]

    data = {
        "protocol": {"N_MC": N_MC, "classical_trials": CLASSICAL_TRIALS, "classical_seed": "500000+point index",
                     "aer_trials": AER_TRIALS, "aer_trial_seeds": [AER_SEED_START, AER_SEED_START + AER_TRIALS - 1],
                     "aer_sampler": "one Aer SamplerV2 job per fragment subexperiment, independent seeds (as in the main study)"},
        "classical": classical,
        "classical_summary": {"num_points": len(classical), "mean_mse_ratio": float(cl_ratios.mean()),
                              "se": float(cl_ratios.std(ddof=1) / np.sqrt(cl_ratios.size)),
                              "min": float(cl_ratios.min()), "max": float(cl_ratios.max())},
        "null_100_trials": null,
        "aer_fresh_block": block,
        "aer": aer,
        "runtime_s": time.time() - t0,
    }
    OUT.write_text(json.dumps(data, indent=2), encoding="utf-8")
    print(json.dumps(data["classical_summary"], indent=2))


if __name__ == "__main__":
    main()
