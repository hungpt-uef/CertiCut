"""Finite-shot and noisy validation of the RACF ancilla-free direct-cut plan (Gamma = 12.52).

Same inputs, observables, shot budget and noise model as ``run_racf_phase3_finite_shot.py``; the
plan is the RACF optimum with ``direct_cut_mode="ufrecht"``, whose only crossing gate is one CCZ.
It is executed twice with ``certicut.qiskit_bridge.zx_cut``: with the 10-term chain cut RACF
selects (Gamma = ((22 + sqrt(97)) / 9)^2 = 12.52) and with the 16-term ZX cut of Ufrecht et al.
(Gamma = 20.25). Shots are drawn from the exact outcome distribution of every fragment circuit,
averaged over the random unitaries of the chain cut. The two cases
are the ones whose value the manuscript reports. The two-qubit RACF plan and the fixed plan are
read from the Phase 3 JSON for comparison.

Seeds: SeedSequence(SEED_ROOT, spawn_key=(case, observable, setting[, 1 for the chain cut])).
Outputs: results/racf/racf_zx_finite_shot.json, RACF_ZX_FINITE_SHOT.md.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from importlib.metadata import version
from pathlib import Path
from typing import Any

import numpy as np
from qiskit.quantum_info import Operator

ROOT = Path(__file__).resolve().parents[1]
for entry in (ROOT, ROOT / "scripts"):
    if str(entry) not in sys.path:
        sys.path.insert(0, str(entry))

from certicut.costs.chain_cut import chain_cut_gamma  # noqa: E402
from certicut.optimization.racf import solve_racf  # noqa: E402
from certicut.qiskit_bridge.finite_shot_prediction import (  # noqa: E402
    bootstrap_rmse_ci,
    depolarizing_noise_model,
    paired_bootstrap_ratio_ci,
    predict_rmse,
)
from certicut.qiskit_bridge.zx_cut import (  # noqa: E402
    build_zx_plan_terms,
    exact_zx_expectations,
    run_zx_mc_trials,
)
from run_racf_phase3_finite_shot import (  # noqa: E402
    N_MC,
    NUM_TRIALS,
    P1,
    P2,
    case_builders,
    consolidate,
    lower_opt3,
    observables,
)

OUT_DIR = ROOT / "results" / "racf"
JSON_PATH = OUT_DIR / "racf_zx_finite_shot.json"
REPORT_PATH = OUT_DIR / "RACF_ZX_FINITE_SHOT.md"
PHASE3_PATH = OUT_DIR / "racf_phase3_finite_shot.json"
CASES = ("CCZ*RZZ", "Toffoli carry-fanout")
SEED_ROOT = 20261223
SETTINGS = ("ideal", "noisy")
CHAIN_GAMMA_SQ = chain_cut_gamma(math.pi, 2, 1) ** 2
# decomposition -> (Gamma, extra spawn-key words)
DECOMPOSITIONS = {"chain": (CHAIN_GAMMA_SQ, (1,)), "ufrecht": (20.25, ())}


def zx_plan(native) -> dict[str, Any]:
    n = native.num_qubits
    racf = solve_racf(
        lower_opt3(native),
        num_fragments=2,
        lower_capacities=(n // 2, n // 2),
        upper_capacities=((n + 1) // 2, (n + 1) // 2),
        direct_cut_mode="ufrecht",
        lift_lowered_3q=True,
        consolidate_background_2q=True,
        time_limit_s=120.0,
        build_realized=True,
    )
    circuit = consolidate(racf.realized_circuit)
    if not Operator(circuit).equiv(Operator(native), atol=1e-7):
        raise RuntimeError("ZX plan circuit is not equivalent to the native program")
    return {"circuit": circuit, "partition": tuple(int(x) for x in racf.partition), "optimizer_Gamma": float(racf.gamma)}


def _job(payload: dict[str, Any]) -> dict[str, Any]:
    t0 = time.time()
    decomposition = payload["decomposition"]
    terms = build_zx_plan_terms(
        payload["circuit"], payload["partition"], payload["observable"], decomposition=decomposition
    )
    if not math.isclose(terms.Gamma, DECOMPOSITIONS[decomposition][0], rel_tol=1e-9):
        raise RuntimeError(f"{decomposition}: unexpected Gamma {terms.Gamma}")
    noise = depolarizing_noise_model(P1, P2)
    terms.mu_ideal = exact_zx_expectations(terms)
    terms.mu_noisy = exact_zx_expectations(terms, noise_model=noise)
    out: dict[str, Any] = {
        "case": payload["case"],
        "decomposition": decomposition,
        "observable_name": payload["observable_name"],
        "observable": payload["observable"],
        "partition": list(payload["partition"]),
        "num_terms": terms.num_terms,
        "Gamma_terms": terms.Gamma,
        "Gamma_optimizer": payload["optimizer_Gamma"],
        "reference": terms.reference,
        "exact_reconstruction_error": abs(
            float(np.dot(terms.coefficients, np.prod(terms.mu_ideal, axis=1))) - terms.reference
        ),
    }
    for s, setting in enumerate(SETTINGS):
        noisy = setting == "noisy"
        pred = predict_rmse(terms, N_MC, noisy=noisy)
        root = np.random.SeedSequence(
            SEED_ROOT, spawn_key=(*payload["seed_key"], s, *DECOMPOSITIONS[decomposition][1])
        )
        est = run_zx_mc_trials(
            terms, n_mc=N_MC, trial_seed_sequences=root.spawn(payload["trials"]), noise_model=noise if noisy else None
        )
        err = est - terms.reference
        lo, hi = bootstrap_rmse_ci(err)
        out[setting] = {
            "predicted_bias": pred.bias,
            "predicted_rmse": pred.rmse,
            "observed_rmse": float(np.sqrt(np.mean(err**2))),
            "observed_rmse_ci95": [lo, hi],
            "prediction_inside_ci": bool(lo <= pred.rmse <= hi),
            "errors": err.tolist(),
        }
    out["runtime_s"] = time.time() - t0
    return out


def compare(records: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """RMSE of each Phase 3 plan and of the Ufrecht cut over that of the chain cut (independent streams)."""
    phase3 = json.loads(PHASE3_PATH.read_text(encoding="utf-8"))
    other = {(r["case"], r["observable_name"], r["plan"]): r for r in phase3["records"]}
    ufrecht = {(r["case"], r["observable_name"]): r for r in records if r["decomposition"] == "ufrecht"}
    rows = []
    for r in (r for r in records if r["decomposition"] == "chain"):
        for plan in ("racf", "fixed", "ufrecht"):
            o = ufrecht[(r["case"], r["observable_name"])] if plan == "ufrecht" else other[(r["case"], r["observable_name"], plan)]
            if not math.isclose(o["reference"], r["reference"], abs_tol=1e-9):
                raise RuntimeError("Phase 3 and ZX runs do not share the same input state")
            for setting in SETTINGS:
                num, den = np.asarray(o[setting]["errors"]), np.asarray(r[setting]["errors"])
                rows.append({
                    "case": r["case"], "observable_name": r["observable_name"], "setting": setting, "other_plan": plan,
                    "other_Gamma": o["Gamma_terms"],
                    "other_predicted_rmse": o[setting]["predicted_rmse"],
                    "other_observed_rmse": o[setting]["observed_rmse"],
                    "predicted_ratio": o[setting]["predicted_rmse"] / r[setting]["predicted_rmse"],
                    "observed_ratio": float(np.sqrt(np.mean(num**2) / np.mean(den**2))),
                    "ratio_ci95": list(paired_bootstrap_ratio_ci(num, den)),
                    "sqrt_gamma_ratio": math.sqrt(o["Gamma_terms"] / r["Gamma_terms"]),
                })
    return rows


def write_report(data: dict[str, Any], path: Path) -> None:
    s = data["summary"]
    lines = [
        "# RACF ancilla-free direct-cut plan: finite-shot and noisy validation",
        "",
        f"Protocol: pooled multinomial QPD Monte Carlo, N_MC = {data['protocol']['N_MC']}, "
        f"{data['protocol']['trials']} trials; seeds: {data['protocol']['seeds']}. Noise: depolarizing p1 = {P1}, "
        f"p2 = {P2}, no readout error. Cuts of the crossing CCZ: chain (10 terms, Gamma = {CHAIN_GAMMA_SQ:.2f}) and Ufrecht et al. "
        "(2023), Eq. (28) (16 terms, Gamma = 20.25).",
        "",
        "| Case | Observable | Cut | Setting | Pred. RMSE | Obs. RMSE [95% CI] | inside CI |",
        "|---|---|---|---|---:|---|:---:|",
    ]
    for r in data["records"]:
        for setting in SETTINGS:
            d = r[setting]
            lo, hi = d["observed_rmse_ci95"]
            lines.append(
                f"| {r['case']} | {r['observable_name']} | {r['decomposition']} | {setting} | {d['predicted_rmse']:.4f} | "
                f"{d['observed_rmse']:.4f} [{lo:.4f}, {hi:.4f}] | {'yes' if d['prediction_inside_ci'] else 'NO'} |"
            )
    lines += [
        "",
        "## RMSE of the other plan over RMSE of the chain-cut plan",
        "",
        "| Case | Observable | Setting | Other plan | Gamma | Observed ratio [95% CI] | Predicted ratio | sqrt Gamma ratio |",
        "|---|---|---|---|---:|---|---:|---:|",
    ]
    for c in data["comparisons"]:
        lines.append(
            f"| {c['case']} | {c['observable_name']} | {c['setting']} | {c['other_plan']} | {c['other_Gamma']:.2f} | "
            f"{c['observed_ratio']:.2f} [{c['ratio_ci95'][0]:.2f}, {c['ratio_ci95'][1]:.2f}] | "
            f"{c['predicted_ratio']:.2f} | {c['sqrt_gamma_ratio']:.2f} |"
        )
    lines += [
        "",
        "## Aggregate",
        "",
        f"- Predicted RMSE inside observed 95% CI: {s['inside_ci']}/{s['num_points']}.",
        f"- Max |log(obs/pred)|: {s['max_abs_log_ratio']:.3f}.",
        f"- Max exact-reconstruction error: {s['max_reconstruction_error']:.2e}.",
        "",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--trials", type=int, default=NUM_TRIALS)
    ap.add_argument("--output", default=str(JSON_PATH))
    ap.add_argument("--report", default=str(REPORT_PATH))
    args = ap.parse_args()

    natives = {name: native for name, _, native in case_builders(False) if name in CASES}
    payloads = []
    for case_idx, case in enumerate(CASES):
        plan = zx_plan(natives[case])
        if not math.isclose(plan["optimizer_Gamma"], CHAIN_GAMMA_SQ, rel_tol=1e-9):
            raise RuntimeError(f"{case}: expected the chain-cut plan, got Gamma = {plan['optimizer_Gamma']}")
        for obs_idx, (obs_name, obs) in enumerate(observables(natives[case].num_qubits).items()):
            for decomposition in DECOMPOSITIONS:
                payloads.append({"seed_key": (case_idx, obs_idx), "case": case, "observable_name": obs_name,
                                 "observable": obs, "trials": args.trials, "decomposition": decomposition, **plan})

    os.environ["OMP_NUM_THREADS"] = "1"
    records = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for future in as_completed([pool.submit(_job, p) for p in payloads]):
            r = future.result()
            records.append(r)
            print(f"  {r['case']:<22} {r['observable_name']:<12} {r['decomposition']:<8} "
                  f"ideal pred/obs={r['ideal']['predicted_rmse']:.4f}/{r['ideal']['observed_rmse']:.4f} "
                  f"noisy pred/obs={r['noisy']['predicted_rmse']:.4f}/{r['noisy']['observed_rmse']:.4f} "
                  f"({r['runtime_s']:.0f}s)", flush=True)
    records.sort(key=lambda r: (CASES.index(r["case"]), r["observable_name"], r["decomposition"]))

    points = [(r[s]["predicted_rmse"], r[s]["observed_rmse"], r[s]["prediction_inside_ci"])
              for r in records for s in SETTINGS]
    data = {
        "protocol": {"N_MC": N_MC, "trials": args.trials, "p1": P1, "p2": P2,
                     "seeds": f"SeedSequence({SEED_ROOT}, spawn_key=(case, observable, setting)).spawn(trials)"},
        "versions": {pkg: version(pkg) for pkg in ("qiskit", "qiskit-aer", "numpy", "scipy")},
        "records": records,
        "comparisons": compare(records),
        "summary": {
            "num_points": len(points),
            "inside_ci": int(sum(1 for *_, ok in points if ok)),
            "max_abs_log_ratio": float(max(abs(math.log(o / p)) for p, o, _ in points)),
            "max_reconstruction_error": float(max(r["exact_reconstruction_error"] for r in records)),
        },
    }
    Path(args.output).write_text(json.dumps(data, indent=2), encoding="utf-8")
    write_report(data, Path(args.report))
    print(json.dumps(data["summary"], indent=2))


if __name__ == "__main__":
    main()
