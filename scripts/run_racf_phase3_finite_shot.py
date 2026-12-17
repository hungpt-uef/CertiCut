"""RACF Phase 3 (manuscript Sec. 6.3): finite-shot and noisy validation of the predicted RMSE.

For every case two executable gate-cut plans are compared on the SAME input state:
  * fixed  - the fixed-representation baseline: Qiskit opt3 lowering + ConsolidateBlocks, cut at its
             own exact 2q-QPD MIP optimum (what a representation-blind cut finder would execute);
  * racf   - the RACF SW-only (0-ancilla, pure 2q-QPD) realized circuit, consolidated, cut at the
             RACF optimum partition.

For each plan / observable / noise setting we
  1. enumerate every QPD term (exact, no truncation) and check gamma^2 against the optimizer's Gamma;
  2. compute exact per-fragment expectations mu_{i,f} (Aer density matrix, deferred measurement);
  3. predict RMSE from the exact pooled-variance formula (+ noise bias);
  4. run the standard pooled multinomial QPD Monte Carlo (N_MC = 1365, 200 trials) with Aer SamplerV2
     on the actual mid-circuit-measurement fragment circuits and report observed RMSE with a
     bootstrap CI.
Seeds: every (case, plan, observable, noise setting) has its own stream,
SeedSequence(SEED_ROOT, spawn_key=(case, plan, observable, setting)).spawn(trials), so all points are
independent. --legacy-seeds reproduces the first run (integer trial seeds 0..trials-1 shared by all
points; archived as racf_phase3_finite_shot_seeds0-99.json).
Outputs: results/racf/racf_phase3_finite_shot.json, RACF_PHASE3_REPORT.md, fig_phase3_rmse_parity.{pdf,png}.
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
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import Operator
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import Collect2qBlocks, ConsolidateBlocks

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from certicut.circuits.racf_natural import ising_grid_trotter  # noqa: E402
from certicut.graph.interaction import build_interaction_graph  # noqa: E402
from certicut.optimization.k_partition import solve_scip_k_partition  # noqa: E402
from certicut.optimization.racf import solve_racf  # noqa: E402
from certicut.qiskit_bridge.finite_shot_prediction import (  # noqa: E402
    bootstrap_rmse_ci,
    build_cut_plan_terms,
    depolarizing_noise_model,
    exact_fragment_expectations,
    paired_bootstrap_ratio_ci,
    predict_rmse,
    predicted_mc_variance,
    predicted_mc_variance_two_fragment_closed_form,
    qpd_term_count,
    run_mc_trials,
)

OUT_DIR = ROOT / "results" / "racf"
N_MC = 1365
NUM_TRIALS = 200
SEED_ROOT = 20261217
PLAN_INDEX = {"fixed": 0, "racf": 1}
SETTING_INDEX = {"ideal": 0, "noisy": 1}
MAX_TERMS = 2000
P1, P2 = 1e-3, 1e-2


def consolidate(qc: QuantumCircuit) -> QuantumCircuit:
    return PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]).run(qc)


def lower_opt3(qc: QuantumCircuit) -> QuantumCircuit:
    low = transpile(qc, basis_gates=["rz", "sx", "x", "cx"], optimization_level=3, seed_transpiler=0)
    if not Operator(low).equiv(Operator(qc), atol=1e-7):
        # ElidePermutations produced a non-trivial output permutation; fall back to level 2
        low = transpile(qc, basis_gates=["rz", "sx", "x", "cx"], optimization_level=2, seed_transpiler=0)
        if not Operator(low).equiv(Operator(qc), atol=1e-7):
            raise RuntimeError("lowering is not unitary-equivalent without a layout permutation")
    return low


def sw_ccp(n: int, perm: tuple[int, int, int], alpha: float) -> QuantumCircuit:
    a, b, c = perm
    qc = QuantumCircuit(n)
    qc.cp(alpha / 2.0, b, c)
    qc.cx(a, b)
    qc.cp(-alpha / 2.0, b, c)
    qc.cx(a, b)
    qc.cp(alpha / 2.0, a, c)
    return qc


def input_layer(n: int, seed: int) -> QuantumCircuit:
    rng = np.random.default_rng(seed)
    qc = QuantumCircuit(n)
    for q in range(n):
        qc.ry(float(rng.uniform(0.2, 1.3)), q)
        qc.rz(float(rng.uniform(0.0, 2 * math.pi)), q)
    return qc


def modular_ccp(n: int) -> QuantumCircuit:
    h = n // 2
    b0, b1, b2, b3 = h - 2, h - 1, h, h + 1
    left = list(range(0, h - 1))
    right = [h, *range(h + 2, n)]
    qc = QuantumCircuit(n)
    for _ in range(1):
        for i in range(len(left) - 1):
            qc.cx(left[i], left[i + 1])
        for q in left:
            qc.ry(0.31, q)
        for i in range(len(right) - 1):
            qc.cx(right[i], right[i + 1])
        for q in right:
            qc.ry(0.47, q)
    qc.compose(sw_ccp(n, (b1, b2, b0), math.pi / 4.0), inplace=True)
    qc.rzz(math.pi / 16.0, b2, b3)
    return qc


def case_builders(quick: bool) -> list[tuple[str, str, QuantumCircuit]]:
    """(name, family, input circuit). The circuit is the *native* program with an input layer."""
    cases: list[tuple[str, str, QuantumCircuit]] = []
    for label, alpha in (("CCP(pi/4)*RZZ", math.pi / 4.0), ("CCP(pi/2)*RZZ", math.pi / 2.0), ("CCZ*RZZ", math.pi)):
        qc = input_layer(4, 7)
        qc.compose(sw_ccp(4, (1, 2, 0), alpha), inplace=True)  # representation B
        qc.rzz(math.pi / 16.0, 2, 3)
        cases.append((label, "counterexample_4q", qc))
        if quick:
            break
    if not quick:
        tof = input_layer(4, 7)
        tof.h(2)
        tof.compose(sw_ccp(4, (1, 2, 0), math.pi), inplace=True)
        tof.h(2)
        tof.cx(2, 3)
        cases.append(("Toffoli carry-fanout", "counterexample_4q", tof))
        for n in (8,):
            qc = input_layer(n, 11)
            qc.compose(modular_ccp(n), inplace=True)
            cases.append((f"Modular CCP(pi/4) n={n}", "modular", qc))
        tfim = input_layer(6, 13)
        tfim.compose(ising_grid_trotter(6, steps=1, dt=0.3, seed=6), inplace=True)
        cases.append(("TFIM grid n=6 (1 step)", "trotter_ising", tfim))
    return cases


def observables(n: int) -> dict[str, str]:
    return {"Z^n": "Z" * n, "X_0 X_{n-1}": "X" + "I" * (n - 2) + "X"}


def plan_circuits(native: QuantumCircuit) -> dict[str, dict[str, Any]]:
    n = native.num_qubits
    lower, upper = (n // 2, n // 2), ((n + 1) // 2, (n + 1) // 2)
    lowered = lower_opt3(native)
    fixed_circ = consolidate(lowered)
    graph = build_interaction_graph(fixed_circ, cost_model="qiskit_qpd")
    fixed = solve_scip_k_partition(graph, num_fragments=2, lower_capacities=lower, upper_capacities=upper, time_limit_s=120.0)
    racf = solve_racf(
        lowered,
        num_fragments=2,
        lower_capacities=lower,
        upper_capacities=upper,
        direct_cut_mode="none",
        lift_lowered_3q=True,
        consolidate_background_2q=True,
        time_limit_s=120.0,
        build_realized=True,
    )
    racf_circ = consolidate(racf.realized_circuit)
    for name, circ in (("fixed", fixed_circ), ("racf", racf_circ)):
        if not Operator(circ).equiv(Operator(native), atol=1e-7):
            raise RuntimeError(f"{name} plan circuit is not equivalent to the native program")
    return {
        "fixed": {"circuit": fixed_circ, "partition": tuple(int(x) for x in fixed.partition), "optimizer_Gamma": float(fixed.gamma)},
        "racf": {"circuit": racf_circ, "partition": tuple(int(x) for x in racf.partition), "optimizer_Gamma": float(racf.gamma),
                 "lifted": int(racf.num_lifted_gates), "num_mq": int(racf.num_multi_qubit_gates)},
    }


def _job(payload: dict[str, Any]) -> dict[str, Any]:
    """One (case, plan, observable): exact mu (ideal + noisy), predictions, and both MC runs."""
    t0 = time.time()
    circuit = payload["circuit"]
    terms = build_cut_plan_terms(circuit, payload["partition"], payload["observable"])
    noise = depolarizing_noise_model(P1, P2)
    terms.mu_ideal = exact_fragment_expectations(terms)
    terms.mu_noisy = exact_fragment_expectations(terms, noise_model=noise)
    recon_err = abs(float(np.dot(terms.coefficients, np.prod(terms.mu_ideal, axis=1))) - terms.reference)
    out: dict[str, Any] = {
        "case": payload["case"],
        "plan": payload["plan"],
        "observable_name": payload["observable_name"],
        "observable": payload["observable"],
        "partition": list(payload["partition"]),
        "num_terms": terms.num_terms,
        "num_fragments": len(terms.labels),
        "num_cut_instructions": terms.num_cut_instructions,
        "Gamma_terms": terms.Gamma,
        "Gamma_optimizer": payload["optimizer_Gamma"],
        "reference": terms.reference,
        "exact_reconstruction_error": recon_err,
    }
    if len(terms.labels) == 2:
        out["closed_form_vs_general_variance_abs_diff"] = abs(
            predicted_mc_variance(terms.coefficients, terms.mu_ideal, N_MC)
            - predicted_mc_variance_two_fragment_closed_form(terms.coefficients, terms.mu_ideal, N_MC)
        )
    for setting, noisy in (("ideal", False), ("noisy", True)):
        pred = predict_rmse(terms, N_MC, noisy=noisy)
        model = noise if noisy else None
        if payload["seed_key"] is None:  # legacy: integer seeds shared by every point
            est = run_mc_trials(terms, n_mc=N_MC, seeds=list(range(payload["trials"])), noise_model=model)
        else:
            root = np.random.SeedSequence(SEED_ROOT, spawn_key=(*payload["seed_key"], SETTING_INDEX[setting]))
            est = run_mc_trials(terms, n_mc=N_MC, trial_seed_sequences=root.spawn(payload["trials"]),
                                noise_model=model)
        err = est - terms.reference
        lo, hi = bootstrap_rmse_ci(err)
        out[setting] = {
            "predicted_mean": pred.mean,
            "predicted_bias": pred.bias,
            "predicted_std": math.sqrt(max(pred.variance, 0.0)),
            "predicted_rmse": pred.rmse,
            "observed_mean": float(est.mean()),
            "observed_rmse": float(np.sqrt(np.mean(err**2))),
            "observed_rmse_ci95": [lo, hi],
            "prediction_inside_ci": bool(lo <= pred.rmse <= hi),
            "errors": err.tolist(),
        }
    out["runtime_s"] = time.time() - t0
    return out


def make_parity_plot(records: list[dict[str, Any]], stem: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(4.2, 4.0))
    styles = {("fixed", "ideal"): ("o", "#4C72B0", True), ("fixed", "noisy"): ("o", "#4C72B0", False),
              ("racf", "ideal"): ("s", "#DD8452", True), ("racf", "noisy"): ("s", "#DD8452", False)}
    allv = []
    for (plan, setting), (marker, color, filled) in styles.items():
        xs, ys, yerr = [], [], [[], []]
        for r in records:
            if r["plan"] != plan:
                continue
            d = r[setting]
            xs.append(d["predicted_rmse"])
            ys.append(d["observed_rmse"])
            yerr[0].append(d["observed_rmse"] - d["observed_rmse_ci95"][0])
            yerr[1].append(d["observed_rmse_ci95"][1] - d["observed_rmse"])
        if not xs:
            continue
        allv += xs + ys
        ax.errorbar(xs, ys, yerr=yerr, fmt=marker, ms=5, color=color, mfc=color if filled else "white",
                    ecolor=color, elinewidth=0.8, capsize=2, label=f"{'RACF' if plan == 'racf' else 'fixed rep.'}, {setting}")
    lo, hi = min(allv) * 0.8, max(allv) * 1.25
    ax.plot([lo, hi], [lo, hi], "k--", lw=0.8)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("Predicted RMSE (exact pooled variance + bias)")
    ax.set_ylabel(f"Observed RMSE ({len(records[0]['ideal']['errors'])} MC trials, 95% CI)")
    ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(stem.with_suffix(".pdf"))
    fig.savefig(stem.with_suffix(".png"), dpi=200)
    plt.close(fig)


def write_report(data: dict[str, Any], path: Path) -> None:
    recs = data["records"]
    lines = [
        "# RACF Phase 3 - finite-shot and noisy validation (Sec. 6.3)",
        "",
        f"Protocol: pooled multinomial QPD Monte Carlo, N_MC = {N_MC}, {data['protocol']['trials']} trials; seeds: "
        f"{data['protocol'].get('seeds', 'multinomial rng 10000+seed, shared by all points')}. "
        f"Every fragment subexperiment runs as its own Aer SamplerV2 job with its own seed. "
        f"Noise: depolarizing p1 = {P1} on rz/sx/x, p2 = {P2} on cx, no readout error. "
        "Predicted RMSE = sqrt(exact pooled variance + bias^2) from exact (density-matrix) fragment expectations. "
        "Observed RMSE CI: 10,000-resample bootstrap (seed 2026).",
        "",
        "## Plans",
        "",
        "| Case | n | Plan | Partition | Gamma (optimizer) | Gamma (enumerated terms) | #terms | #cut gates |",
        "|---|---:|---|---|---:|---:|---:|---:|",
    ]
    seen = set()
    for r in recs:
        key = (r["case"], r["plan"])
        if key in seen:
            continue
        seen.add(key)
        lines.append(
            f"| {r['case']} | {len(r['partition'])} | {r['plan']} | {''.join(map(str, r['partition']))} | "
            f"{r['Gamma_optimizer']:.3f} | {r['Gamma_terms']:.3f} | {r['num_terms']} | {r['num_cut_instructions']} |"
        )
    lines += [
        "",
        "## Predicted vs observed RMSE",
        "",
        "| Case | Observable | Plan | Setting | Pred. RMSE | Obs. RMSE [95% CI] | inside CI | Pred. bias |",
        "|---|---|---|---|---:|---|:---:|---:|",
    ]
    for r in recs:
        for setting in ("ideal", "noisy"):
            d = r[setting]
            lo, hi = d["observed_rmse_ci95"]
            lines.append(
                f"| {r['case']} | {r['observable_name']} | {r['plan']} | {setting} | {d['predicted_rmse']:.4f} | "
                f"{d['observed_rmse']:.4f} [{lo:.4f}, {hi:.4f}] | {'yes' if d['prediction_inside_ci'] else 'NO'} | {d['predicted_bias']:+.4f} |"
            )
    lines += ["", "## RACF vs fixed representation (paired by seed)", "",
              "| Case | Observable | Setting | RMSE fixed / RACF (obs.) [95% CI] | pred. ratio | Gamma ratio sqrt |",
              "|---|---|---|---|---:|---:|"]
    for c in data["comparisons"]:
        lines.append(
            f"| {c['case']} | {c['observable_name']} | {c['setting']} | {c['observed_ratio']:.3f} "
            f"[{c['ratio_ci95'][0]:.3f}, {c['ratio_ci95'][1]:.3f}] | {c['predicted_ratio']:.3f} | {c['sqrt_gamma_ratio']:.3f} |"
        )
    s = data["summary"]
    lines += [
        "",
        "## Aggregate",
        "",
        f"- Prediction points: {s['num_points']}; predicted RMSE inside observed 95% CI: {s['inside_ci']}/{s['num_points']}.",
        f"- Median |log(obs/pred)|: {s['median_abs_log_ratio']:.3f}; max: {s['max_abs_log_ratio']:.3f}.",
        f"- Max exact-reconstruction error of sum_i a_i prod_f mu_if vs statevector: {s['max_reconstruction_error']:.2e}.",
        f"- Max |Gamma_terms - Gamma_optimizer| / Gamma_optimizer: {s['max_gamma_rel_mismatch']:.2e}.",
        "",
    ]
    batched_path = path.parent / "racf_phase3_finite_shot_batched_sampler.json"
    if batched_path.exists():
        batched = json.loads(batched_path.read_text(encoding="utf-8"))
        bkey = {(r["case"], r["observable_name"], r["plan"]): r for r in batched["records"]}
        ratios = []
        for r in recs:
            b = bkey.get((r["case"], r["observable_name"], r["plan"]))
            if b is None:
                continue
            for setting in ("ideal", "noisy"):
                ratios.append(b[setting]["observed_rmse"] / r[setting]["predicted_rmse"])
        bs = batched["summary"]
        lines += [
            "## Sampler-seeding artefact (batched single-seed protocol)",
            "",
            "Running all subexperiments of a trial in ONE `SamplerV2(seed=seed).run(pubs)` call (the protocol of the "
            "original finite-shot audit) lets Aer derive per-circuit/per-shot random streams from overlapping seeds, "
            "i.e. common random numbers across QPD terms. With signed QPD coefficients this shrinks the observed "
            "variance below the independent-shot value: same cases, same multinomial draws, batched sampler gives "
            f"observed/predicted RMSE median {float(np.median(ratios)):.3f} (range {min(ratios):.3f}-{max(ratios):.3f}); "
            f"predicted RMSE inside the observed 95% CI on only {bs['inside_ci']}/{bs['num_points']} points. "
            "Raw data: `racf_phase3_finite_shot_batched_sampler.json`.",
            "",
        ]
    lines += [
        "![parity](fig_phase3_rmse_parity.png)",
        "",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--trials", type=int, default=NUM_TRIALS)
    ap.add_argument("--output", default=str(OUT_DIR / "racf_phase3_finite_shot.json"))
    ap.add_argument("--report", default=str(OUT_DIR / "RACF_PHASE3_REPORT.md"))
    ap.add_argument("--figure", default=str(OUT_DIR / "fig_phase3_rmse_parity"),
                    help="figure path without extension (.pdf and .png are written)")
    ap.add_argument("--legacy-seeds", action="store_true",
                    help="integer trial seeds 0..trials-1 shared by all points (first run)")
    ap.add_argument("--report-only", action="store_true", help="regenerate report and figure from --output JSON")
    args = ap.parse_args()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if args.report_only:
        data = json.loads(Path(args.output).read_text(encoding="utf-8"))
        make_parity_plot(data["records"], Path(args.figure))
        write_report(data, Path(args.report))
        return

    payloads = []
    case_meta = []
    for case_idx, (name, family, native) in enumerate(case_builders(args.quick)):
        plans = plan_circuits(native)
        case_meta.append({"case": name, "family": family, "n": native.num_qubits,
                          **{f"{p}_partition": list(v["partition"]) for p, v in plans.items()},
                          **{f"{p}_Gamma": v["optimizer_Gamma"] for p, v in plans.items()}})
        for plan, info in plans.items():
            terms, gamma_sq = qpd_term_count(info["circuit"], info["partition"])
            if terms > MAX_TERMS:
                print(f"skip {name}/{plan}: {terms} terms > {MAX_TERMS}")
                continue
            for obs_idx, (obs_name, obs) in enumerate(observables(native.num_qubits).items()):
                key = None if args.legacy_seeds else (case_idx, PLAN_INDEX[plan], obs_idx)
                payloads.append({"seed_key": key, "case": name, "plan": plan, "observable_name": obs_name, "observable": obs,
                                 "circuit": info["circuit"], "partition": info["partition"],
                                 "optimizer_Gamma": info["optimizer_Gamma"], "trials": args.trials})
        print(f"{name}: fixed Gamma={plans['fixed']['optimizer_Gamma']:.3f} racf Gamma={plans['racf']['optimizer_Gamma']:.3f}", flush=True)

    records = []
    # One OpenMP thread per worker process: Aer otherwise spawns one thread per core in every worker,
    # which oversubscribes the machine and can kill pool workers.
    os.environ["OMP_NUM_THREADS"] = "1"
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(_job, p) for p in payloads]
        for fut in as_completed(futures):
            r = fut.result()
            records.append(r)
            print(f"  {r['case']:<28} {r['plan']:<5} {r['observable_name']:<12} terms={r['num_terms']:<5} "
                  f"ideal pred/obs={r['ideal']['predicted_rmse']:.4f}/{r['ideal']['observed_rmse']:.4f} "
                  f"noisy pred/obs={r['noisy']['predicted_rmse']:.4f}/{r['noisy']['observed_rmse']:.4f} "
                  f"({r['runtime_s']:.0f}s)", flush=True)
    order = {p["case"]: i for i, p in enumerate(payloads)}
    records.sort(key=lambda r: (order[r["case"]], r["observable_name"], r["plan"]))

    comparisons = []
    by_key = {(r["case"], r["observable_name"], r["plan"]): r for r in records}
    for (case, obs, plan), r in by_key.items():
        if plan != "fixed" or (case, obs, "racf") not in by_key:
            continue
        rr = by_key[(case, obs, "racf")]
        for setting in ("ideal", "noisy"):
            ef, er = np.asarray(r[setting]["errors"]), np.asarray(rr[setting]["errors"])
            comparisons.append({
                "case": case, "observable_name": obs, "setting": setting,
                "observed_ratio": float(np.sqrt(np.mean(ef**2) / np.mean(er**2))),
                "ratio_ci95": list(paired_bootstrap_ratio_ci(ef, er)),
                "predicted_ratio": r[setting]["predicted_rmse"] / rr[setting]["predicted_rmse"],
                "sqrt_gamma_ratio": math.sqrt(r["Gamma_terms"] / rr["Gamma_terms"]),
            })

    pts = [(r[s]["predicted_rmse"], r[s]["observed_rmse"], r[s]["prediction_inside_ci"]) for r in records for s in ("ideal", "noisy")]
    logs = [abs(math.log(o / p)) for p, o, _ in pts]
    summary = {
        "num_points": len(pts),
        "inside_ci": int(sum(1 for *_, ok in pts if ok)),
        "median_abs_log_ratio": float(np.median(logs)),
        "max_abs_log_ratio": float(np.max(logs)),
        "max_reconstruction_error": float(max(r["exact_reconstruction_error"] for r in records)),
        "max_gamma_rel_mismatch": float(max(abs(r["Gamma_terms"] - r["Gamma_optimizer"]) / r["Gamma_optimizer"] for r in records)),
    }
    data = {
        "protocol": {"N_MC": N_MC, "trials": args.trials, "p1": P1, "p2": P2, "max_terms": MAX_TERMS,
                     "seeds": ("legacy: multinomial rng 10000+seed, Aer SeedSequence([seed, f, 0x51ED]), seeds 0..trials-1 shared by all points"
                               if args.legacy_seeds else
                               f"SeedSequence({SEED_ROOT}, spawn_key=(case, plan, observable, setting)).spawn(trials); per trial one child for the multinomial draw and one per fragment for the Aer job seeds"),
                     "bootstrap": {"resamples": 10000, "seed": 2026}},
        "versions": {pkg: version(pkg) for pkg in ("qiskit", "qiskit-aer", "qiskit-addon-cutting", "numpy", "scipy")},
        "cases": case_meta,
        "records": records,
        "comparisons": comparisons,
        "summary": summary,
    }
    Path(args.output).write_text(json.dumps(data, indent=2), encoding="utf-8")
    make_parity_plot(records, Path(args.figure))
    write_report(data, Path(args.report))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
