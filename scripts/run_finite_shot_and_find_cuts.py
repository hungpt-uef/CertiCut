"""Standard unbiased QPD Monte Carlo finite-shot validation (NO 1-shot-per-subcircuit floor).

Evaluates matched total fragment shot budget (N_MC = 1,365 QPD draws x 3 fragment circuits/draw
= 4,095 total fragment shots per trial, 100 trials) on:
1. The introductory four-qubit witness (native vs expanded, P0 vs P1) — direct control against
   the full-term 4,096-shot experiment in exact_term_shots.json to isolate the shot-floor effect.
2. The executable four-qubit Sleator-Weinfurter multi-qubit witness CCP(pi/4)_{0,1,2} * RZZ(pi/16)_{2,3}
   (Rep A vs Rep B, P_A* vs P_B*) — verifying real finite-shot RMSE penalties in both transfer
   directions on a witness that survives two-qubit consolidation, commutation passes, and opt-level 3.

Every case, trial, and fragment job has its own random stream (NumPy seed-sequence spawning).

Output: results/audits/monte_carlo_shots.json
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import PauliList, Statevector
from qiskit_addon_cutting import (
    cut_gates,
    generate_cutting_experiments,
    partition_problem,
    reconstruct_expectation_values,
)
from qiskit_addon_cutting.qpd import WeightType

from certicut.qiskit_bridge.finite_shot_prediction import TABLE_SEED_ENTROPY, run_pubs_independent

OUT_PATH = ROOT / "results" / "audits" / "monte_carlo_shots.json"
N_MC = 1365
N_TRIALS = 100
OBS = PauliList(["ZZZZ", "XIII"])


def run_mc_case(qc: QuantumCircuit, partition: tuple[int, ...], label_name: str, stream_key: tuple[int, ...]) -> dict:
    t0 = time.perf_counter()
    cuts = [
        i for i, inst in enumerate(qc.data)
        if len(inst.qubits) == 2 and len({partition[qc.find_bit(q).index] for q in inst.qubits}) == 2
    ]
    cut, _ = cut_gates(qc, cuts)
    problem = partition_problem(cut, list(partition), OBS)
    experiments, coeffs = generate_cutting_experiments(problem.subcircuits, problem.subobservables, np.inf)

    n_terms = len(coeffs)
    abs_c = np.array([abs(c[0]) for c in coeffs], dtype=float)
    sgn_c = np.array([1.0 if c[0] >= 0 else -1.0 for c in coeffs], dtype=float)
    gamma = float(abs_c.sum())
    probs = abs_c / gamma
    frags_per_term = sum(len(g) // n_terms for g in experiments.values())
    total_frag_shots = N_MC * frags_per_term
    ref = np.array([float(Statevector.from_instruction(qc).expectation_value(o).real) for o in OBS])

    # Pre-draw multinomial QPD term counts for all 100 trials so we only transpile sampled circuits
    trial_counts = []
    ever_active: set[int] = set()
    point = np.random.SeedSequence(TABLE_SEED_ENTROPY, spawn_key=stream_key)
    trial_streams = [trial.spawn(1 + len(experiments)) for trial in point.spawn(N_TRIALS)]
    for trial in range(N_TRIALS):
        rng = np.random.default_rng(trial_streams[trial][0])
        cnts = rng.multinomial(N_MC, probs)
        trial_counts.append(cnts)
        ever_active.update(np.flatnonzero(cnts > 0).tolist())

    # Lazy-transpile only circuits belonging to terms drawn at least once across the 100 trials
    transpiled_map: dict[tuple[object, int], QuantumCircuit] = {}
    for label, group in experiments.items():
        m = len(group) // n_terms
        indices = [t * m + j for t in sorted(ever_active) for j in range(m)]
        sub_list = [group[idx] for idx in indices]
        compiled = transpile(sub_list, basis_gates=["rz", "sx", "x", "cx", "measure"], optimization_level=0)
        for idx, cqc in zip(indices, compiled):
            transpiled_map[(label, idx)] = cqc

    estimates = []
    mean_active_terms = []
    for trial in range(N_TRIALS):
        cnts = trial_counts[trial]
        active = np.flatnonzero(cnts > 0)
        mean_active_terms.append(len(active))
        sampled_coeffs = [(float(sgn_c[t] * gamma * cnts[t] / N_MC), WeightType.EXACT) for t in active]
        results = {}
        for f, (label, group) in enumerate(experiments.items()):
            m = len(group) // n_terms
            pubs = [
                (transpiled_map[(label, int(t) * m + j)], None, int(cnts[t]))
                for t in active
                for j in range(m)
            ]
            results[label] = run_pubs_independent(pubs, trial_streams[trial][1 + f])
        est = [float(v) for v in reconstruct_expectation_values(results, sampled_coeffs, problem.subobservables)]
        estimates.append(est)

    arr = np.asarray(estimates)
    errs = arr - ref
    rmse = np.sqrt(np.mean(errs ** 2, axis=0))
    bias = np.mean(errs, axis=0)
    theo_1shot_rmse = np.sqrt((gamma ** 2 - ref ** 2) / N_MC)
    sec = time.perf_counter() - t0
    print(
        f"  {label_name:24s}: terms={n_terms:4d} active_avg={np.mean(mean_active_terms):5.1f} "
        f"Gamma={gamma**2:7.3f} shots={total_frag_shots} rmse={[round(x, 4) for x in rmse]} ({sec:.1f}s)",
        flush=True,
    )
    return {
        "label": label_name,
        "stream_key": list(stream_key),
        "partition": list(partition),
        "n_terms": n_terms,
        "mean_active_terms_per_trial": float(np.mean(mean_active_terms)),
        "frags_per_term": frags_per_term,
        "n_mc_draws": N_MC,
        "total_frag_shots": total_frag_shots,
        "gamma": gamma,
        "Gamma": gamma ** 2,
        "reference": ref.tolist(),
        "rmse": rmse.tolist(),
        "bias": bias.tolist(),
        "theo_single_shot_rmse": theo_1shot_rmse.tolist(),
        "estimates": estimates,
        "seconds": sec,
    }


def paired_bootstrap_ratios(num_rec: dict, den_rec: dict, seed: int = 2026) -> dict:
    rng = np.random.default_rng(seed)
    out = {}
    for j, oname in enumerate(("ZZZZ", "XIII")):
        en = np.asarray(num_rec["estimates"])[:, j] - num_rec["reference"][j]
        ed = np.asarray(den_rec["estimates"])[:, j] - den_rec["reference"][j]
        idx = rng.integers(0, N_TRIALS, (10000, N_TRIALS))
        ratios = np.sqrt(np.mean(en[idx] ** 2, axis=1) / np.mean(ed[idx] ** 2, axis=1))
        lo, hi = np.quantile(ratios, [0.025, 0.975])
        out[oname] = {
            "ratio": float(num_rec["rmse"][j] / den_rec["rmse"][j]),
            "ci95": [float(lo), float(hi)],
            "sqrt_gamma_ratio": float(math.sqrt(num_rec["Gamma"] / den_rec["Gamma"])),
        }
    return out


def main() -> None:
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)

    print("1) Monte Carlo QPD control on introductory 4-qubit witness...", flush=True)
    intro_records = {}
    for rep in ("native", "expanded"):
        qc = QuantumCircuit(4)
        qc.h(range(4)); qc.ry(0.37, 0); qc.ry(0.61, 2)
        if rep == "native":
            qc.rzz(np.pi / 16, 0, 1)
        else:
            qc.cx(0, 1); qc.rz(np.pi / 16, 1); qc.cx(0, 1)
        qc.cx(1, 2); qc.rzz(np.pi / 16, 2, 3)
        for pi, part in enumerate(((0, 1, 1, 0), (0, 0, 1, 1))):
            intro_records[f"{rep}_P{pi}"] = run_mc_case(qc, part, f"intro_{rep}_P{pi}", (1, len(intro_records)))

    intro_ratios = {
        "native_P0_over_P1": paired_bootstrap_ratios(intro_records["native_P0"], intro_records["native_P1"]),
        "native_P1_over_P0": paired_bootstrap_ratios(intro_records["native_P1"], intro_records["native_P0"]),
        "expanded_P0_over_P1": paired_bootstrap_ratios(intro_records["expanded_P0"], intro_records["expanded_P1"]),
    }

    print("2) Monte Carlo QPD validation on executable CCP(pi/4) witness...", flush=True)
    ccp_records = {}
    for rep, (a, b, c) in [("rep_A", (0, 1, 2)), ("rep_B", (1, 2, 0))]:
        qc = QuantumCircuit(4)
        qc.h(range(4)); qc.ry(0.37, 0); qc.ry(0.61, 2)
        qc.cp(np.pi / 8, b, c)
        qc.cx(a, b)
        qc.cp(-np.pi / 8, b, c)
        qc.cx(a, b)
        qc.cp(np.pi / 8, a, c)
        qc.rzz(np.pi / 16, 2, 3)
        for pname, part in [("P_A_star", (0, 0, 1, 1)), ("P_B_star", (0, 1, 1, 0))]:
            ccp_records[f"{rep}_{pname}"] = run_mc_case(qc, part, f"ccp_{rep}_{pname}", (2, len(ccp_records)))

    ccp_ratios = {
        "rep_A_transfer_PB_over_PA": paired_bootstrap_ratios(ccp_records["rep_A_P_B_star"], ccp_records["rep_A_P_A_star"]),
        "rep_B_transfer_PA_over_PB": paired_bootstrap_ratios(ccp_records["rep_B_P_A_star"], ccp_records["rep_B_P_B_star"]),
    }

    payload = {
        "protocol": "Standard unbiased QPD Monte Carlo importance sampling (multinomial draws proportional to |a_t|/gamma, zero shots on unsampled terms, exact Qiskit reconstruct_expectation_values on sampled subset); 100 trials; independent SeedSequence stream per case, trial, and fragment job (entropy 20261222); N_MC=1365 (4095 total fragment shots/trial); bootstrap 10000 resamples seed 2026.",
        "intro_4q": {"records": intro_records, "ratios": intro_ratios},
        "ccp_pi4_4q": {"records": ccp_records, "ratios": ccp_ratios},
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    print("Wrote", OUT_PATH, flush=True)
    print("Intro ratios:", json.dumps(intro_ratios, indent=2), flush=True)
    print("CCP ratios:", json.dumps(ccp_ratios, indent=2), flush=True)


if __name__ == "__main__":
    main()
