"""RACF Phase 2 supplement: find_cuts baseline and executable-region regime statistics.

Closes two gaps of the Phase 2 benchmark against the revision plan:

1. A fourth pipeline variant: Qiskit Addon Cutting's official ``find_cuts`` (gate cuts only,
   seed 0, 10,000 backjumps, unlimited max_gamma, device width ceil(n/2)) run on both the raw
   lowered circuit and its 2q-consolidated form, for every instance and hardware basis.
   ``find_cuts`` searches width-constrained qubit assignments with any number of fragments, so
   its optimum may differ from the balanced-bipartition optimum; both are reported.
2. Regime I/II/III proportions and the R^min / R^max distribution restricted to the executable
   region, using two definitions of "executable": (a) the plain consolidated optimum
   Gamma*_cons <= 1e4, (b) the best RACF optimum Gamma*_RACF <= 1e4.

Inputs: results/racf/racf_phase2_hardware_bases.json (produced by run_racf_phase2_hardware_bases.py).
Outputs: results/racf/racf_phase2_supplement.json and RACF_PHASE2_SUPPLEMENT.md.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

OUT_DIR = ROOT / "results" / "racf"
IN_JSON = OUT_DIR / "racf_phase2_hardware_bases.json"
OUT_JSON = OUT_DIR / "racf_phase2_supplement.json"
OUT_MD = OUT_DIR / "RACF_PHASE2_SUPPLEMENT.md"
EXEC_LOG = math.log(1e4)
MAX_BACKJUMPS = 10_000


def _circuit_for(name: str):
    sys.path.insert(0, str(ROOT / "scripts"))
    from run_racf_phase2_hardware_bases import benchmark_suite

    for nm, _fam, build in benchmark_suite(quick=False):
        if nm == name:
            return build()[0]
    raise KeyError(name)


def _job(name: str, basis: str) -> dict[str, Any]:
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    from qiskit.transpiler import PassManager
    from qiskit.transpiler.passes import Collect2qBlocks, ConsolidateBlocks

    from certicut.baselines.qiskit_cut_finder import find_gate_only_cuts
    from certicut.costs.hardware_bases import lower_to_hardware_basis

    circuit = _circuit_for(name)
    n = circuit.num_qubits
    lowered = lower_to_hardware_basis(circuit, basis, optimization_level=3, seed_transpiler=0)
    consolidated = PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]).run(lowered)
    out: dict[str, Any] = {"name": name, "basis": basis, "n": n, "qmax": (n + 1) // 2}
    for variant, qc in (("raw", lowered), ("consolidated", consolidated)):
        started = time.perf_counter()
        try:
            res = find_gate_only_cuts(qc, qmax=(n + 1) // 2, seed=0, max_backjumps=MAX_BACKJUMPS)
            out[variant] = {
                "log_overhead": res.objective_log_cost,
                "num_cuts": len(res.cut_instruction_indices),
                "fragment_sizes": list(res.fragment_sizes),
                "minimum_reached": res.minimum_reached,
                "runtime_s": time.perf_counter() - started,
            }
            out[variant]["raw_result"] = res.as_dict()
        except Exception as exc:  # pragma: no cover - recorded, not fatal
            out[variant] = {"error": f"{type(exc).__name__}: {exc}", "runtime_s": time.perf_counter() - started}
    return out


def _regime_counts(entries: list[dict[str, Any]], key: str) -> dict[str, int]:
    counts = {"I": 0, "II": 0, "III": 0}
    for e in entries:
        counts[e[key]["regime"].split("_")[0]] += 1
    return counts


def _dist(entries: list[dict[str, Any]], key: str) -> dict[str, list[float]]:
    return {
        "R_min": sorted(math.exp(min(e[key]["max_log_r_min"], 700)) for e in entries),
        "R_max": sorted(math.exp(min(e[key]["max_log_r_max"], 700)) for e in entries),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--report-only", action="store_true")
    args = ap.parse_args()

    data = json.loads(IN_JSON.read_text(encoding="utf-8"))
    benches = data["benchmarks"]
    bases = list(benches[0]["bases"].keys())

    if args.report_only and OUT_JSON.exists():
        sup = json.loads(OUT_JSON.read_text(encoding="utf-8"))
        fc = sup["find_cuts"]
    else:
        fc = []
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            futs = {pool.submit(_job, b["name"], basis): (b["name"], basis) for b in benches for basis in bases}
            for fut in as_completed(futs):
                r = fut.result()
                fc.append(r)
                msg = " ".join(
                    f"{v}={r[v].get('log_overhead', float('nan')):.2f}({'min' if r[v].get('minimum_reached') else 'heur'})"
                    if "error" not in r[v] else f"{v}=ERR" for v in ("raw", "consolidated")
                )
                print(f"{r['name']:<34} {r['basis']:<7} {msg}", flush=True)

    by_key = {(r["name"], r["basis"]): r for r in fc}
    rows = []
    for b in benches:
        s = b["summary"]
        row = {
            "name": b["name"], "family": b["family"], "n": b["n"],
            "best_cons_log": s["best_cons_log"], "racf_best_log": s["racf_best_log"],
            "racf_portfolio_2q_log": s["racf_portfolio_2q_log"],
            "exec_cons": s["best_cons_log"] <= EXEC_LOG + 1e-12,
            "exec_racf": s["racf_best_log"] <= EXEC_LOG + 1e-12,
            "regime_primitive": b["regret_primitive"]["regime"],
            "regime_consolidated": b["regret_consolidated"]["regime"],
            "per_basis": {},
        }
        for basis in bases:
            r = by_key.get((b["name"], basis), {})
            bb = b["bases"][basis]
            row["per_basis"][basis] = {
                "prim_log": bb["prim_log_cost"], "cons_log": bb["cons_log_cost"],
                "fc_raw_log": r.get("raw", {}).get("log_overhead"),
                "fc_raw_min": r.get("raw", {}).get("minimum_reached"),
                "fc_cons_log": r.get("consolidated", {}).get("log_overhead"),
                "fc_cons_min": r.get("consolidated", {}).get("minimum_reached"),
            }
        rows.append(row)

    regions = {
        "all": benches,
        "executable_consolidated": [b for b in benches if b["summary"]["best_cons_log"] <= EXEC_LOG + 1e-12],
        "executable_racf_zero_ancilla": [b for b in benches if b["summary"]["executable_zero_ancilla"]],
        "executable_racf_counted": [b for b in benches if b["summary"]["executable_counted"]],
        "executable_racf": [b for b in benches if b["summary"]["racf_best_log"] <= EXEC_LOG + 1e-12],
    }
    region_stats = {
        reg: {
            "num_instances": len(es),
            "primitive": {"regimes": _regime_counts(es, "regret_primitive"), **_dist(es, "regret_primitive")},
            "consolidated": {"regimes": _regime_counts(es, "regret_consolidated"), **_dist(es, "regret_consolidated")},
        }
        for reg, es in regions.items()
    }
    sup = {"protocol": {"find_cuts": {"seed": 0, "max_backjumps": MAX_BACKJUMPS, "gate_lo": True, "wire_lo": False,
                                      "max_gamma": "inf", "qubits_per_subcircuit": "ceil(n/2)"},
                        "executable_threshold_gamma": 1e4},
           "find_cuts": fc, "rows": rows, "regions": region_stats}
    OUT_JSON.write_text(json.dumps(sup, indent=2, default=str), encoding="utf-8")
    write_report(sup, bases)
    print(f"Saved {OUT_JSON} and {OUT_MD}")


def _g(x: float | None) -> str:
    if x is None:
        return "—"
    return f"{math.exp(x):,.2f}" if x < math.log(1e5) else f"10^{x / math.log(10):.1f}"


def write_report(sup: dict[str, Any], bases: list[str]) -> None:
    L = ["# RACF Phase 2 supplement: find_cuts baseline and executable-region regimes", ""]
    L.append("Generated by `scripts/run_racf_phase2_supplement.py` from `racf_phase2_hardware_bases.json`.")
    L.append("find_cuts: gate cuts only, seed 0, 10,000 backjumps, unlimited max_gamma, width ceil(n/2). "
             "Its search space (width-constrained, any number of fragments) differs from the balanced-bipartition "
             "space of the other columns. `*` = find_cuts reported minimum_reached=False (non-converged heuristic).")
    L.append("")
    L.append("## Regime proportions (cross-basis, 4 gate sets)")
    L.append("")
    L.append("| Region | #inst | Primitive I/II/III | Consolidated I/II/III | Cons. R^min (median / max) | Cons. R^max (median / max) |")
    L.append("|---|---|---|---|---|---|")
    for reg, st in sup["regions"].items():
        p, c = st["primitive"]["regimes"], st["consolidated"]["regimes"]
        rmin, rmax = st["consolidated"]["R_min"], st["consolidated"]["R_max"]
        med = lambda v: f"{v[len(v) // 2]:,.3g}" if v else "—"  # noqa: E731
        mx = lambda v: f"{v[-1]:,.3g}" if v else "—"  # noqa: E731
        L.append(f"| {reg} | {st['num_instances']} | {p['I']}/{p['II']}/{p['III']} | {c['I']}/{c['II']}/{c['III']} | "
                 f"{med(rmin)} / {mx(rmin)} | {med(rmax)} / {mx(rmax)} |")
    L.append("")
    L.append("## Four pipeline variants per instance (best over the 4 gate sets; Γ)")
    L.append("")
    L.append("| Benchmark | n | raw (balanced opt) | consolidated (balanced opt) | RACF 2q portfolio | find_cuts raw | find_cuts consolidated | exec (cons / RACF) |")
    L.append("|---|---|---|---|---|---|---|---|")
    for r in sup["rows"]:
        pb = r["per_basis"]
        best = lambda k: min((v[k] for v in pb.values() if v[k] is not None), default=None)  # noqa: E731

        def fc_best(k, km):
            cands = [(v[k], v[km]) for v in pb.values() if v[k] is not None]
            if not cands:
                return "—"
            val, conv = min(cands)
            return _g(val) + ("" if conv else "*")

        L.append(f"| {r['name']} | {r['n']} | {_g(best('prim_log'))} | {_g(best('cons_log'))} | {_g(r['racf_portfolio_2q_log'])} | "
                 f"{fc_best('fc_raw_log', 'fc_raw_min')} | {fc_best('fc_cons_log', 'fc_cons_min')} | "
                 f"{'✓' if r['exec_cons'] else '—'} / {'✓' if r['exec_racf'] else '—'} |")
    L.append("")
    L.append("## find_cuts per gate set (consolidated input)")
    L.append("")
    L.append("| Benchmark | " + " | ".join(bases) + " | spread (log) |")
    L.append("|---|" + "---|" * (len(bases) + 1))
    for r in sup["rows"]:
        vals = [r["per_basis"][b]["fc_cons_log"] for b in bases]
        cells = [(_g(v) + ("" if r["per_basis"][b]["fc_cons_min"] else "*")) if v is not None else "ERR" for v, b in zip(vals, bases)]
        ok = [v for v in vals if v is not None]
        spread = f"{max(ok) - min(ok):.3f}" if ok else "—"
        L.append(f"| {r['name']} | " + " | ".join(cells) + f" | {spread} |")
    OUT_MD.write_text("\n".join(L) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
