"""RACF with wire cuts in the same MIP (``certicut.optimization.racf_wire``).

Every circuit is cut into at most four fragments of width ceil(n/2), the width of the main-text tables.
Fragments may stay empty, so the balanced two-fragment plans of those tables remain feasible. Wire cuts
cost 16 (local operations). Circuits with multi-qubit gates are solved from the logical and from the
level-3-compiled circuit, and the better plan is kept.

Variants: ``gate`` ancilla-free RACF without wire cuts (balanced, K = 2), ``wire`` ancilla-free with wire
cuts, ``wire_anc`` with one ancilla per fragment counted against the width, ``lowered_wire`` the
compiled circuit as it is (no lifting), gate and wire cuts. The last one searches the same plans as
Qiskit's cut finder and is compared with it.

Every variant first solves the balanced two-fragment problem without wire cuts. That plan is feasible for
the wire MIP, so the wire MIP only looks for strictly cheaper plans. ``certified`` means that it finished:
either its plan is optimal or no plan beats the gate-only one.

With ``--locc`` a wire cut costs 9, which needs classical communication between the fragments. Plans stored by the
default run are reused where they are cheaper, so run that one first.

Outputs: results/racf/racf_wire_mip.json, or racf_wire_mip_locc.json with ``--locc``.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

from qiskit import QuantumCircuit, transpile

ROOT = Path(__file__).resolve().parents[1]
for entry in (ROOT, ROOT / "scripts"):
    if str(entry) not in sys.path:
        sys.path.insert(0, str(entry))

from certicut.optimization.racf import solve_racf  # noqa: E402
from certicut.optimization.racf_wire import LO_WIRE_OVERHEAD, solve_racf_with_wire_cuts  # noqa: E402
from run_racf_ablation import circuits as ablation_circuits  # noqa: E402
from run_racf_benchmark import balanced_caps, lower_to_2q_opt3_consolidated, run_official_find_cuts  # noqa: E402
from run_racf_phase2_hardware_bases import benchmark_suite  # noqa: E402

OUT_JSON = ROOT / "results" / "racf" / "racf_wire_mip.json"
FRAGMENTS = 4
VARIANTS = {"wire": "ufrecht", "wire_anc": "schumann", "lowered_wire": "none"}


def circuits() -> list[tuple[str, bool, QuantumCircuit]]:
    """(name, in the hardware-gate-set table, circuit)."""
    out = [(f"hardware: {name}", True, builder()[0]) for name, _, builder in benchmark_suite(False)]
    out += [(name, False, qc) for name, qc in ablation_circuits()
            if not name.startswith(("hardware", "Constructed"))]
    return out


def solve(job: tuple[QuantumCircuit, str, str, float, float]) -> dict[str, Any]:
    circuit, variant, source, limit, wire_overhead = job
    n = circuit.num_qubits
    if source == "compiled":
        circuit = transpile(circuit, basis_gates=["rz", "sx", "x", "cx"], optimization_level=3, seed_transpiler=0,
                            qubits_initially_zero=False)
    lower, upper = balanced_caps(n, 2)
    if variant == "finder":
        return run_official_find_cuts(lower_to_2q_opt3_consolidated(circuit), max_width=upper[0], wire_lo=True)
    mode, lift = VARIANTS.get(variant, "ufrecht"), variant != "lowered_wire"
    known = solve_racf(circuit, num_fragments=2, lower_capacities=lower, upper_capacities=upper, direct_cut_mode=mode,
                       lift_lowered_3q=lift, count_ancillas_in_capacity=True, time_limit_s=limit, build_realized=False)
    if known.objective_log_cost is None:
        raise RuntimeError("the gate-only MIP found no plan within the time limit")
    known_optimal = known.certificate is not None and known.certificate.proven_optimal
    if variant == "gate":
        return {"log_cost": known.objective_log_cost, "certified": known_optimal}
    res = solve_racf_with_wire_cuts(
        circuit, num_fragments=FRAGMENTS, max_width=upper[0], direct_cut_mode=mode, lift_lowered_3q=lift,
        time_limit_s=limit, objective_limit=known.objective_log_cost - 1e-6, wire_overhead=wire_overhead,
    )
    out = {"segments": len(res.segments), "runtime_s": res.racf.runtime_s, "status": res.racf.status}
    if res.log_cost is None:
        return {"log_cost": known.objective_log_cost, "certified": res.racf.status == "infeasible", "wire_cuts": 0,
                "direct_cuts": known.num_direct_cuts, **out}
    return {"log_cost": res.log_cost, "certified": res.optimal, "wire_cuts": len(res.wire_cuts),
            "direct_cuts": res.racf.num_direct_cuts, "widths": list(res.widths), **out}


def reuse_local_plans(rows: list[dict[str, Any]], local: list[dict[str, Any]], overhead: float) -> None:
    """A stored plan for local wire cuts stays feasible when wire cuts get cheaper; keep it where it wins."""
    stored = {r["name"]: r for r in local}
    for row in rows:
        for variant in ("wire", "wire_anc", "lowered_wire"):
            plan = stored[row["name"]][variant]
            cost = plan["log_cost"] - plan.get("wire_cuts", 0) * math.log(LO_WIRE_OVERHEAD / overhead)
            if cost < row[variant]["log_cost"] - 1e-6:
                if row[variant]["certified"]:
                    raise RuntimeError(f"{row['name']}: a certified plan is worse than a feasible one")
                row[variant] = {**plan, "log_cost": cost, "certified": False, "taken_from": "local wire cuts"}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--time-limit", type=float, default=100.0)
    parser.add_argument("--output", type=Path, default=OUT_JSON)
    parser.add_argument("--only-missing", action="store_true", help="keep the stored circuits and solve the others")
    parser.add_argument("--locc", action="store_true",
                        help="wire cuts with classical communication (cost 9), hardware-table circuits, without Qiskit's finder")
    args = parser.parse_args()
    overhead, variants = LO_WIRE_OVERHEAD, ("gate", "wire", "wire_anc", "lowered_wire", "finder")
    if args.locc:
        overhead, variants = 9.0, ("gate", "wire", "wire_anc", "lowered_wire")
        if args.output == OUT_JSON:
            args.output = OUT_JSON.with_name("racf_wire_mip_locc.json")
    cases, jobs = [c for c in circuits() if c[1] or not args.locc], []
    order, kept = [name for name, _, _ in cases], []
    if args.only_missing:
        old = json.loads(args.output.read_text(encoding="utf-8"))
        if old["time_limit_s"] != args.time_limit:
            raise SystemExit(f"the stored runs used a time limit of {old['time_limit_s']} s")
        kept = [r for r in old["benchmarks"] if r["name"] in order]
        cases = [c for c in cases if c[0] not in {r["name"] for r in kept}]
    for name, _, qc in cases:
        multi = any(len(inst.qubits) > 2 for inst in qc.data)
        for variant in variants:
            sources = ("compiled",) if variant in ("lowered_wire", "finder") else (("logical", "compiled") if multi else ("logical",))
            jobs += [((name, variant, source), (qc, variant, source, args.time_limit, overhead)) for source in sources]
    rows = {name: {"name": name, "n": qc.num_qubits, "hardware_table": hw} for name, hw, qc in cases}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for (name, variant, source), res in zip([key for key, _ in jobs], pool.map(solve, [job for _, job in jobs])):
            old = rows[name].get(variant)
            if variant != "finder" and old and (res["log_cost"] is None or old["log_cost"] is not None
                                                and old["log_cost"] <= res["log_cost"] + 1e-9):
                old["certified"] = old["certified"] and res["certified"]
                continue
            if old and variant != "finder":
                res["certified"] = res["certified"] and old["certified"]
            rows[name][variant] = {**res, "input": source}
    for r in rows.values():  # every variant contains the gate-only plans, and ``wire_anc`` those of ``wire``
        for smaller, larger in (("gate", "wire"), ("wire", "wire_anc"), ("wire", "lowered_wire")):
            if larger not in variants:
                continue
            if larger == "lowered_wire":
                if r[larger]["log_cost"] < r[smaller]["log_cost"] - 1e-6 and r[smaller]["certified"]:
                    raise RuntimeError(f"{r['name']}: a certified RACF plan is worse than the compiled one")
            elif r[larger]["log_cost"] > r[smaller]["log_cost"] + 1e-6:
                if r[larger]["certified"]:
                    raise RuntimeError(f"{r['name']}: {larger} is certified but worse than {smaller}")
                r[larger] = {**r[smaller], "certified": False, "taken_from": smaller}
    if args.locc:
        reuse_local_plans(list(rows.values()), json.loads(OUT_JSON.read_text(encoding="utf-8"))["benchmarks"], overhead)
    data = {"fragments": FRAGMENTS, "wire_overhead": overhead, "time_limit_s": args.time_limit, "benchmarks": sorted([*kept, *rows.values()], key=lambda r: order.index(r["name"]))}
    args.output.write_text(json.dumps(data, indent=2), encoding="utf-8")
    for r in rows.values():
        if args.locc:
            print(r["name"], {k: (round(r[k]["log_cost"] / math.log(10), 2), r[k]["certified"], r[k].get("wire_cuts", 0)) for k in variants})
            continue

        def show(key: str) -> str:
            v = r[key]
            if v.get("log_cost") is None:
                return "none"
            return f"{v['log_cost'] / math.log(10):.2f}{'' if v['certified'] else '*'}({v.get('wire_cuts', 0)}w)"
        f = r["finder"]
        print(f"{r['name']:<42} n={r['n']:2d} " + " ".join(f"{k}={show(k)}" for k in ("gate", "wire", "wire_anc", "lowered_wire"))
              + (f" finder={math.log10(f['gamma']):.2f}{'' if f['minimum_reached'] else '*'}({f['wire_cuts']}w)" if f.get("gamma") and math.isfinite(f["gamma"]) else " finder=n/a")
              + f" t={r['wire'].get('runtime_s', 0):.0f}s", flush=True)


if __name__ == "__main__":
    main()
