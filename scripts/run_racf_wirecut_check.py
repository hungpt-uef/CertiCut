"""Does the representation gain survive when wire cuts are allowed?

RACF itself cuts gates on fixed wires.  A reviewer can ask whether its advantage over compiled
baselines disappears once wire cuts enter the search.  We do not have a joint RACF + wire-cut MIP,
so this script runs the two-stage proxy that Qiskit Addon Cutting makes possible:

  1. choose the representation with RACF (two-qubit candidates only, so the result is an ordinary
     circuit; the better of the logical-input and compiled-input solutions, as in Table IV),
  2. hand that realized circuit, after two-qubit block consolidation, to Qiskit's cut finder with
     gate AND LO wire cuts, at the same fragment width.

and compares it with the same finder on the compiled circuit (the "find_cuts" column of Table IV).
If step 2 on the RACF circuit is not worse than on the compiled circuit, the representation choice
still pays when wire cuts are available.  This is a sequential proxy, not a joint optimum, and
Qiskit's finder is a heuristic with a backjump limit, so every row records ``minimum_reached``.

Outputs: results/racf/racf_wirecut_check.json, RACF_WIRECUT_CHECK.md
"""

from __future__ import annotations

import importlib.util
import json
import math
import sys
from pathlib import Path
from typing import Any

from qiskit import transpile
from qiskit.quantum_info import Operator

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from certicut.optimization.racf import solve_racf  # noqa: E402

_spec = importlib.util.spec_from_file_location("racf_bench", ROOT / "scripts" / "run_racf_benchmark.py")
bench = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bench)

OUT_DIR = ROOT / "results" / "racf"


def realized_racf_circuit(logical, k: int, lower, upper) -> tuple[Any, dict[str, Any]]:
    """RACF with two-qubit candidates only; returns the lower-cost realized circuit of the logical
    and compiled inputs together with a description of where it came from."""
    compiled_raw = transpile(logical, basis_gates=["rz", "sx", "x", "cx"], optimization_level=3,
                             seed_transpiler=0, qubits_initially_zero=False)
    best = None
    for src, circ in (("logical", logical), ("compiled", compiled_raw)):
        res = solve_racf(circ, num_fragments=k, lower_capacities=lower, upper_capacities=upper,
                         direct_cut_mode="none", lift_lowered_3q=True, consolidate_background_2q=True,
                         time_limit_s=60.0, build_realized=True, count_ancillas_in_capacity=False)
        if res.realized_circuit is None:
            continue
        if best is None or res.objective_log_cost < best[1].objective_log_cost - 1e-9:
            best = (src, res)
    src, res = best
    equiv = None
    if logical.num_qubits <= 10:
        equiv = bool(Operator(res.realized_circuit).equiv(Operator(logical), atol=1e-7))
        assert equiv, "realized RACF circuit is not unitary-equivalent to the logical circuit"
    return res.realized_circuit, {"source": src, "racf_gate_only_gamma": res.gamma,
                                  "racf_gate_only_log_cost": res.objective_log_cost, "unitary_equivalent": equiv}


def cases() -> list[tuple[str, Any]]:
    out = []
    for bits in (2, 3):
        qc = bench.build_cuccaro_adder(bits)
        out.append((f"Cuccaro adder {bits}b (n={qc.num_qubits})", qc))
    for n in (4, 5):
        out.append((f"Grover 1 iteration (n={n})", bench.build_grover_1iter(n)))
    out.append(("Controlled Draper core (n=5)", bench.build_controlled_draper_core(2)))
    return out


def main() -> None:
    rows: list[dict[str, Any]] = []
    for name, logical in cases():
        n = logical.num_qubits
        lower, upper = bench.balanced_caps(n, 2)
        compiled = bench.lower_to_2q_opt3_consolidated(logical)
        realized, info = realized_racf_circuit(logical, 2, lower, upper)
        realized_c = bench.consolidate(realized)
        row = {
            "name": name, "n": n, "width": upper[0],
            "compiled_gate_only_mip": bench.solve_fixed_2q_mip(compiled, 2, lower, upper)["gamma"],
            "compiled_find_cuts_gate_only": bench.run_official_find_cuts(compiled, upper[0], wire_lo=False),
            "compiled_find_cuts_wire_lo": bench.run_official_find_cuts(compiled, upper[0], wire_lo=True),
            "racf_find_cuts_gate_only": bench.run_official_find_cuts(realized_c, upper[0], wire_lo=False),
            "racf_find_cuts_wire_lo": bench.run_official_find_cuts(realized_c, upper[0], wire_lo=True),
            "racf_realized": info,
        }
        rows.append(row)
        g = lambda k: row[k].get("gamma")  # noqa: E731
        print(f"{name}: compiled wire {g('compiled_find_cuts_wire_lo')}, racf wire {g('racf_find_cuts_wire_lo')}, "
              f"racf gate-only MIP {info['racf_gate_only_gamma']}", flush=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "racf_wirecut_check.json").write_text(json.dumps({"rows": rows}, indent=2), encoding="utf-8")
    L = ["# RACF representation + Qiskit gate/LO-wire cut finder (sequential proxy)", "",
         "Gamma = sampling overhead. `*` = finder did not certify its minimum within the backjump limit.", "",
         "| circuit | n | width | compiled: finder gate+wire | RACF circuit: finder gate+wire | RACF circuit: finder gate only | RACF 2q-only MIP (gate only) |",
         "|---|---|---|---|---|---|---|"]

    def f(d: dict[str, Any]) -> str:
        if "gamma" not in d:
            return "error"
        return f"{d['gamma']:.4g}" + ("" if d["minimum_reached"] else "*") + f" ({d['wire_cuts']}w/{d['gate_cuts']}g)"

    for r in rows:
        L.append(f"| {r['name']} | {r['n']} | {r['width']} | {f(r['compiled_find_cuts_wire_lo'])} | "
                 f"{f(r['racf_find_cuts_wire_lo'])} | {f(r['racf_find_cuts_gate_only'])} | "
                 f"{r['racf_realized']['racf_gate_only_gamma']:.4g} |")
    (OUT_DIR / "RACF_WIRECUT_CHECK.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("saved", OUT_DIR)


if __name__ == "__main__":
    main()
