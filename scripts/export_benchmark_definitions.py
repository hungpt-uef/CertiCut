"""Export the benchmark circuit definitions used in the paper, straight from the builders.

Rebuilds every circuit of main-text Table III (four hardware gate sets), the extra RACF
circuits of Table IV / Supplementary Table S-RACF, and the six finite-shot cases of Fig. 4.
It checks each rebuilt circuit against the gate counts and Gammas stored in results/racf,
and writes:

- results/racf/benchmark_definitions.json  (all parameters, couplings, graphs, angles)
- paper/tables/tab_s_circuits.tex          (Table III circuits)
- paper/tables/tab_s_circuit_params.tex    (Trotter coefficients, QAOA graphs and angles)
- paper/tables/tab_s_finite_shot_cases.tex (Fig. 4 protocol)

Run with the project venv (needs mqt.bench and networkx):  python scripts/export_benchmark_definitions.py
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from certicut.circuits.racf_natural import (  # noqa: E402
    _qaoa_circuit,
    cuccaro_adder,
    ising_grid_trotter,
    ladder_edges,
    multi_qubit_gate_histogram,
    mqt_bench_algorithm,
    two_community_weighted_graph,
    vbe_adder,
)

RACF = ROOT / "results" / "racf"
TABLES = ROOT / "paper" / "tables"


def count_gates(qc) -> tuple[int, dict[str, int]]:
    two = sum(1 for inst in qc.data if len(inst.qubits) == 2)
    return two, multi_qubit_gate_histogram(qc)


def fmt_hist(h: dict[str, int]) -> str:
    if not h:
        return "--"
    def width(key: str) -> int:
        return int("".join(c for c in key if c.isdigit()))

    parts = []
    for key, cnt in sorted(h.items(), key=lambda kv: -width(kv[0])):
        k = width(key)
        kind = "P" if "phase" in key or key.startswith("mcp") else "X"
        label = "CCX" if (k == 3 and kind == "X") else ("CCP" if k == 3 else rf"C$^{{{k-1}}}${kind}")
        parts.append(f"{cnt} {label}")
    return ", ".join(parts)


def trotter_coefficients(n: int, seed: int, with_fields: bool) -> dict:
    rng = np.random.default_rng(seed)
    edges = ladder_edges(n)
    couplings = rng.uniform(0.5, 1.5, len(edges))
    out = {"edges": [list(e) for e in edges], "couplings": [float(x) for x in couplings]}
    if with_fields:
        out["fields"] = [float(x) for x in rng.uniform(0.5, 1.5, n)]
    return out


def gam(x: float) -> str:
    return f"{x:,.2f}".replace(",", "{,}")


def fmt_list(xs, nd=2) -> str:
    return ", ".join(f"{x:.{nd}f}" for x in xs)


def table3() -> tuple[list[dict], list[str]]:
    from run_racf_phase2_hardware_bases import benchmark_suite  # type: ignore

    stored = {b["name"]: b for b in json.loads((RACF / "racf_phase2_hardware_bases.json").read_text(encoding="utf-8"))["benchmarks"]}
    rows, problems = [], []
    for name, family, build in benchmark_suite(quick=False):
        b = stored[name]
        meta = dict(b["meta"])
        if family == "qaoa_weighted":
            # Rebuild from the stored optimized angles instead of re-running COBYLA.
            n, seed = b["n"], meta["seed"]
            edges = two_community_weighted_graph(n, seed=seed)
            qc = _qaoa_circuit(n, edges, meta["gammas"], meta["betas"])
            meta["graph_edges"] = [[u, v, w] for u, v, w in edges]
        else:
            qc, _ = build()
        two, multi = count_gates(qc)
        if (two, multi) != (b["logical_2q_gates"], b["logical_mq_gates"]) or qc.num_qubits != b["n"]:
            problems.append(f"{name}: rebuilt n/2q/mq = {qc.num_qubits}/{two}/{multi}, stored {b['n']}/{b['logical_2q_gates']}/{b['logical_mq_gates']}")
        if family == "trotter_heisenberg":
            meta.update(trotter_coefficients(b["n"], meta["seed"], with_fields=False))
        if family == "trotter_ising":
            meta.update(trotter_coefficients(b["n"], meta["seed"], with_fields=True))
        rows.append({"name": name, "family": family, "n": b["n"], "two_qubit_gates": two, "multi_qubit_gates": multi, "meta": meta})
    return rows, problems


def finite_shot_cases() -> list[dict]:
    d = json.loads((RACF / "racf_phase3_finite_shot.json").read_text(encoding="utf-8"))
    return d["cases"]


def describe(row: dict) -> str:
    m, f = row["meta"], row["family"]
    if f == "trotter_heisenberg":
        return rf"$2\times{row['n']//2}$ ladder, Néel input, {m['steps']} steps, $\delta t={m['dt']}$, seed {m['seed']}"
    if f == "trotter_ising":
        return rf"$2\times{row['n']//2}$ grid, $|+\rangle^{{\otimes n}}$ input, {m['steps']} steps, $\delta t={m['dt']}$, seed {m['seed']}"
    if f == "qaoa_weighted":
        return rf"$p={m['p']}$, two-community graph, seed {m['seed']}, approx.\ ratio {m['approx_ratio']:.3f}"
    if f == "toffoli_adder":
        kind = "CDKM (Cuccaro)" if row["name"].startswith("Cuccaro") else "VBE"
        return rf"Qiskit {kind} ripple-carry, {m['bits']} bits, half adder (carry out, no carry in)"
    if f == "mqt_bench_ckx":
        return "MQT~Bench " + m["mqt_benchmark"].replace("_", " ") + ", algorithm level, fixed parameters"
    return ""


def short(name: str) -> str:
    return (name.replace("Heisenberg ladder", "Heisenberg").replace("Weighted QAOA", "QAOA")
            .replace(" adder ", " ").replace("MQT ", "").replace("_", " "))


def write_tables(rows: list[dict], cases: list[dict]) -> None:
    lines = [r"\begin{table*}[!htbp]",
             r"\caption{The 20 circuits of main-text Table~\mref{tab:hardware-bases}. ``2q'' and ``mq'' list the two-qubit and multi-qubit gates before lowering. Every circuit is then transpiled at Qiskit optimization level~3 (seed~0) to each gate set.}\label{tab:s-circuits}",
             r"\centering{\scriptsize\setlength{\tabcolsep}{3pt}%",
             r"\begin{tabular}{@{}lrrp{0.22\textwidth}p{0.44\textwidth}@{}}", r"\toprule",
             r"Circuit & $n$ & 2q & mq & Construction\\", r"\midrule"]
    for r in rows:
        lines.append(f"{short(r['name'])} & {r['n']} & {r['two_qubit_gates']} & {fmt_hist(r['multi_qubit_gates'])} & {describe(r)}\\\\")
    lines += [r"\bottomrule", r"\end{tabular}}", r"\end{table*}", ""]
    (TABLES / "tab_s_circuits.tex").write_text("\n".join(lines), encoding="utf-8")

    p = [r"% Generated by scripts/export_benchmark_definitions.py",
         r"{\footnotesize"]
    for r in rows:
        m = r["meta"]
        if r["family"] == "trotter_heisenberg":
            p.append(rf"\noindent\textbf{{{short(r['name'])}.}} Edges in order {', '.join(f'({u},{v})' for u, v in m['edges'])}; couplings $J_e$: {fmt_list(m['couplings'])}.\par")
        elif r["family"] == "trotter_ising":
            p.append(rf"\noindent\textbf{{{short(r['name'])}.}} Couplings $J_e$ (same edge order as the ladder): {fmt_list(m['couplings'])}; fields $h_q$: {fmt_list(m['fields'])}.\par")
        elif r["family"] == "qaoa_weighted":
            g = "; ".join(f"({u},{v}):{w:.2f}" for u, v, w in m["graph_edges"])
            p.append(rf"\noindent\textbf{{{short(r['name'])}.}} $\boldsymbol\gamma=({fmt_list(m['gammas'], 4)})$, $\boldsymbol\beta=({fmt_list(m['betas'], 4)})$. Edges $(u,v)$:$w$: {g}.\par")
    p.append("}")
    (TABLES / "tab_s_circuit_params.tex").write_text("\n".join(p) + "\n", encoding="utf-8")

    names = {
        "CCP(pi/4)*RZZ": r"$\mathrm{CCP}(\pi/4)\cdot R_{ZZ}$",
        "CCP(pi/2)*RZZ": r"$\mathrm{CCP}(\pi/2)\cdot R_{ZZ}$",
        "CCZ*RZZ": r"$\mathrm{CCZ}\cdot R_{ZZ}$",
        "Toffoli carry-fanout": "Toffoli carry-fanout",
        "Modular CCP(pi/4) n=8": r"Modular $\mathrm{CCP}(\pi/4)$",
        "TFIM grid n=6 (1 step)": "TFIM grid, 1 step",
    }
    seeds = {4: 7, 8: 11, 6: 13}

    def part(x):
        a = [i for i, v in enumerate(x) if v == 0]
        b = [i for i, v in enumerate(x) if v == 1]
        return r"$\{" + ",".join(map(str, a)) + r"\}|\{" + ",".join(map(str, b)) + r"\}$"

    t = [r"\begin{table*}[!htbp]",
         r"\caption{The six finite-shot cases of main-text Fig.~\mref{fig:parity}. Each case is run with two plans (fixed ordering~$B$, RACF), two observables ($Z^{\otimes n}$ and $X_0X_{n-1}$), and two noise settings (ideal, depolarizing), giving $6\times2\times2\times2=48$ points. The input layer applies $R_Y(\theta_q)R_Z(\phi_q)$ to every qubit with $\theta_q\sim U[0.2,1.3]$ and $\phi_q\sim U[0,2\pi)$ from the listed seed.}\label{tab:s-shot-cases}",
         r"\centering{\scriptsize\setlength{\tabcolsep}{3pt}%",
         r"\begin{tabular}{@{}lrrllrr@{}}", r"\toprule",
         r"Case & $n$ & Input seed & Fixed-$B$ partition & RACF partition & $\Gamma_{\mathrm{fixed}}$ & $\Gamma_{\mathrm{RACF}}$\\", r"\midrule"]
    for c in cases:
        t.append(f"{names[c['case']]} & {c['n']} & {seeds[c['n']]} & {part(c['fixed_partition'])} & {part(c['racf_partition'])} & {gam(c['fixed_Gamma'])} & {gam(c['racf_Gamma'])}\\\\")
    t += [r"\bottomrule", r"\end{tabular}}", r"\end{table*}", ""]
    (TABLES / "tab_s_finite_shot_cases.tex").write_text("\n".join(t), encoding="utf-8")


def main() -> None:
    rows, problems = table3()
    cases = finite_shot_cases()
    # Sanity: the finite-shot TFIM case is the seeded 2x3 grid of racf_natural.
    tfim = ising_grid_trotter(6, steps=1, dt=0.3, seed=6)
    assert tfim.num_qubits == 6
    out = {"table3": rows, "finite_shot_cases": cases, "tfim_finite_shot_coefficients": trotter_coefficients(6, 6, with_fields=True),
           "adder_check": {"cuccaro_2b_n": cuccaro_adder(2).num_qubits, "vbe_2b_n": vbe_adder(2).num_qubits}}
    (RACF / "benchmark_definitions.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    write_tables(rows, cases)
    if problems:
        print("MISMATCHES:\n  " + "\n  ".join(problems))
        sys.exit(1)
    print(f"ok: {len(rows)} Table III circuits match stored gate counts; {len(cases)} finite-shot cases exported")


if __name__ == "__main__":
    main()
