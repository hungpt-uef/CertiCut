"""Generate the LaTeX tables of the main text from the RACF result JSON files.

Outputs (paper/tables/):
  tab_hardware_bases.tex  - Table: primitive vs consolidated optimum across four gate sets, and RACF
  tab_racf_multiqubit.tex - Table: RACF against fixed representations, find_cuts, and prior decompositions
  tab_amortization.tex    - Table: stability-certificate amortization summary (if results exist)
"""

from __future__ import annotations

import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RACF = ROOT / "results" / "racf"
OUT = ROOT / "paper" / "tables"

BASES = ("ibm_cz", "ibm_ecr", "google_siswap", "rzz_continuous")
REGIME = {"I_strict_equivalence": "I", "II_degeneracy_inflation": "II", "III_disjoint_optima": "III"}


def fmt_gamma(g: float | None, log_cost: float | None = None, *, exp_decimals: int = 1) -> str:
    if g is None and log_cost is None:
        return "--"
    lg10 = (log_cost / math.log(10)) if log_cost is not None else math.log10(g)
    if lg10 < 4.0:
        val = 10**lg10
        return f"{val:,.2f}".replace(",", "{,}")
    return f"$10^{{{lg10:.{exp_decimals}f}}}$"


def _row_exp_decimals(lg10_vals: list[float | None]) -> list[int]:
    """Use 2 exponent decimals on entries >= 10^4 that collide at 1 decimal with a distinct entry in the same row."""
    decs = [1] * len(lg10_vals)
    for i, a in enumerate(lg10_vals):
        if a is None or a < 4.0:
            continue
        for j, b in enumerate(lg10_vals):
            if i != j and b is not None and b >= 4.0 and abs(a - b) > 1e-4 and f"{a:.1f}" == f"{b:.1f}":
                decs[i] = 2
                break
    return decs


def short_name(name: str) -> str:
    rep = {
        "Heisenberg ladder": "Heisenberg ladder",
        "TFIM grid": "TFIM grid",
        "MQT vbe_ripple_carry_adder": "MQT VBE ripple adder",
        "MQT hrs_cumulative_multiplier": "MQT HRS multiplier",
        "MQT full_adder": "MQT full adder",
        "MQT half_adder": "MQT half adder",
        "MQT qwalk": "MQT quantum walk",
        "MQT grover": "MQT Grover",
    }
    for k, v in rep.items():
        if name.startswith(k):
            name = name.replace(k, v, 1)
    import re

    name = re.sub(r"\s*n=\d+", "", name)
    name = re.sub(r"(\d)b$", r"\1 bits", name)
    return name.replace("p=", "$p{=}$")


def hardware_bases_table() -> str:
    d = json.loads((RACF / "racf_phase2_hardware_bases.json").read_text(encoding="utf-8"))
    rows = []
    for b in d["benchmarks"]:
        prim = [fmt_gamma(None, b["bases"][x]["prim_log_cost"]) for x in BASES]
        cons_logs = [b["bases"][x]["cons_log_cost"] for x in BASES]
        same = max(cons_logs) - min(cons_logs) < 1e-7
        cons = fmt_gamma(None, min(cons_logs)) + ("" if same else "--" + fmt_gamma(None, max(cons_logs)))
        s = b["summary"]
        racf2q = fmt_gamma(None, s["racf_portfolio_2q_log"])
        zx0 = b["racf_native"]["ufrecht_0anc"]["log_cost"]
        best0 = min(s["racf_portfolio_2q_log"], zx0)
        cnt = min(best0, s["racf_counted_log"])
        wid = min(best0, b["racf_native"]["schumann_1anc"]["log_cost"])
        if s["executable_zero_ancilla"]:
            ex = "0"
        elif s["executable_counted"]:
            ex = "1"
        elif s["executable"]:
            ex = "1+w"
        else:
            ex = "no"
        rows.append(
            f"{short_name(b['name'])} & {b['n']} & " + " & ".join(prim)
            + f" & {cons} & {REGIME[b['regret_primitive']['regime']]}/{REGIME[b['regret_consolidated']['regime']]}"
            + f" & {racf2q} & {fmt_gamma(None, best0)} & {fmt_gamma(None, cnt)} & {fmt_gamma(None, wid)}"
            + f" & {ex}\\\\"
        )
        if b["name"].startswith("Weighted QAOA n=12 p=3"):
            rows.append("\\midrule")
    body = "\n".join(rows)
    return rf"""\begin{{table*}}[t]
\caption{{Primitive and consolidated optima across four hardware gate sets, and RACF (balanced $K=2$, exact). Values above $10^4$ are written as $10^x$. Columns are defined in Sect.~\ref{{sec:exp-bases}}.}}\label{{tab:hardware-bases}}
\centering
{{\scriptsize\setlength{{\tabcolsep}}{{2.6pt}}%
\begin{{tabular}}{{@{{}}lrrrrrrcrrrrc@{{}}}}
\toprule
 & & \multicolumn{{4}}{{c}}{{$\Gamma^*$ primitive}} & $\Gamma^*$ consol. & Regime & \multicolumn{{4}}{{c}}{{$\Gamma^*$ RACF}} & \\
\cmidrule(lr){{3-6}}\cmidrule(lr){{9-12}}
Benchmark & $n$ & CZ & ECR & $\sqrt{{\mathrm{{iSWAP}}}}$ & RZZ & (4 gate sets) & prim./cons. & 2q QPD & + direct, 0 anc. & + 1 anc., cap. & + 1 anc., +w & Exec.\\
\midrule
{body}
\bottomrule
\end{{tabular}}}}
\end{{table*}}
"""


def _racf_row_cells(b: dict) -> list[str]:
    """Formatted cells [compiled, find_cuts, best_sw, sw, +zx0, +1anc_cap, +1anc_w, tamura] with row disambiguation."""
    comp_lg = b["fixed_qiskit_opt3"]["log_cost"] / math.log(10)
    fc = b.get("qiskit_find_cuts_wire_lo") or {}
    fc_lg = math.log10(fc["gamma"]) if fc.get("gamma") else None
    bf_v = b.get("best_fixed_sw_log_cost")
    bf_lg = (bf_v / math.log(10)) if bf_v is not None else None
    sw = b["racf_sw_only_0anc"]["log_cost"]
    z0 = min(sw, b["racf_ufrecht_0anc"]["log_cost"])
    z1c = min(z0, b["racf_schumann_1anc_counted"]["log_cost"])
    z1w = min(z0, b["racf_schumann_1anc"]["log_cost"])
    tam = b.get("tamura_2026_on_fixed_opt3_cut") or {}
    tam_lg = math.log10(tam["dec2A_2clean_anc_gamma"]) if tam.get("dec2A_2clean_anc_gamma") else None

    lgs = [comp_lg, fc_lg, bf_lg, sw / math.log(10), z0 / math.log(10), z1c / math.log(10), z1w / math.log(10), tam_lg]
    decs = _row_exp_decimals(lgs)
    fc_s = fmt_gamma(fc.get("gamma"), exp_decimals=decs[1]) if fc.get("gamma") else "--"
    if fc and fc.get("minimum_reached") is False:
        fc_s += r"\textsuperscript{$\dagger$}"
    return [
        fmt_gamma(None, b["fixed_qiskit_opt3"]["log_cost"], exp_decimals=decs[0]),
        fc_s,
        fmt_gamma(None, bf_v, exp_decimals=decs[2]) if bf_v is not None else "--",
        fmt_gamma(None, sw, exp_decimals=decs[3]),
        fmt_gamma(None, z0, exp_decimals=decs[4]),
        fmt_gamma(None, z1c, exp_decimals=decs[5]),
        fmt_gamma(None, z1w, exp_decimals=decs[6]),
        fmt_gamma(tam.get("dec2A_2clean_anc_gamma"), exp_decimals=decs[7]) if tam.get("dec2A_2clean_anc_gamma") else "--",
    ]


def racf_table() -> str:
    d = json.loads((RACF / "racf_phase1_benchmark.json").read_text(encoding="utf-8"))
    labels = {
        "CCP(pi/4)*RZZ": r"$\mathrm{CCP}(\pi/4)\cdot R_{ZZ}$",
        "CCZ*RZZ": r"$\mathrm{CCZ}\cdot R_{ZZ}$",
        "Toffoli carry-fanout": "Toffoli carry-fanout",
        "Modular CCP(pi/4) n=24": r"Modular $\mathrm{CCP}(\pi/4)$",
        "Modular Toffoli n=24": "Modular Toffoli",
        "C3P(pi/4) bridge (n=6)": r"$\mathrm{C}^3\mathrm{P}(\pi/4)$ bridge",
        "C3X bridge (n=6)": r"$\mathrm{C}^3\mathrm{X}$ bridge",
        "C3X bridge (n=8)": r"$\mathrm{C}^3\mathrm{X}$ bridge",
        "Cuccaro adder 3b (n=8)": "Cuccaro adder, 3 bits",
        "Ctrl-Draper 3b (n=7)": "Controlled Draper, 3 bits",
        "Grover 1-iter (n=4)": "Grover, 1 iteration",
    }
    by = {b["name"]: b for b in d["benchmarks"]}
    rows = []
    for name, label in labels.items():
        b = by[name]
        rows.append(f"{label} & {b['n']} & " + " & ".join(_racf_row_cells(b)) + "\\\\")
    body = "\n".join(rows)
    return rf"""\begin{{table*}}[t]
\caption{{RACF on circuits with multi-qubit gates (balanced $K=2$, exact SCIP optima). Values above $10^4$ are written as $10^x$; $^\dagger$ not converged; -- not run. Columns are defined in Sect.~\ref{{sec:exp-racf}}.}}\label{{tab:racf}}
\centering
{{\footnotesize\setlength{{\tabcolsep}}{{3.2pt}}%
\begin{{tabular}}{{@{{}}lrrrrrrrrr@{{}}}}
\toprule
 & & & & & \multicolumn{{4}}{{c}}{{RACF}} & \\
\cmidrule(lr){{6-9}}
Circuit & $n$ & Compiled & Qiskit & Best fixed SW & SW & + direct, 0 anc. & + 1 anc. & + 1 anc. & Tamura\\
 & & & cut finder & & & & (in capacity) & (+1 width) & (2 anc.)\\
\midrule
{body}
\bottomrule
\end{{tabular}}}}
\end{{table*}}
"""


def _fmt_any(x) -> str:
    """Format a Gamma that may be None, inf, or huge."""
    if x is None:
        return "--"
    if isinstance(x, float) and (math.isinf(x) or math.isnan(x)):
        return "$\\infty$"
    return fmt_gamma(float(x))


def _pretty_racf_name(raw: str) -> str:
    import re
    s = raw
    s = re.sub(r"\s*\(n=\d+\)", "", s)
    s = re.sub(r"\s+n=\d+", "", s)
    s = s.replace("Ctrl-Draper", "Controlled Draper")
    s = re.sub(r"(\d+)b\b", r"\1 bits", s)
    s = s.replace("1-iter", "1 iteration")
    s = s.replace("CCP(pi/4)*RZZ", r"$\mathrm{CCP}(\pi/4)\cdot R_{ZZ}$")
    s = s.replace("CCP(pi/2)*RZZ", r"$\mathrm{CCP}(\pi/2)\cdot R_{ZZ}$")
    s = s.replace("CCZ*RZZ", r"$\mathrm{CCZ}\cdot R_{ZZ}$")
    s = s.replace("CCP(pi/4)", r"$\mathrm{CCP}(\pi/4)$")
    s = s.replace("C3P(pi/4)", r"$\mathrm{C}^3\mathrm{P}(\pi/4)$")
    s = s.replace("C3X", r"$\mathrm{C}^3\mathrm{X}$")
    return s


def supp_racf_full_table() -> str:
    d = json.loads((RACF / "racf_phase1_benchmark.json").read_text(encoding="utf-8"))
    rows = []
    for b in d["benchmarks"]:
        name = _pretty_racf_name(b["name"])
        t = max(b[k].get("runtime_s") or 0.0 for k in
                ("racf_sw_only_0anc", "racf_ufrecht_0anc", "racf_schumann_1anc", "racf_schumann_1anc_counted"))
        rows.append(
            f"{name} & {b['n']} & {b.get('compiled_2q_gates', '--')} & " + " & ".join(_racf_row_cells(b)) + f" & {t:.2f}\\\\"
        )
    body = "\n".join(rows)
    return rf"""\begin{{table}}[!htbp]
\caption{{Full RACF benchmark (balanced $K=2$, exact). Columns and number formatting as in main-text Table~\mref{{tab:racf}}; ``2q'' is the number of two-qubit blocks of the compiled circuit; ``1 anc.\ cap.'' counts the ancillas against the fragment capacity and ``1 anc.\ +w'' adds it as extra width; the last column is the longest SCIP time over the four RACF modes and both inputs (logical and compiled), in seconds. $^\dagger$ Qiskit's cut finder did not converge within 10{{,}}000 backjumps.}}\label{{tab:s-racf-full}}
\centering
{{\scriptsize\setlength{{\tabcolsep}}{{2pt}}%
\begin{{tabular}}{{@{{}}lrrrrrrrrrrr@{{}}}}
\toprule
Circuit & $n$ & 2q & Compiled & Qiskit & Best SW & RACF SW & +direct 0 & 1 anc.\ cap. & 1 anc.\ +w & Tamura & $t$ (s)\\
\midrule
{body}
\bottomrule
\end{{tabular}}}}
\end{{table}}
"""


def supp_phase2_tables() -> str:
    d = json.loads((RACF / "racf_phase2_supplement.json").read_text(encoding="utf-8"))
    out = []
    # regime proportions
    reg = d.get("regions")
    if reg:
        rrows = []
        names = {"all": "All instances", "executable_consolidated": "Executable after consolidation",
                 "executable_racf_zero_ancilla": "Executable under RACF, 0 ancillas",
                 "executable_racf_counted": "Executable under RACF, ancilla within capacity",
                 "executable_racf": "Executable under RACF, ancilla as extra width"}
        for key, r in reg.items():
            p = r["primitive"]["regimes"]; c = r["consolidated"]["regimes"]
            rrows.append(
                f"{names.get(key, key)} & {r['num_instances']} & {p['I']}/{p['II']}/{p['III']} & {c['I']}/{c['II']}/{c['III']}\\\\"
            )
        out.append(rf"""\begin{{table}}[!htbp]
\caption{{Cross-gate-set regimes (I/II/III) over the 20 instances of main-text Table~\mref{{tab:hardware-bases}}, before and after consolidation, overall and restricted to executable instances ($\Gamma^*\le10^4$).}}\label{{tab:s-regimes}}
\centering
\small
\begin{{tabular}}{{@{{}}lrcc@{{}}}}
\toprule
Region & \#inst. & Primitive & Consolidated\\
\midrule
{chr(10).join(rrows)}
\bottomrule
\end{{tabular}}
\end{{table}}
""")
    fcrows = []
    for b in d["rows"]:
        vals = []
        for x in BASES:
            e = b["per_basis"][x]
            lg = e.get("fc_cons_log")
            if lg is None:
                s = "--"
            elif math.isinf(lg) or math.isnan(lg):
                s = "$\\infty$"
            else:
                s = fmt_gamma(None, lg)
            if e.get("fc_cons_min") is False:
                s += r"\textsuperscript{$\dagger$}"
            vals.append(s)
        fcrows.append(f"{short_name(b['name'])} & {b['n']} & " + " & ".join(vals) + "\\\\")
    out.append(rf"""\begin{{table}}[!htbp]
\caption{{Qiskit's built-in cut finder on the consolidated circuit for each gate set (gate cuts only, width $\lceil n/2\rceil$, fixed seed~0, 10{{,}}000 backjumps). Its search space differs from the balanced bipartitions of the main text. $^\dagger$ not converged. $\infty$: the overhead Qiskit returns exceeds the double-precision range (about $10^{{308}}$).}}\label{{tab:s-findcuts-bases}}
\centering
{{\scriptsize\setlength{{\tabcolsep}}{{3pt}}%
\begin{{tabular}}{{@{{}}lrrrrr@{{}}}}
\toprule
Benchmark & $n$ & CZ & ECR & $\sqrt{{\mathrm{{iSWAP}}}}$ & RZZ\\
\midrule
{chr(10).join(fcrows)}
\bottomrule
\end{{tabular}}}}
\end{{table}}
""")
    # Three-qubit lifter recovery statistics on the 12 multi-qubit circuits compiled to 4 gate sets
    hw = json.loads((RACF / "racf_phase2_hardware_bases.json").read_text(encoding="utf-8"))
    mq_label = {
        "ccx3": "CCX",
        "mcx4": r"C$^3$X",
        "mcx5": r"C$^4$X",
        "mcx6": r"C$^5$X",
        "mcphase5": r"C$^4$P",
        "mcphase6": r"C$^5$P",
    }
    lrows = []
    for b in hw["benchmarks"]:
        if not b["summary"]["has_multi_qubit_gates"]:
            continue
        mq = b["logical_mq_gates"]
        mq_str = ", ".join(f"{cnt} {mq_label.get(k, k)}" for k, cnt in mq.items())
        vals = [str(b["bases"][x]["racf_lifted_sw_only"]["num_lifted_gates"]) for x in BASES]
        lrows.append(f"{short_name(b['name'])} & {b['n']} & {mq_str} & " + " & ".join(vals) + "\\\\")
    out.append(rf"""\begin{{table}}[!htbp]
\caption{{Contiguous three-qubit blocks recovered by the RACF lifter after Qiskit level-3 transpilation to each hardware gate set (the 12 multi-qubit circuits of main-text Table~\mref{{tab:hardware-bases}}). Across the eight Toffoli-only circuits (224 logical CCX gates over 32 compiled circuits), the lifter recovers 154 blocks (68.8\%, from 25\% to 100\% per circuit); on the four higher-arity circuits it extracts 12--90 three-qubit blocks from synthesized multi-controlled chains.}}\label{{tab:s-lifter}}
\centering
{{\scriptsize\setlength{{\tabcolsep}}{{3pt}}%
\begin{{tabular}}{{@{{}}lrlrrrr@{{}}}}
\toprule
Benchmark & $n$ & Logical multi-qubit gates & CZ & ECR & $\sqrt{{\mathrm{{iSWAP}}}}$ & RZZ\\
\midrule
{chr(10).join(lrows)}
\bottomrule
\end{{tabular}}}}
\end{{table}}
""")
    return "\n".join(out)


def amortization_table() -> str | None:
    p = ROOT / "results" / "stability" / "amortization.json"
    if not p.exists():
        return None
    d = json.loads(p.read_text(encoding="utf-8"))
    rows = []
    for r in d["runs"]:
        c = r["cert"]; w = r["cert_raw"]
        rows.append(
            f"{r['n']} & {r['p']} & {r['steps']} & {c['certified_steps']} & {c['anchors']} & {c['speedup']:.2f} & "
            f"{w['certified_steps']} & {w['speedup']:.2f}\\\\"
        )
    body = "\n".join(rows)
    return rf"""\begin{{table}}[t]
\caption{{Amortizing the stability certificate along COBYLA trajectories of weighted QAOA on random 3-regular graphs (balanced $K=2$). ``Cert.'' counts steps certified without a solve, ``Anch.'' the steps that needed a new anchor solve. Speedup is total solver time of re-solving every step divided by the time of the certified policy, including margin solves. Every certified step was checked against a fresh MIP solve; none was wrong. COBYLA used an initial step of $0.2$ and at most 1{{,}}000 evaluations. Every run converged except $n=20$, $p=3$, which stopped at the limit (many very small late steps, hence its large speedup).}}\label{{tab:amortization}}
\centering
\footnotesize
\setlength{{\tabcolsep}}{{3.5pt}}
\begin{{tabular}}{{@{{}}rrrrrrrr@{{}}}}
\toprule
 & & & \multicolumn{{3}}{{c}}{{scale-invariant $\eta$}} & \multicolumn{{2}}{{c}}{{raw $\ell_1$}}\\
\cmidrule(lr){{4-6}}\cmidrule(lr){{7-8}}
$n$ & $p$ & Steps & Cert. & Anch. & Speedup & Cert. & Speedup\\
\midrule
{body}
\bottomrule
\end{{tabular}}
\end{{table}}
"""


def zx_shots_table() -> str | None:
    p = RACF / "racf_zx_finite_shot.json"
    if not p.exists():
        return None
    d = json.loads(p.read_text(encoding="utf-8"))
    cmp = {(c["case"], c["observable_name"], c["setting"]): c for c in d["comparisons"] if c["other_plan"] == "racf"}
    rec = {(r["case"], r["observable_name"], r["decomposition"]): r for r in d["records"]}
    cases = {"CCZ*RZZ": r"$\mathrm{CCZ}\cdot R_{ZZ}$", "Toffoli carry-fanout": "Toffoli carry-fanout"}
    obs = {"Z^n": r"$Z^{\otimes4}$", "X_0 X_{n-1}": "$X_0X_3$"}
    rows = []
    for case, obs_name, _ in (k for k in rec if k[2] == "chain"):
        for setting, label in (("ideal", "ideal"), ("noisy", "noisy")):
            cells = []
            for decomposition in ("chain", "ufrecht"):
                v = rec[(case, obs_name, decomposition)][setting]
                lo, hi = v["observed_rmse_ci95"]
                cells.append(f"{v['predicted_rmse']:.4f} & {v['observed_rmse']:.4f} $[{lo:.4f},{hi:.4f}]$")
            c = cmp[(case, obs_name, setting)]
            rows.append(
                f"{cases[case]} & {obs[obs_name]} & {label} & {' & '.join(cells)} & {c['observed_ratio']:.2f} "
                f"$[{c['ratio_ci95'][0]:.2f},{c['ratio_ci95'][1]:.2f}]$ & {c['predicted_ratio']:.2f}\\\\"
            )
    body = "\n".join(rows)
    any_case = next(iter(cmp))
    two_qubit = cmp[any_case]["other_Gamma"]
    chain = next(r["Gamma_terms"] for r in d["records"] if r["decomposition"] == "chain")
    return rf"""\begin{{table*}}[!htbp]
\caption{{Finite-shot run of the ancilla-free direct-cut plans, with $1{{,}}365$ QPD samples per trial and 200 trials. ``Ratio'' is the RMSE of the two-qubit RACF plan ($\Gamma={two_qubit:.2f}$) divided by the RMSE of the chain-cut plan; $\sqrt{{{two_qubit:.2f}/{chain:.2f}}}={math.sqrt(two_qubit / chain):.2f}$.}}\label{{tab:s-zx-shots}}
\centering{{\scriptsize\setlength{{\tabcolsep}}{{3pt}}%
\begin{{tabular}}{{@{{}}lllrrrrrr@{{}}}}
\toprule
 & & & \multicolumn{{2}}{{c}}{{Chain cut, $\Gamma={chain:.2f}$}} & \multicolumn{{2}}{{c}}{{Ufrecht cut, $\Gamma=20.25$}} & \multicolumn{{2}}{{c}}{{Ratio}}\\
\cmidrule(lr){{4-5}}\cmidrule(lr){{6-7}}\cmidrule(lr){{8-9}}
Case & Observable & Noise & Pred. & Observed [95\% CI] & Pred. & Observed [95\% CI] & Observed [95\% CI] & Pred.\\
\midrule
{body}
\bottomrule
\end{{tabular}}}}
\end{{table*}}
"""


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "tab_hardware_bases.tex").write_text(hardware_bases_table(), encoding="utf-8")
    (OUT / "tab_racf_multiqubit.tex").write_text(racf_table(), encoding="utf-8")
    (OUT / "tab_s_racf_full.tex").write_text(supp_racf_full_table(), encoding="utf-8")
    (OUT / "tab_s_phase2.tex").write_text(supp_phase2_tables(), encoding="utf-8")
    zx = zx_shots_table()
    if zx:
        (OUT / "tab_s_zx_shots.tex").write_text(zx, encoding="utf-8")
    am = amortization_table()
    if am:
        (OUT / "tab_amortization.tex").write_text(am, encoding="utf-8")
    print("tables written to", OUT)


if __name__ == "__main__":
    main()
