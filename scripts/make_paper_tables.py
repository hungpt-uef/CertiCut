"""Generate the LaTeX tables of the main text from the RACF result JSON files.

Outputs (paper/tables/):
  tab_hardware_bases.tex  - Table: primitive vs consolidated optimum across four gate sets, and RACF
  tab_racf_multiqubit.tex - Table: RACF against fixed representations, find_cuts, and prior decompositions
  tab_amortization.tex    - Table: stability-certificate amortization summary (if results exist)
  tab_ccz_cuts.tex        - Table: cuts of CCZ and the resources they need
  tab_racf_full.tex       - Appendix table: every RACF benchmark
  tab_optimality.tex      - Appendix table: chain cut against a numerical search over cuts with one round of measurements
  tab_wire.tex            - Appendix table: RACF with gate and wire cuts in one MIP
"""

from __future__ import annotations

import json
import math
import statistics
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from certicut.costs.chain_cut import chain_cut_gamma  # noqa: E402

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
\caption{{Primitive and consolidated optima across four hardware gate sets, and RACF (balanced $K=2$). RACF values are optimal for the MIP objective, the others are exact by enumeration. Values above $10^4$ are written as $10^x$. Columns are defined in Sect.~\ref{{sec:exp-bases}}.}}\label{{tab:hardware-bases}}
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
\caption{{RACF on circuits with multi-qubit gates (balanced $K=2$). RACF values are optimal for the MIP objective. Values above $10^4$ are written as $10^x$, with a second decimal where one decimal would make different entries of a row look equal; $^\dagger$ not converged; -- not run. ``Tamura'' uses the partition that is optimal for the compiled circuit, not one chosen for that method, and pays for the other gates cut there. Columns are defined in Sect.~\ref{{sec:exp-racf}}.}}\label{{tab:racf}}
\centering
{{\footnotesize\setlength{{\tabcolsep}}{{3.2pt}}%
\begin{{tabular}}{{@{{}}lrrrrrrrrr@{{}}}}
\toprule
 & & & & & \multicolumn{{4}}{{c}}{{RACF}} & \\
\cmidrule(lr){{6-9}}
Circuit & $n$ & Compiled & Qiskit & Best fixed SW & 2q QPD & + direct, 0 anc. & + 1 anc. & + 1 anc. & Tamura\\
 & & & cut finder & & & & (in capacity) & (+1 width) & (2 anc.)\\
\midrule
{body}
\bottomrule
\end{{tabular}}}}
\end{{table*}}
"""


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


def lowest_recomputed() -> dict[str, float]:
    """Per RACF circuit: lowest log-cost of a tied two-qubit-only plan after merging its blocks again."""
    out: dict[str, float] = {}
    for x in json.loads((RACF / "racf_ablation.json").read_text(encoding="utf-8"))["consolidation_slack"]:
        value = x["log_cost"] - math.log(max(x["ratios"]))
        out[x["name"]] = min(value, out.get(x["name"], math.inf))
    return out


def _ablation_name(name: str) -> str:
    """Name of a benchmark in the ablation file, e.g. 'Cuccaro adder 2b (n=6)' -> 'Cuccaro adder 2b'."""
    if name.startswith(("Cuccaro", "Ctrl-Draper")):
        return name.split(" (")[0].replace("Ctrl-Draper", "Controlled Draper")
    return name.replace(" 1-iter", "").replace("(n=", "n=").removesuffix(")") if " (n=" in name else name


def racf_full_table() -> str:
    d = json.loads((RACF / "racf_phase1_benchmark.json").read_text(encoding="utf-8"))
    rows = []
    recomputed = lowest_recomputed()
    used = set()
    for b in d["benchmarks"]:
        name = _pretty_racf_name(b["name"])
        cells = _racf_row_cells(b)
        key = _ablation_name(b["name"])
        if key in recomputed:
            used.add(key)
            if recomputed[key] < b["racf_sw_only_0anc"]["log_cost"] - 1e-6:
                cells[3] += f" ({fmt_gamma(None, recomputed[key])})"
        t = max(b[k].get("runtime_s") or 0.0 for k in
                ("racf_sw_only_0anc", "racf_ufrecht_0anc", "racf_schumann_1anc", "racf_schumann_1anc_counted"))
        rows.append(
            f"{name} & {b['n']} & {b.get('compiled_2q_gates', '--')} & " + " & ".join(cells) + f" & {t:.2f}\\\\"
        )
    assert used == set(recomputed), set(recomputed) - used
    body = "\n".join(rows)
    return rf"""\begin{{table*}}[!t]
\caption{{Full RACF benchmark (balanced $K=2$, RACF values optimal for the MIP objective). Columns and number formatting as in Table~\ref{{tab:racf}}; ``Blocks'' is the number of two-qubit blocks of the compiled circuit; in parentheses, the lowest cost of a tied two-qubit-only plan after its blocks are merged again, where this is lower (ten solver seeds, circuits with $n\le8$; Sect.~\ref{{sec:racf-mip}}); $t$ is the longest SCIP time over the four RACF modes and both inputs. $^\dagger$ Qiskit's cut finder did not converge within 10{{,}}000 backjumps.}}\label{{tab:racf-full}}
\centering
{{\scriptsize\renewcommand{{\arraystretch}}{{0.85}}\setlength{{\tabcolsep}}{{5pt}}%
\begin{{tabular}}{{@{{}}lrrrrrrrrrrr@{{}}}}
\toprule
Circuit & $n$ & Blocks & Compiled & Qiskit & Best SW & RACF 2q & +direct 0 & 1 anc.\ cap. & 1 anc.\ +w & Tamura & $t$ (s)\\
\midrule
{body}
\bottomrule
\end{{tabular}}}}
\end{{table*}}
"""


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


def thresholds_table() -> str:
    """Number of gate-set benchmarks below several overhead thresholds."""
    rows = [b["summary"] for b in json.loads((RACF / "racf_phase2_hardware_bases.json").read_text(encoding="utf-8"))["benchmarks"]]
    lines = []
    for label, limit in (("10^3", 1e3), ("10^4", 1e4), (r"2\times10^4", 2e4), ("10^5", 1e5), ("10^6", 1e6)):
        counts = [sum(s[key] <= math.log(limit) + 1e-9 for s in rows)
                  for key in ("best_cons_log", "racf_zero_ancilla_log", "racf_counted_log")]
        lines.append(f"${label}$ & {' & '.join(map(str, counts))}" + r"\\")
    body = "\n".join(lines)
    return rf"""\begin{{table}}[t]
\caption{{Number of the {len(rows)} circuits of Table~\ref{{tab:hardware-bases}} whose $\Gamma^*$ is at most the threshold, at the same fragment capacity. The rest of the paper uses $10^4$.}}\label{{tab:thresholds}}
\centering
\footnotesize
\begin{{tabular}}{{@{{}}lrrr@{{}}}}
\toprule
Threshold & Consolidation & RACF, no ancilla & RACF, 1 ancilla\\
\midrule
{body}
\bottomrule
\end{{tabular}}
\end{{table}}
"""


def fragment_family_table() -> str:
    """RACF against the two pure strategies on the circuits with controlled phases across three fragments."""
    data = json.loads((RACF / "racf_fragment_family.json").read_text(encoding="utf-8"))["circuits"]
    lines, total = [], [0, 0, 0]
    for k in (3, 4, 5, 6):
        rows = [r for r in data if r["K"] == k and r["seed"] is not None]
        costs = [r["log_cost"] for r in rows]
        gaps = [c["direct_only"] - c["joint"] for c in costs]
        wins = [g for g in gaps if g > 1e-9]
        both = sum(min(c["direct_only"], c["lowered_only"]) > c["joint"] + 1e-9 for c in costs)
        total = [t + x for t, x in zip(total, (len(rows), len(wins), both))]
        lines.append(f"{k} & {2 * k} & {rows[0]['partitions']:,} & {len(rows)} & {len(wins)} & {both} & "
                     f"{math.exp(statistics.median(wins)):.1f} & {math.exp(max(wins)):.1f}".replace(",", "{,}") + r"\\")
    body = "\n".join(lines)
    return rf"""\begin{{table}}[t]
\caption{{RACF without ancillas on circuits built from $K$ $\mathrm{{iSWAP}}$-coupled pairs and $K-2$ random $\mathrm{{CCP}}$ gates, cut into $K$ two-qubit fragments. ``Rule'' cuts every gate directly; ``both'' means cheaper than the rule and than lowering every gate. The factors are over the rule, on the circuits where RACF is cheaper.}}\label{{tab:family}}
\centering
\footnotesize
\setlength{{\tabcolsep}}{{4pt}}
\begin{{tabular}}{{@{{}}rrrrrrrr@{{}}}}
\toprule
 & & & & \multicolumn{{2}}{{c}}{{RACF cheaper than}} & \multicolumn{{2}}{{c}}{{Factor}}\\
\cmidrule(lr){{5-6}}\cmidrule(l){{7-8}}
$K$ & $n$ & Partitions & Circuits & rule & both & median & largest\\
\midrule
{body}
\midrule
\multicolumn{{3}}{{@{{}}l}}{{Total}} & {total[0]} & {total[1]} & {total[2]} & & \\
\bottomrule
\end{{tabular}}
\end{{table}}
"""


def ccz_cuts_table() -> str:
    """Known cuts of CCZ with two of its qubits on one side, by the resources they need."""
    adaptive = chain_cut_gamma(math.pi, 2, 1) ** 2
    fixed = chain_cut_gamma(math.pi, 2, 1, adaptive=False) ** 2
    two_rounds = json.loads((RACF / "ccz_multi_round_cut.json").read_text(encoding="utf-8"))["overhead"]
    return rf"""\begin{{table}}[t]
\caption{{Cuts of $\mathrm{{CCZ}}$ with two of its qubits in one fragment. ``Adaptive'' means that earlier outcomes decide which qubit is measured next. All cuts use mid-circuit measurements, and none needs classical communication between the fragments. The two searches are numerical.}}\label{{tab:ccz-cuts}}
\centering
\footnotesize
\setlength{{\tabcolsep}}{{3pt}}
\begin{{tabular}}{{@{{}}lrcll@{{}}}}
\toprule
Cut & $\Gamma$ & Ancillas & Measurements & Also needs\\
\midrule
Ufrecht et al.~\cite{{ufrecht2023}} & 20.25 & 0 & fixed & --\\
Chain, all measured & {fixed:.2f} & 0 & fixed & random unitaries\\
Chain (Prop.~\ref{{prop:chain-cut}}) & {adaptive:.2f} & 0 & adaptive & random unitaries\\
Two-round search & {two_rounds:.2f} & 0 & adaptive & random unitaries,\\
 & & & & gate between rounds\\
Wider search & 11.75 & 0 & adaptive & random unitaries,\\
 & & & & cond.\ gates, resets\\
Schumann et al.~\cite{{schumann2025zx}} & 9 & 1 & of the ancilla & ancilla reset\\
Lower bound & 9 & any & any & \\
\bottomrule
\end{{tabular}}
\end{{table}}
"""


def optimality_table() -> str:
    """Chain cut against the cheapest cut found with one round of measurements."""
    cases = json.loads((RACF / "chain_cut_optimality.json").read_text(encoding="utf-8"))["cases"]
    angles = {1.0: r"\pi", 0.9: r"0.9\pi", 0.75: r"3\pi/4", 0.5: r"\pi/2", 0.25: r"\pi/4"}
    rows = []
    for r in cases:
        arity = r["m"] + r["n"]
        if r["alpha_over_pi"] == 1.0:
            gate = r"$\mathrm{CCZ}$" if arity == 3 else r"$\mathrm{C}^3\mathrm{Z}$"
        else:
            gate = rf"$\mathrm{{CCP}}({angles[r['alpha_over_pi']]})$"
        chain, found = r["chain_gamma"] ** 2, r["found_gamma"] ** 2
        rows.append(f"{gate} & ${r['m']}{{+}}{r['n']}$ & {chain:.3f} & {found:.3f} & "
                    f"{'--' if chain - found < 1e-4 else f'{100 * (1 - found / chain):.2f}' + chr(92) + '%'}" + r"\\")
    body = "\n".join(rows)
    return rf"""\begin{{table}}[!t]
\caption{{Overhead $\Gamma$ of the chain cut and of the cheapest ancilla-free cut found with one round of measurements, the class of Proposition~\ref{{prop:ccz-optimal}}. --: none exists.}}\label{{tab:optimality}}
\centering\footnotesize
\begin{{tabular}}{{@{{}}llrrr@{{}}}}
\toprule
Gate & Split & Chain cut & Cheapest found & Saving\\
\midrule
{body}
\bottomrule
\end{{tabular}}
\end{{table}}
"""


def circuit_label(name: str) -> str:
    names = {
        "CCP(pi/4)*RZZ": r"$\mathrm{CCP}(\pi/4)\cdot R_{ZZ}$", "CCZ*RZZ": r"$\mathrm{CCZ}\cdot R_{ZZ}$",
        "CCP(pi/2)*RZZ": r"$\mathrm{CCP}(\pi/2)\cdot R_{ZZ}$", "Modular CCP(pi/4)": r"Modular $\mathrm{CCP}(\pi/4)$",
        "MQT qwalk": "MQT quantum walk", "MQT grover": "MQT Grover",
        "MQT vbe_ripple_carry_adder": "MQT VBE ripple adder", "MQT full_adder": "MQT full adder",
        "MQT half_adder": "MQT half adder", "MQT hrs_cumulative_multiplier": "MQT HRS multiplier",
        "Constructed: three iSWAP pairs + CCP(pi/4)": "Constructed",
        "C3P(pi/4) bridge": r"$\mathrm{C}^3\mathrm{P}(\pi/4)$ bridge", "C3X bridge": r"$\mathrm{C}^3\mathrm{X}$ bridge",
    }
    label, _, size = name.removeprefix("hardware: ").partition(" n=")
    if " p=" in size:
        label += f", $p={size.split(' p=')[1]}$"
    return names.get(label, re.sub(r" (\d)b$", r", \1 bits", label))


def wire_table() -> str:
    """RACF with gate and wire cuts in one MIP."""
    rows, seen = [], set()
    locc = {r["name"]: r for r in json.loads((RACF / "racf_wire_mip_locc.json").read_text(encoding="utf-8"))["benchmarks"]}
    for r in json.loads((RACF / "racf_wire_mip.json").read_text(encoding="utf-8"))["benchmarks"]:
        key = (r["name"].removeprefix("hardware: "), r["n"])
        if key in seen:  # the Cuccaro adders occur in both benchmark sets
            continue
        seen.add(key)
        cells = []
        keys = ("gate", "wire", "wire_anc", "lowered_wire")
        decimals = _row_exp_decimals([r[key]["log_cost"] / math.log(10) for key in keys])
        for key, digits in zip(keys, decimals):
            v = r[key]["log_cost"]
            text = fmt_gamma(None, v, exp_decimals=digits)
            if key == "wire" and v < r["gate"]["log_cost"] - 1e-6:
                text = f"$\\mathbf{{{text[1:-1]}}}$" if text.startswith("$") else f"\\textbf{{{text}}}"
            if r[key].get("wire_cuts"):
                text += f" ({r[key]['wire_cuts']})"
            cells.append(text + ("" if r[key]["certified"] else r"\textsuperscript{$\dagger$}"))
        if r["name"] in locc:
            for key in keys[1:]:
                v = locc[r["name"]][key]
                text = fmt_gamma(None, v["log_cost"])
                if key == "wire" and v["log_cost"] < r["gate"]["log_cost"] - 1e-6:
                    text = f"$\\mathbf{{{text[1:-1]}}}$" if text.startswith("$") else f"\\textbf{{{text}}}"
                cells.append(text + (f" ({v['wire_cuts']})" if v.get("wire_cuts") else "")
                             + ("" if v["certified"] else r"\textsuperscript{$\dagger$}"))
        else:
            cells += ["--"] * 3
        rows.append(f"{circuit_label(r['name'])} & {r['n']} & {(r['n'] + 1) // 2} & {' & '.join(cells)}" + r"\\")
    body = "\n".join(rows)
    return rf"""\begin{{table*}}[!t]
\caption{{Overhead $\Gamma^*$ when wire cuts join the search, with at most four fragments of the given width. A wire cut costs $16$ with local operations and $9$ with classical communication (--: not run). In parentheses: number of wire cuts. Bold: RACF improved by cutting wires. $^\dagger$ not proven optimal within the time limit. ``Compiled'': the same MIP on the compiled circuit, without lifting.}}\label{{tab:wire}}
\centering
{{\scriptsize\renewcommand{{\arraystretch}}{{0.82}}\setlength{{\tabcolsep}}{{4pt}}%
\begin{{tabular}}{{@{{}}lrrrrrrrrr@{{}}}}
\toprule
 & & & & \multicolumn{{3}}{{c}}{{Wire cut $\Gamma=16$}} & \multicolumn{{3}}{{c}}{{Wire cut $\Gamma=9$}}\\
\cmidrule(lr){{5-7}}\cmidrule(l){{8-10}}
Circuit & $n$ & Width & RACF, no wire cuts & RACF & RACF, 1 anc. & Compiled & RACF & RACF, 1 anc. & Compiled\\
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
    (OUT / "tab_racf_full.tex").write_text(racf_full_table(), encoding="utf-8")
    (OUT / "tab_ccz_cuts.tex").write_text(ccz_cuts_table(), encoding="utf-8")
    (OUT / "tab_thresholds.tex").write_text(thresholds_table(), encoding="utf-8")
    (OUT / "tab_fragment_family.tex").write_text(fragment_family_table(), encoding="utf-8")
    (OUT / "tab_optimality.tex").write_text(optimality_table(), encoding="utf-8")
    (OUT / "tab_wire.tex").write_text(wire_table(), encoding="utf-8")
    am = amortization_table()
    if am:
        (OUT / "tab_amortization.tex").write_text(am, encoding="utf-8")
    print("tables written to", OUT)


if __name__ == "__main__":
    main()
