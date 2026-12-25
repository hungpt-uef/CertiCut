"""Check the numbers in the paper against the stored results.

Two checks:

1. Tables.  ``--reference DIR`` compares every number in ``paper/tables/*.tex`` of this
   checkout with the same file under ``DIR/paper/tables`` (for example a clean clone after
   ``reproduce_all.py``).  Without ``--reference`` the tables are regenerated into a temporary
   copy of the repository and compared with the committed ones.
2. Text.  Numbers quoted in the prose of ``certicut.tex`` (and the
   hand-typed Table II) are recomputed from the JSON files under ``results/`` and must appear
   in the TeX exactly as printed.

Exit code 1 on any mismatch.

    python scripts/check_paper_numbers.py
    python scripts/check_paper_numbers.py --reference /path/to/clean/clone
"""

from __future__ import annotations

import argparse
import json
import math
import re
import statistics
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from statistics import median

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from certicut.costs.chain_cut import chain_cut_gamma  # noqa: E402

NUM = re.compile(r"-?\d+(?:\{,\}\d{3})*(?:\.\d+)?")


# ---------------------------------------------------------------- tables
def numbers(tex: str) -> list[str]:
    tex = re.sub(r"(?<!\\)%.*", "", tex)
    tex = re.sub(r"\\(?:label|ref|cite|eqref)\{[^}]*\}", "", tex)
    return [m.group(0).replace("{,}", ",") for m in NUM.finditer(tex)]


def compare_tables(mine: Path, ref: Path) -> list[str]:
    bad = []
    names = sorted({p.name for p in mine.glob("*.tex")} | {p.name for p in ref.glob("*.tex")})
    for name in names:
        a, b = mine / name, ref / name
        if not a.exists() or not b.exists():
            bad.append(f"{name}: present in only one tree")
            continue
        na, nb = numbers(a.read_text(encoding="utf-8")), numbers(b.read_text(encoding="utf-8"))
        if na != nb:
            diffs = [(i, x, y) for i, (x, y) in enumerate(zip(na, nb)) if x != y][:5]
            bad.append(f"{name}: {len(na)} vs {len(nb)} numbers; first differences {diffs}")
    print(f"tables: compared {len(names)} files, {len(bad)} differ")
    return bad


def regenerate_tables() -> Path:
    tmp = Path(tempfile.mkdtemp(prefix="certicut_tables_"))
    for sub in ("certicut", "scripts", "results", "paper"):
        src = ROOT / sub
        if src.exists():
            shutil.copytree(src, tmp / sub, ignore=shutil.ignore_patterns("*.pdf", "*.aux", "*.log", "__pycache__"))
    for script in ("make_paper_tables.py", "export_benchmark_definitions.py"):
        subprocess.run([sys.executable, str(tmp / "scripts" / script)], cwd=tmp, check=True,
                       env={**__import__("os").environ, "PYTHONPATH": str(tmp)}, stdout=subprocess.DEVNULL)
    return tmp


# ---------------------------------------------------------------- prose
def load(rel: str) -> dict:
    return json.loads((ROOT / rel).read_text(encoding="utf-8"))


def thou(x: float) -> str:
    return f"{x:,.0f}".replace(",", "{,}")


def pow10(log_e: float, d: int = 1) -> str:
    return f"10^{{{log_e / math.log(10):.{d}f}}}"


def sci(x: float) -> str:
    e = int(math.floor(math.log10(x)))
    return f"{x / 10**e:.1f}\\times10^{e}"


def claims() -> list[tuple[str, str, str]]:
    """(file, label, TeX snippet that must appear)."""
    out: list[tuple[str, str, str]] = []
    M = "certicut.tex"

    # Table II (hand-typed) from the normalization-limits run
    nl = load("results/audits/normalization_limits_extended.json")
    for c in nl["multiqubit_ccp_witness"]["cases"]:
        k = c["pipelines"]["raw"]["comparison"]
        row = " & ".join(f"{k[f]:,.2f}".replace(",", "{,}") for f in ("Gamma_a", "Gamma_b", "R_a_to_b", "R_b_to_a"))
        out.append((M, f"Table II CCP/CCZ alpha={c['alpha_label']}", row))
    k = nl["algorithmic_toffoli_carry_fanout"]["pipelines"]["raw"]["comparison"]
    out.append((M, "Table II Toffoli carry-fanout",
                " & ".join(f"{k[f]:,.2f}".replace(",", "{,}") for f in ("Gamma_a", "Gamma_b", "R_a_to_b", "R_b_to_a"))))

    # RACF with wire cuts (main VI-C, VII, Appendix)
    wm: dict = {}
    for r in load("results/racf/racf_wire_mip.json")["benchmarks"]:
        wm.setdefault((r["name"].removeprefix("hardware: "), r["n"]), r)
    lc = lambda r, k: r[k]["log_cost"]  # noqa: E731
    improved = [r for r in wm.values() if lc(r, "wire") < lc(r, "gate") - 1e-6]
    multi = [r for r in wm.values() if not any(w in r["name"] for w in ("Heisenberg", "TFIM", "QAOA"))]
    proven = [r for r in multi if r["wire"]["certified"] and r["lowered_wire"]["certified"]]
    gains = [math.exp(lc(r, "lowered_wire") - lc(r, "wire")) for r in proven]
    wins = [g for g in gains if g > 1 + 1e-6]
    same = [r for r in wm.values() if r["lowered_wire"]["certified"] and r["finder"].get("minimum_reached")]
    if any(abs(math.exp(lc(r, "lowered_wire")) / r["finder"]["gamma"] - 1) > 1e-6 for r in same):
        raise AssertionError("the wire-cut MIP and Qiskit's finder disagree on a proven optimum")
    counts = {k: sum(lc(r, k) <= math.log(1e4) + 1e-9 for r in wm.values() if r["hardware_table"]) for k in ("wire", "wire_anc")}
    c2 = wm["Cuccaro adder 2b", 6]
    if (c2["wire"]["wire_cuts"], c2["wire"]["direct_cuts"]) != (1, 1) or min(gains) < 1 - 1e-6:
        raise AssertionError("unexpected wire-cut plans")
    words = {4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine", 10: "ten", 11: "eleven", 12: "twelve"}
    unproven = [sum(not r[k]["certified"] for r in wm.values()) for k in ("wire", "wire_anc")]
    out += [
        (M, "wire cuts: circuits", f"on {len(wm)} circuits with $n\\le{max(r['n'] for r in wm.values())}$"),
        (M, "wire cuts: improved", f"wire cuts improve {words[len(improved)]} of them"),
        (M, "wire cuts: Cuccaro 2b", f"lower $\\Gamma^*$ from ${sci(math.exp(lc(c2, 'gate')))}$ to $16\\times12.52\\times9^2\\approx{sci(math.exp(lc(c2, 'wire')))}$"),
        (M, "wire cuts: against compiled", f"On {len(proven)} circuits with multi-qubit gates both optima are proven, and RACF's is lower on "
            f"{len(wins)} of them, by a factor of at least ${math.floor(min(wins) * 10) / 10:.1f}$, and equal on the other {words[len(gains) - len(wins)]}"),
        (M, "wire cuts: Cuccaro 2b factor", f"adder the factor is ${math.exp(lc(c2, 'lowered_wire') - lc(c2, 'wire')):.0f}$"),
        (M, "wire cuts: executable", f"stay at {counts['wire']} of 20 without ancillas and {counts['wire_anc']} of 20 with one"),
        (M, "wire cuts: unproven", f"not proven optimal on {words[unproven[0]]} of the {len(wm)} circuits without ancillas and on {words[unproven[1]]} with one ancilla"),
        (M, "wire cuts: agreement", f"with gate and wire cuts on all {len(same)} circuits where both"),
    ]

    # Qiskit's gate + wire finder on the four-qubit orderings returns the optima of Table II, without wire cuts
    wl = load("results/audits/taxonomy_and_scaling_benchmark.json")["wire_lo_find_cuts"]
    assert all(wl[c][r]["minimum_reached"] and wl[c][r]["wire_cuts"] == 0
               for c in ("ccp_pi4", "toffoli_carry_fanout") for r in ("rep_A", "rep_B"))

    # MIP value against the cost of the rebuilt, consolidated circuit (main V-D)
    ab = load("results/racf/racf_ablation.json")
    joint = {x["name"]: x["log_cost"]["joint"] for x in ab["benchmarks"] if x["K"] == 2}
    slack = ab["consolidation_slack"]
    ratios = [r for x in slack for r in x["ratios"]]
    assert all(len(x["ratios"]) == 10 for x in slack) and min(ratios) > 1 - 1e-6
    lowest: dict[str, float] = {}
    for x in slack:
        lowest[x["name"]] = min(lowest.get(x["name"], math.inf), x["log_cost"] - math.log(max(x["ratios"])))
    # even the recomputed cost stays above the optimum with ancilla-free direct cuts, unless no multi-qubit gate is cut
    uncut = {x["name"] for x in ab["benchmarks"] if x["K"] == 2 and x["gates_cut"] == 0}
    assert len(uncut & set(lowest)) == 2 and all(lowest[n] > joint[n] + 1e-6 for n in lowest if n not in uncut)
    # a plan that keeps every gate whole attains the optimum, and merging its blocks again changes nothing
    tested = [x for x in ab["benchmarks"] if x["K"] == 2 and not x["name"].startswith("Constructed")]
    assert all(abs(x["whole_gates_recomputed"] - x["log_cost"]["joint"]) < 1e-6 for x in tested)
    top = max(slack, key=lambda x: max(x["ratios"]))
    assert top["name"] == "Grover n=6"
    out += [(M, "rebuilt plans", f"we solved the {len(lowest)} circuits of Table"),
            (M, "rebuilt plans that agree", f"agree for {sum(r < 1 + 1e-6 for r in ratios)} of the {len(ratios)} plans"),
            (M, "rebuilt plans, largest gap", f"by a factor of up to ${max(ratios):.0f}$, reached on the Grover circuit with $n=6$"),
            (M, "rebuilt plans, median gap", f"For the other {sum(r > 1 + 1e-6 for r in ratios)} the recomputed cost is lower, by a median factor "
             f"of ${statistics.median(r for r in ratios if r > 1 + 1e-6):.1f}$"),
            (M, "whole-gate plans", f"on the {len(tested)} circuits of Sect."),
            (M, "Cuccaro 2b recomputed", f"${pow10(lowest['Cuccaro adder 2b'])}$ once")]

    # Exhaustive merge check (main V-D) and the CCZ cost each adder needs (main VI-B)
    cc = load("results/racf/racf_cost_checks.json")
    assert set(cc["exhaustive"]) == set(lowest)
    assert all(x["log_cost"] is not None and x["log_cost"] >= lowest[n] - 1e-6 for n, x in cc["exhaustive"].items())
    out.append((M, "exhaustive combinations", f"(up to {max(x['combinations'] for x in cc['exhaustive'].values()):,} per circuit)".replace(",", "{,}")))
    tau = cc["tau_certificate"]
    assert tau["max_relative_gap"] < 1e-9 and any(x["kind"] == "benchmark" for x in tau["cases"])
    out.append((M, "tau certificate cases", f"and for {sum(x['kind'] == 'further' for x in tau['cases'])} further cases"))
    need = {n: x["max_ccz_overhead"] for n, x in cc["ccz_threshold"].items()}
    half, vbe = need.pop("hardware: MQT half_adder n=7"), need.pop("hardware: VBE adder 3b")
    rest = [v for v in need.values() if v < 100]
    assert len(need) == 6 and len(rest) == 4
    out += [(M, "CCZ cost needed", f"$(10^4/81)^{{1/2}}\\approx{half:.2f}$ for the half adder and $(10^4/9)^{{1/3}}\\approx{vbe:.2f}$ for the VBE"),
            (M, "CCZ cost needed, rest", f"would need an overhead of at most ${max(rest):.2f}$")]

    # Controlled phases across three fragments (main VI-C)
    family = load("results/racf/racf_fragment_family.json")
    fam, example = family["circuits"], family["infeasible_example"]["log_cost"]
    assert example["direct_only"] is None and all(x["log_cost"]["direct_only"] is not None for x in fam)
    assert all(x["mip_status"] == "optimal" for x in fam)
    rnd = [(x["K"], x["log_cost"]) for x in fam if x["seed"] is not None]
    wins = [(k, c["direct_only"] - c["joint"], c["lowered_only"] - c["joint"]) for k, c in rnd if c["direct_only"] > c["joint"] + 1e-9]
    n_win = [sum(k == q for k, _, _ in wins) for q in (3, 4, 5, 6)]
    assert all(sum(k == q for k, _ in rnd) == 20 for q in (3, 4, 5, 6)) and all(low > 1e-9 for k, _, low in wins if k >= 5)
    assert all(c["joint"] > math.log(1e4) for k, c in rnd if k >= 4)
    out += [(M, "family wins", f"RACF beats it on {sum(n_win)}, by a median factor of ${math.exp(statistics.median(w for _, w, _ in wins)):.1f}$ over these {sum(n_win)} "
             f"and at most ${math.exp(max(w for _, w, _ in wins)):.0f}$"),
            (M, "family mixed plans", f"in all {n_win[2] + n_win[3]} of its wins there"),
            (M, "family abstract", f"RACF wins on {sum(n_win)} of {len(rnd)} constructed"),
            (M, "infeasible example", f"$\\Gamma={pow10(example['joint'])}$ against ${pow10(example['lowered_only'])}$ for lowering")]

    # RACF benchmark (main Table V discussion)
    b = {x["name"]: x for x in load("results/racf/racf_phase1_benchmark.json")["benchmarks"]}
    g = lambda n, k: b[n][k]["gamma"]  # noqa: E731
    lc = lambda n, k: b[n][k]["log_cost"]  # noqa: E731
    out += [
        (M, "CCP(pi/4) compiled", f"${g('CCP(pi/4)*RZZ', 'fixed_qiskit_opt3'):.1f}$"),
        (M, "CCP(pi/4) best fixed", f"${b['CCP(pi/4)*RZZ']['fixed_rep_A']['gamma']:.2f}$"),
        (M, "carry-fanout compiled", f"${thou(g('Toffoli carry-fanout', 'fixed_qiskit_opt3'))}$ after compilation"),
        (M, "carry-fanout best fixed", f"to ${g('Toffoli carry-fanout', 'fixed_rep_A'):.0f}$ with the best fixed"),
        (M, "carry-fanout ZX 0-anc", f"${g('Toffoli carry-fanout', 'racf_ufrecht_0anc'):.2f}$ with an ancilla-free"),
        (M, "carry-fanout ZX 1-anc", f"gives ${g('Toffoli carry-fanout', 'racf_schumann_1anc'):.0f}$"),
        (M, "Grover n=4 compiled", f"${pow10(lc('Grover 1-iter (n=4)', 'fixed_qiskit_opt3'))}$ to"),
        (M, "Grover n=4 ZX 0-anc", f"${thou(g('Grover 1-iter (n=4)', 'racf_ufrecht_0anc'))}$ without ancillas"),
        (M, "Grover n=4 ZX 1-anc", f"to ${g('Grover 1-iter (n=4)', 'racf_schumann_1anc'):.0f}$ with a width-adding ancilla"),
        (M, "Cuccaro 3b find_cuts", f"${sci(g('Cuccaro adder 3b (n=8)', 'qiskit_find_cuts_wire_lo'))}$"),
        (M, "Cuccaro 3b ZX 0-anc", f"${pow10(lc('Cuccaro adder 3b (n=8)', 'racf_ufrecht_0anc'))}$"),
        (M, "Cuccaro 3b ZX 1-anc +w", f"${sci(g('Cuccaro adder 3b (n=8)', 'racf_schumann_1anc'))}$"),
        (M, "CCP(pi/4) 1-anc +w", f"and reaches ${g('CCP(pi/4)*RZZ', 'racf_schumann_1anc'):.2f}$. With the ancilla counted"),
        (M, "C3P bridge rewrite", f"overhead of ${g('C3P(pi/4) bridge (n=6)', 'racf_sw_only_0anc'):.2f}$ to ${g('C3P(pi/4) bridge (n=6)', 'racf_ufrecht_0anc'):.2f}$, "
         f"and the rewrite to ${g('C3P(pi/4) bridge (n=6)', 'racf_schumann_1anc'):.2f}$"),
        (M, "Draper 3b 1-anc", f"to ${pow10(lc('Ctrl-Draper 3b (n=7)', 'racf_schumann_1anc_counted'))}$, against ${pow10(lc('Ctrl-Draper 3b (n=7)', 'racf_ufrecht_0anc'))}$ without ancillas"),
    ]
    for n in (5, 6):
        name = f"Grover 1-iter (n={n})"
        before = lc(name, "racf_sw_only_0anc_logical_input")
        after = lc(name, "racf_sw_only_0anc")
        out.append((M, f"Grover n={n} SW logical->unified", f"${pow10(before)}$ to ${pow10(after)}$ at $n={n}$"))
    ratio = math.exp(lc("Grover 1-iter (n=6)", "racf_sw_only_0anc_logical_input")
                     - lc("Grover 1-iter (n=6)", "fixed_qiskit_opt3"))
    out.append((M, "Grover n=6 old gap", f"${ratio:.3f}$ times the overhead of ``Compiled''"))
    modes = ("racf_sw_only_0anc", "racf_ufrecht_0anc", "racf_schumann_1anc", "racf_schumann_1anc_counted")
    tmax = max(x[m]["runtime_s"] for x in b.values() for m in modes if m in x)
    out.append((M, "max SCIP time Table V", f"under ${math.ceil(tmax * 10) / 10:.1f}$~s"))

    # Hardware gate sets (main Table IV discussion)
    hw = {x["name"]: x for x in load("results/racf/racf_phase2_hardware_bases.json")["benchmarks"]}
    # longest single RACF solve over Tables IV and V (Sect. V-E)
    hw_times = [r["runtime_s"] for x in hw.values() for r in x.get("racf_native", {}).values()
                if isinstance(r, dict) and "runtime_s" in r]
    hw_times += [r["runtime_s"] for x in hw.values() for basis in x.get("bases", {}).values()
                 for k, r in basis.items() if k.startswith("racf_") and isinstance(r, dict) and "runtime_s" in r]
    tall = max(max(hw_times), tmax)
    out.append((M, "max RACF solve Tables III+IV", f"finishes in at most ${math.ceil(tall):d}$~s"))
    h8 = hw["Heisenberg ladder n=8"]["bases"]
    out.append((M, "Heisenberg n=8 RZZ", f"from ${math.exp(h8['rzz_continuous']['prim_log_cost']):.0f}$ with $R_{{ZZ}}$"))
    out.append((M, "Heisenberg n=8 sqrt-iSWAP", f"${pow10(h8['google_siswap']['prim_log_cost'])}$ with"))
    mq = [x for x in hw.values() if x["summary"]["has_multi_qubit_gates"]]
    n_mq, n_all = len(mq), len(hw)
    differ = sum(x["summary"]["cons_spread_log"] > 1e-7 for x in mq)
    reg3 = sum(x["regret_consolidated"]["regime"].startswith("III") for x in mq)
    better = sum(x["summary"]["racf_portfolio_2q_vs_best_cons_log"] < -1e-7 for x in mq)
    out += [
        (M, "mq cons. optimum differs", f"On {differ} of {n_mq} circuits the consolidated optimum"),
        (M, "mq Regime III", f"{reg3} of {n_mq} have disjoint"),
        (M, "RACF 2q strictly better", f"strictly better on {better} of {n_mq}"),
        (M, "exec consolidated", f"Consolidation reaches {sum(x['summary']['executable_consolidated'] for x in hw.values())} of {n_all}"),
        (M, "exec RACF 0-anc", f"also reaches {sum(x['summary']['executable_zero_ancilla'] for x in hw.values())} of {n_all}"),
        (M, "threshold 2e4", "at $2\\times10^4$ it reaches {} circuits against {}".format(
            *(sum(x["summary"][k] <= math.log(2e4) for x in hw.values()) for k in ("racf_zero_ancilla_log", "best_cons_log")))),
        (M, "between the thresholds", "MQT half adder to ${:,.0f}$ and the 3-bit VBE adder to ${:,.0f}$".format(
            *sorted(math.exp(v) for x in hw.values() if 1e4 < math.exp(v := x["summary"]["racf_zero_ancilla_log"]) <= 2e4)).replace(",", "{,}")),
        (M, "exec RACF 1-anc", f"RACF reaches {sum(x['summary']['executable'] for x in hw.values())} of {n_all}"),
    ]
    # Lifter recovery statistics across the 12 multi-qubit benchmarks x 4 hardware gate sets
    bases4 = ("ibm_cz", "ibm_ecr", "google_siswap", "rzz_continuous")
    ccx_only = [x for x in mq if set(x["logical_mq_gates"]) == {"ccx3"}]
    hi_arity = [x for x in mq if set(x["logical_mq_gates"]) != {"ccx3"}]
    tot_ccx = sum(x["logical_mq_gates"]["ccx3"] for x in ccx_only) * len(bases4)
    tot_lifted = sum(x["bases"][b]["racf_lifted_sw_only"]["num_lifted_gates"] for x in ccx_only for b in bases4)
    ccx_rates = [x["bases"][b]["racf_lifted_sw_only"]["num_lifted_gates"] / x["logical_mq_gates"]["ccx3"]
                 for x in ccx_only for b in bases4]
    hi_lifted = [x["bases"][b]["racf_lifted_sw_only"]["num_lifted_gates"] for x in hi_arity for b in bases4]
    out += [
        (M, "lifter ccx total", f"recovers {tot_lifted} of {tot_ccx} logical Toffoli blocks ({100 * tot_lifted / tot_ccx:.1f}\\%"),
        (M, "lifter ccx range", f"from {100 * min(ccx_rates):.0f}\\% on the 2-bit VBE adder to {100 * max(ccx_rates):.0f}\\%"),
        (M, "lifter hi-arity range", f"extracts {min(hi_lifted)}--{max(hi_lifted)} three-qubit blocks"),
    ]

    # Finite-shot study (main Fig. 4 discussion)
    fs = load("results/racf/racf_phase3_finite_shot.json")
    sm = fs["summary"]
    out.append((M, "points inside CI", f"on {sm['inside_ci']} of {sm['num_points']} points"))
    out.append((M, "median |log ratio|", f"$|\\log(\\text{{observed}}/\\text{{predicted}})|={sm['median_abs_log_ratio']:.3f}$"))
    out.append((M, "max |log ratio|", f"maximum ${sm['max_abs_log_ratio']:.2f}$"))
    for setting, label in (("ideal", "without noise"), ("noisy", "with noise")):
        r = np.array([np.mean(np.square(x[setting]["errors"])) / x[setting]["predicted_rmse"] ** 2 for x in fs["records"]])
        se = r.std(ddof=1) / np.sqrt(r.size)
        out.append((M, f"MSE ratio {setting}", f"${r.mean():.2f}\\pm{se:.2f}$ {label}"))
    comps = [c for c in fs["comparisons"] if c["sqrt_gamma_ratio"] > 1 + 1e-9]
    excl = sum(c["ratio_ci95"][0] > 1 for c in comps)
    assert excl == len(comps)
    out.append((M, "comparisons excluding 1", f"In all {excl}, the 95\\% interval"))
    out.append((M, "plan comparisons", f"which gives {len(comps)} plan comparisons"))
    cc = {(c["case"], c["observable_name"], c["setting"]): c for c in fs["comparisons"]}
    out.append((M, "CCP(pi/4) X0X3 ratio", f"${cc[('CCP(pi/4)*RZZ', 'X_0 X_{n-1}', 'ideal')]['observed_ratio']:.1f}\\times$"))
    for case, label in (("CCP(pi/4)*RZZ", "CCP(pi/4)"), ("Toffoli carry-fanout", "carry-fanout")):
        c = cc[(case, "X_0 X_{n-1}", "ideal")]
        out.append((M, f"{label} X0X3 observed/predicted", f"${c['observed_ratio']:.1f}\\times$"))
        out.append((M, f"{label} X0X3 predicted", f"(predicted ${c['predicted_ratio']:.1f}\\times$"))
    m8 = cc[("Modular CCP(pi/4) n=8", "Z^n", "ideal")]
    out.append((M, "modular Z^8 ratios", f"predicted ratio is ${m8['predicted_ratio']:.2f}$ and the observed ratio is ${m8['observed_ratio']:.2f}$"))
    out.append((M, "modular Z^8 CI", f"${m8['ratio_ci95'][0]:.2f}$--${m8['ratio_ci95'][1]:.2f}$"))

    # Ancilla-free ZX cut, finite shots
    zx = load("results/racf/racf_zx_finite_shot.json")
    zs = zx["summary"]
    zc = [c for c in zx["comparisons"] if c["other_plan"] == "racf"]
    obs_r = [c["observed_ratio"] for c in zc]
    pred_r = [c["predicted_ratio"] for c in zc]
    inside, points = {}, {}
    for decomposition in ("chain", "ufrecht"):
        cells = [r[s] for r in zx["records"] if r["decomposition"] == decomposition for s in ("ideal", "noisy")]
        points[decomposition] = len(cells)
        inside[decomposition] = sum(
            c["observed_rmse_ci95"][0] <= c["predicted_rmse"] <= c["observed_rmse_ci95"][1] for c in cells)
    if sum(inside.values()) != zs["inside_ci"]:
        raise AssertionError("per-cut inside-CI counts disagree with the summary")
    out.append((M, "chain points inside CI", f"on {inside['chain']} of {points['chain']} points for each cut"))
    out.append((M, "Ufrecht points inside CI", f"on {inside['ufrecht']} of {points['ufrecht']} points for each cut"))
    out.append((M, "ZX observed ratio range", f"has ${min(obs_r):.2f}$--${max(obs_r):.2f}\\times$ the RMSE"))
    out.append((M, "ZX predicted ratio range", f"(predicted ${min(pred_r):.2f}$--${max(pred_r):.2f}\\times$"))
    uc = [c for c in zx["comparisons"] if c["other_plan"] == "ufrecht"]
    for key, label, prefix in (("observed_ratio", "observed", "has "), ("predicted_ratio", "predicted", "(predicted ")):
        values = [c[key] for c in uc]
        out.append((M, f"Ufrecht/chain {label} range", f"{prefix}${min(values):.2f}$--${max(values):.2f}\\times$"))

    # Chain cut as dynamic circuits (main VI-D, Appendix)
    dyn = load("results/racf/chain_cut_dynamic.json")
    ds, rep = dyn["summary"], dyn["replication"]
    p_values = [r["term_means_p_value"] for r in dyn["records"]]
    inside_points = f"falls inside the interval on {ds['inside_ci']} of {ds['num_points']} points. These runs"
    out += [
        (M, "dynamic shots", f"In ${ds['total_shots'] / 1e6:.2f}$ million shots, half of them with gate noise, the prediction again {inside_points}"),
        (M, "dynamic shots, exact", f"(${ds['total_shots']:,}$ shots)".replace(",", "{,}")),
        (M, "dynamic smallest p", f"a smallest $p$-value of ${min(p_values):.3f}$ among the eight points"),
        (M, "dynamic replication", f"$p$-values of ${min(rep['p_values']):.2f}$ to ${max(rep['p_values']):.2f}$"),
    ]

    # Ablation of the joint choice (main VI-C, Appendix)
    ab = load("results/racf/racf_ablation.json")
    real = [b for b in ab["benchmarks"] if not b["name"].startswith("Constructed")]
    if any(abs(b["log_cost"]["direct_only"] - b["log_cost"]["joint"]) > 1e-9 for b in real):
        raise AssertionError("the direct-cut rule no longer matches RACF on every benchmark circuit")
    if any(abs(b["log_cost"]["two_stage_worst"] - b["log_cost"]["two_stage"]) > 1e-9 for b in real):
        raise AssertionError("the two-stage cost depends on the choice among tied optima")
    total = {k: sum(b["K"] == k for b in real) for k in (2, 3)}
    loss = {k: [b["log_cost"]["two_stage"] - b["log_cost"]["joint"] for b in real if b["K"] == k] for k in (2, 3)}
    worse = {k: [d for d in v if d > 1e-9] for k, v in loss.items()}
    both = worse[2] + worse[3]
    built = next(b for b in ab["benchmarks"] if b["name"].startswith("Constructed") and b["K"] == 3)["log_cost"]
    big = ab["larger_gates"]
    if set(big) != {"5", "6"}:
        raise AssertionError("the larger gates no longer have five or six qubits")
    out.append((M, "larger gates", f"contain {sum(v['gates'] for v in big.values())} such gates, with five or six qubits, and at every split "
                f"the lowering costs at least ${math.floor(min(v['min_overhead_ratio'] for v in big.values()))}$ times"))
    if min(v["min_ratio"] for v in ab["single_gate"].values()) <= 1:
        raise AssertionError("a two-qubit candidate is cheaper than the direct cut")
    out += [
        (M, "rule matches RACF", f"on all {total[2]} circuits for $K=2$, and on all {total[3]} with"),
        (M, "two-stage losses", f"higher on {len(worse[2])} of the {total[2]} circuits for $K=2$ and on "
            f"{len(worse[3])} of the {total[3]} for $K=3$, by a factor of ${math.exp(min(both)):.1f}$ to "
            f"$10^{{{max(both) / math.log(10):.1f}}}$"),
        (M, "constructed example", f"reaches $\\Gamma={math.exp(built['joint']):.0f}$, against "
            f"${math.exp(built['direct_only']):,.0f}$ for the rule".replace(",", "{,}").replace("{,} against", ", against")),
    ]

    # Chain cut without adaptive measurements (main V-C)
    fixed = [chain_cut_gamma(math.pi, m, n, adaptive=False) ** 2 for m, n in ((2, 1), (3, 1), (2, 2))]
    out.append((M, "fixed-measurement chain cut", f"^2={fixed[0]:.2f}$, and that of $\\mathrm{{C}}^3\\mathrm{{Z}}$ is "
                f"${fixed[1]:.2f}$ ($3{{+}}1$) and ${fixed[2]:.2f}$ ($2{{+}}2$)"))

    # Search for cheaper cuts with one round of measurements (main V-C, Appendix)
    op = load("results/racf/chain_cut_optimality.json")
    by_case = {(c["m"], c["n"], c["alpha_over_pi"]): c for c in op["cases"]}
    ccz = by_case[2, 1, 1.0]
    if ccz["found_gamma"] < ccz["chain_gamma"] - 1e-9 or op["ccz_dual_check"]["maximum"] > 1 + 1e-9:
        raise AssertionError("the search found a CCZ cut cheaper than the chain cut")
    if max(c["channel_error"] for c in op["cases"]) > 1e-12:
        raise AssertionError("a found cut does not reproduce its gate to 1e-12")
    pair = lambda *k: (by_case[k]["chain_gamma"] ** 2, by_case[k]["found_gamma"] ** 2)  # noqa: E731
    saved = [1 - (c["found_gamma"] / c["chain_gamma"]) ** 2 for k, c in by_case.items() if k != (2, 1, 1.0)]
    a, b, c = pair(3, 1, 1.0), pair(2, 2, 1.0), pair(2, 1, 0.25)
    out += [
        (M, "cheaper cuts found", f"from ${a[0]:.2f}$ to ${a[1]:.2f}$ ($3{{+}}1$) and from ${b[0]:.2f}$ to ${b[1]:.2f}$ ($2{{+}}2$), "
            f"and $\\mathrm{{CCP}}(\\pi/4)$ from ${c[0]:.2f}$ to ${c[1]:.2f}$"),
        (M, "dual starts", f"from ${op['ccz_dual_check']['starts']:,}$ random points".replace(",", "{,}")),
        (M, "range of savings", f"by ${100 * min(saved):.2f}\\%$ to ${100 * max(saved):.1f}\\%$ in $\\Gamma$"),
    ]

    # Cuts of CCZ with two and three rounds of measurements (main V-C, Appendix)
    two, three = (load(f"results/racf/ccz_{k}_round_cut.json") for k in ("multi", "three"))
    runs = [round(v, 4) for v in two["overhead_per_seed"].values()]
    both = {s: sum(1 < len({tuple(o["kept"][0]) for o in t[s]["outcomes"]}) < len(t[s]["outcomes"]) for t in two["terms"]) for s in "AB"}
    if (two["rounds"], three["rounds"]) != (2, 3):
        raise AssertionError("wrong number of rounds in the stored CCZ cuts")
    out += [
        (M, "two rounds", f"a cut of $\\mathrm{{CCZ}}$ with $\\Gamma={two['overhead']:.2f}$. It has {len(two['terms'])} terms"),
        (M, "two rounds (appendix)", f"gave $\\Gamma={two['overhead']:.2f}$ with {len(two['terms'])} terms"),
        (M, "two rounds (conclusion)", f"with a second round (${two['overhead']:.2f}$)"),
        (M, "two rounds, all runs", f"{words[runs.count(min(runs))].capitalize()} of {words[len(runs)]} runs gave"),
        (M, "two rounds, sides", f"measures in both rounds in {both['A']} terms, and the side with one qubit in {both['B']}"),
        (M, "two rounds, worst run", f"and the other ${max(runs):.2f}$"),
        (M, "three rounds", f"With three rounds the search reached ${three['overhead']:.2f}$"),
    ]

    # Gate noise and circuit counts of the CCZ cuts (main V-C, VI-D, Appendix)
    noise = load("results/racf/chain_cut_noise.json")
    chain, fixed_cut, ufrecht = (next(r for r in noise["rows"] if r["cut"] == c) for c in ("chain", "chain, all measured", "ufrecht"))
    b_chain, b_ufrecht = chain["gate_noise_worst_bias"], ufrecht["gate_noise_worst_bias"]
    crossover = (ufrecht["overhead"] - chain["overhead"]) / (b_chain**2 - b_ufrecht**2)
    if round(fixed_cut["gate_noise_worst_bias"], 3) != round(b_chain, 3):
        raise AssertionError("the fixed-measurement variant no longer has the chain cut's gate-noise bias")
    if len({round(r["asymmetric_readout_worst_bias"], 3) for r in noise["rows"]}) != 1:
        raise AssertionError("the cuts no longer share the bias for unequal readout errors")
    shots = load("results/racf/racf_zx_finite_shot.json")["records"]
    by_cut = {c: [r["noisy"] for r in shots if r["decomposition"] == c] for c in ("chain", "ufrecht")}
    spans = {c: "${:.4f}$--${:.4f}$".format(min(b), max(b)) for c, r in by_cut.items() for b in [[abs(x["predicted_bias"]) for x in r]]}
    if any(a["predicted_rmse"] >= b["predicted_rmse"] for a, b in zip(by_cut["chain"], by_cut["ufrecht"])):
        raise AssertionError("the chain cut no longer has the lower RMSE on every noisy point")
    three_side = noise["three_qubit_side"]
    out += [
        (M, "CX per shot", f"adds ${chain['cx_per_shot']:.1f}$ CX gates per shot on average, against ${ufrecht['cx_per_shot']:.1f}$"),
        (M, "operations per side", f"uses ${chain['circuits']['two_qubit_side']}$ different operations on that side instead of "
            f"${ufrecht['circuits']['two_qubit_side']}$"),
        (M, "three-qubit 2-design", f"has ${three_side['elements']:,}$ elements".replace(",", "{,}")),
        (M, "three-qubit CX count", f"each needs about ${three_side['cx_mean']:.0f}$ CX gates"),
        (M, "noisy bias on the benchmarks", f"its bias is {spans['chain']}, against {spans['ufrecht']}"),
        (M, "worst gate-noise bias", f"a bias of ${b_chain:.3f}$ for the chain cut and ${b_ufrecht:.3f}$ for the cut"),
        (M, "noise crossover", f"up to about ${round(crossover, -2):,.0f}$ samples".replace(",", "{,}")),
        (M, "unequal readout errors", f"the largest bias is ${chain['asymmetric_readout_worst_bias']:.3f}$ for all three cuts"),
    ]

    # Wire cuts with classical communication (main VI-C, VIII)
    locc = load("results/racf/racf_wire_mip_locc.json")
    if locc["wire_overhead"] != 9 or len(locc["benchmarks"]) != n_all:
        raise AssertionError("unexpected LOCC run")
    below = {k: [r for r in locc["benchmarks"] if r[k]["log_cost"] <= math.log(1e4) + 1e-9] for k in ("gate", "wire", "wire_anc", "lowered_wire")}
    new = [r["wire"] for r in below["wire"] if r not in below["gate"]]
    if sorted((r["wire_cuts"], r["direct_cuts"]) for r in new) != [(1, 1), (4, 0), (4, 0), (4, 0)]:
        raise AssertionError("unexpected LOCC plans")
    if any(sum(not r[k]["certified"] for r in locc["benchmarks"] if r not in below[k]) != 5 for k in ("wire", "wire_anc", "lowered_wire")):
        raise AssertionError("the number of unproven LOCC runs above the budget changed")
    out += [
        (M, "LOCC counts", f"Now at least {len(below['wire'])} of {n_all} are executable without ancillas and at least {len(below['wire_anc'])} of {n_all} with one"),
        (M, "LOCC counts (conclusion)", f"raise the counts to at least {len(below['wire'])} without ancillas and {len(below['wire_anc'])} with one"),
        (M, "LOCC compiled baseline", f"The compiled circuits gain as well and reach at least {len(below['lowered_wire'])} of {n_all}"),
        (M, "LOCC compiled baseline (conclusion)", f"against at least {len(below['lowered_wire'])} for the compiled circuits"),
        (M, "LOCC compiled Cuccaro 2b", "against ${:,.0f}$ for the compiled circuit".format(
            math.exp(next(r for r in locc["benchmarks"] if r["name"] == "hardware: Cuccaro adder 2b")["lowered_wire"]["log_cost"])).replace(",", "{,}")),
        (M, "LOCC Cuccaro 2b", f"$9^3\\times12.52\\approx{max(math.exp(r['log_cost']) for r in new):,.0f}$".replace(",", "{,}")),
    ]

    # Two solves per anchor bound the speedup (main VI-E)
    am = load("results/stability/amortization.json")["runs"]
    bound = {(r["n"], r["p"]): r["steps"] / (2 * r["cert"]["anchors"]) for r in am}
    if any(r["cert"]["speedup"] > bound[r["n"], r["p"]] for r in am):
        raise AssertionError("a speedup exceeds steps / (2 anchors)")
    large = [b for (n, _), b in bound.items() if n >= 24]
    out.append((M, "speedup bound", f"This bound is ${min(large):.1f}$--${max(large):.1f}$ at $n=24$ and $28$"))

    # Readout errors in the cuts of CCZ (main VII, Appendix)
    ro = load("results/racf/chain_cut_readout.json")["rows"]
    chain_bias = {r["p"]: r["worst_bias"] for r in ro if r["cut"] == "chain"}
    if any(abs(r["worst_bias"] - chain_bias[r["p"]]) > 1e-4 for r in ro):
        raise AssertionError("the cuts no longer share the same worst readout bias")
    if any(b > 7.5e-4 for r in ro for b in r["benchmark_bias"].values()):
        raise AssertionError("benchmark readout bias above 7e-4")
    out.append((M, "worst readout bias", f"it is ${chain_bias[0.001]:.4f}$, ${chain_bias[0.005]:.3f}$, "
                f"${chain_bias[0.01]:.3f}$, and ${chain_bias[0.02]:.3f}$ for the chain cut"))

    # The plan with the larger overhead and the smaller error (main VI-D)
    gen = load("results/audits/taxonomy_and_scaling_benchmark.json")["generic_state_and_noise"]
    nat, rec = gen["generic_intro_4q"]["ratios"]["native_P1_over_P0"]["ZZZZ"], gen["generic_intro_4q"]["records"]
    out.append((M, "larger overhead, smaller error",
                f"the plan with $\\Gamma={rec['native_P1']['Gamma']:.0f}$ had ${nat['ratio']:.2f}$ times the RMSE of the plan with "
                f"$\\Gamma={rec['native_P0']['Gamma']:.2f}$ (95\\% interval ${nat['ci95'][0]:.2f}$--${nat['ci95'][1]:.2f}$)"))
    rev = load("results/phase10_5_partition_reversal_witness.json")
    out.append((M, "joint cost example", f"has ${rev['pj_regret_factor']:.2f}$ times the overhead of the best joint plan"))

    # Weyl check (main II), certificate across representations (main VI-E)
    weyl = load("results/upgrade_2026/gamma_oracle_audit.json")["summary"]
    if weyl["mismatches"]:
        raise AssertionError("the Weyl check found a mismatch")
    out.append((M, "Weyl check", f"on ${weyl['blocks']:,}$ two-qubit".replace(",", "{,}")))
    sb = load("results/audits/scale_swap_qaoa_audit.json")["scale_invariant_bounds_96"]
    out.append((M, "certified pairs", f"it certifies {sb['exact_certified_scale_invariant']['either']} of the {sb['exact_tier_count']} MQT"))
    cw = load("results/audits/normalization_limits_extended.json")["commuting_witness_pass_audit"]["summary"]
    out.append((M, "commuting gates", f"for {cw['opt_level_3_then_consolidate']['disjoint_count']} of the 15 angles"))
    if cw["consolidate"]["disjoint_count"] != cw["opt_level_3_then_consolidate"]["disjoint_count"]:
        raise AssertionError("level-3 compilation changed the commuting example")
    if cw["commutative_inverse_cancellation_then_consolidate"]["disjoint_count"] or not cw["commutative_cancellation_then_consolidate"]["disjoint_count"]:
        raise AssertionError("another pass resolves the commuting example")

    # Seed check (Appendix)
    sc = load("results/racf/finite_shot_seed_check.json")
    old = load("results/racf/racf_phase3_finite_shot_seeds0-99.json")
    r0 = np.array([np.mean(np.square(x["ideal"]["errors"])) / x["ideal"]["predicted_rmse"] ** 2 for x in old["records"]])
    out.append((M, "earlier run ideal ratio", f"noise-free mean MSE ratio of ${r0.mean():.3f}$"))
    out.append((M, "earlier run inside CI", f"on {old['summary']['inside_ci']} of {old['summary']['num_points']} points"))
    cs = sc["classical_summary"]
    out.append((M, "exact sampling mean+-se", f"${cs['mean_mse_ratio']:.3f}\\pm{cs['se']:.3f}$"))
    fb = sc["aer_fresh_block"]
    out.append((M, "fresh block mean+-se", f"${fb['mean_mse_ratio']:.2f}\\pm{fb['se']:.2f}$"))

    # Amortization (main Table VIII discussion)
    runs = load("results/stability/amortization.json")["runs"]
    sp = [r["cert"]["speedup"] for r in runs]
    steps = sum(r["steps"] for r in runs)
    cert = sum(r["cert"]["certified_steps"] for r in runs)
    shares = [r["cert"]["certified_steps"] / r["steps"] for r in runs]
    (cut,) = [r for r in runs if not r["converged"]]
    out += [
        (M, "median speedup", f"median speedup is ${median(sp):.1f}\\times$"),
        (M, "speedup range", f"from ${min(sp):.1f}\\times$ to ${max(sp):.1f}\\times$"),
        (M, "total steps", f"have {steps:,} optimizer steps"),
        (M, "certified steps", f"on {cert:,} of them"),
        (M, "re-solved steps", f"other {steps - cert} steps"),
        (M, "certified range", f"at {100 * min(shares):.0f}--{100 * max(shares):.0f}\\% of the optimizer steps"),
        (M, "share without truncated run", f"${100 * (cert - cut['cert']['certified_steps']) / (steps - cut['steps']):.0f}\\%$ of the steps are certified "
                                          f"({cert - cut['cert']['certified_steps']} of {thou(steps - cut['steps'])})"),
    ]
    return out


def check_prose() -> list[str]:
    texts = {f: re.sub(r"\s+", " ", (ROOT / "paper" / f).read_text(encoding="utf-8"))
             for f in ("certicut.tex",)}
    bad = []
    cl = claims()
    for f, label, snippet in cl:
        if re.sub(r"\s+", " ", snippet) not in texts[f]:
            bad.append(f"{f}: {label}: expected '{snippet}' not found")
    print(f"text: checked {len(cl)} quoted numbers, {len(bad)} not found")
    return bad


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reference", type=Path, help="tree whose paper/tables to compare against")
    ap.add_argument("--skip-tables", action="store_true")
    a = ap.parse_args()
    bad: list[str] = []
    if not a.skip_tables:
        other = a.reference if a.reference else regenerate_tables()
        bad += compare_tables(ROOT / "paper" / "tables", other / "paper" / "tables")
        if not a.reference:
            shutil.rmtree(other, ignore_errors=True)
    bad += check_prose()
    for line in bad:
        print("  MISMATCH", line)
    print("all numbers match" if not bad else f"{len(bad)} mismatches")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
