"""Check the numbers in the paper against the stored results.

Two checks:

1. Tables.  ``--reference DIR`` compares every number in ``paper/tables/*.tex`` of this
   checkout with the same file under ``DIR/paper/tables`` (for example a clean clone after
   ``reproduce_all.py``).  Without ``--reference`` the tables are regenerated into a temporary
   copy of the repository and compared with the committed ones.
2. Text.  Numbers quoted in the prose of ``certicut.tex`` and ``supplementary.tex`` (and the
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
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from statistics import median

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
NUM = re.compile(r"-?\d+(?:\{,\}\d{3})*(?:\.\d+)?")


# ---------------------------------------------------------------- tables
def numbers(tex: str) -> list[str]:
    tex = re.sub(r"(?<!\\)%.*", "", tex)
    tex = re.sub(r"\\(?:label|ref|sref|mref|cite|eqref)\{[^}]*\}", "", tex)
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
    M, S = "certicut.tex", "supplementary.tex"

    # Table II (hand-typed) from the normalization-limits run
    nl = load("results/audits/normalization_limits_extended.json")
    for c in nl["multiqubit_ccp_witness"]["cases"]:
        k = c["pipelines"]["raw"]["comparison"]
        row = " & ".join(f"{k[f]:,.2f}".replace(",", "{,}") for f in ("Gamma_a", "Gamma_b", "R_a_to_b", "R_b_to_a"))
        out.append((M, f"Table II CCP/CCZ alpha={c['alpha_label']}", row))
    k = nl["algorithmic_toffoli_carry_fanout"]["pipelines"]["raw"]["comparison"]
    out.append((M, "Table II Toffoli carry-fanout",
                " & ".join(f"{k[f]:,.2f}".replace(",", "{,}") for f in ("Gamma_a", "Gamma_b", "R_a_to_b", "R_b_to_a"))))

    # RACF representation followed by Qiskit's gate + wire finder (Supp. S10, main Limitations)
    wc = {r["name"]: r for r in load("results/racf/racf_wirecut_check.json")["rows"]}
    c2, c3, dr = (wc["Cuccaro adder 2b (n=6)"], wc["Cuccaro adder 3b (n=8)"], wc["Controlled Draper core (n=5)"])
    gw = lambda r, k: r[k]["gamma"]  # noqa: E731

    def sci2(x: float) -> str:
        e = int(math.floor(math.log10(x)))
        return f"${x / 10**e:.2f}\\times10^{{{e}}}$"

    out += [
        (S, "wire proxy Cuccaro 2b racf", sci2(gw(c2, "racf_find_cuts_wire_lo"))),
        (S, "wire proxy Cuccaro 2b compiled", sci2(gw(c2, "compiled_find_cuts_wire_lo"))),
        (S, "wire proxy Draper racf", sci2(gw(dr, "racf_find_cuts_wire_lo"))),
        (S, "wire proxy Draper compiled", sci2(gw(dr, "compiled_find_cuts_wire_lo"))),
        (S, "wire proxy Cuccaro 3b both", f"{gw(c3, 'racf_find_cuts_wire_lo'):,.0f}".replace(",", "{,}")),
        (S, "wire proxy Cuccaro 2b factor", f"a factor of ${gw(c2, 'compiled_find_cuts_wire_lo') / gw(c2, 'racf_find_cuts_wire_lo'):.1f}$"),
        (S, "wire proxy Draper factor", f"a factor of ${gw(dr, 'compiled_find_cuts_wire_lo') / gw(dr, 'racf_find_cuts_wire_lo'):.1f}$"),
        (M, "wire proxy factors",
         f"by ${gw(c2, 'compiled_find_cuts_wire_lo') / gw(c2, 'racf_find_cuts_wire_lo'):.1f}\\times$ on the 2-bit Cuccaro adder and "
         f"${gw(dr, 'compiled_find_cuts_wire_lo') / gw(dr, 'racf_find_cuts_wire_lo'):.1f}\\times$ on a controlled Draper core"),
    ]
    assert gw(c3, "racf_find_cuts_wire_lo") == gw(c3, "compiled_find_cuts_wire_lo")

    # Qiskit's gate + wire finder on the four-qubit orderings (Supp. S10)
    wl = load("results/audits/taxonomy_and_scaling_benchmark.json")["wire_lo_find_cuts"]
    runs = [wl[c][r] for c in ("ccp_pi4", "toffoli_carry_fanout") for r in ("rep_A", "rep_B")]
    assert all(r["minimum_reached"] and r["wire_cuts"] == 0 for r in runs)
    fa, fb, ta, tb = (f"{r['sampling_overhead']:,.2f}".replace(",", "{,}") for r in runs)
    out.append((S, "finder on four-qubit orderings",
                f"${fa}$ and ${fb}$ for orderings $A$ and $B$ of the first circuit, and ${ta}$ and ${tb}$ for the second"))

    # MIP value against the cost of the rebuilt, consolidated circuit (main V-C)
    plans = [
        x[f"racf_sw_only_0anc_{src}_input"]
        for x in load("results/racf/racf_phase1_benchmark.json")["benchmarks"]
        for src in ("logical", "compiled")
        if x.get(f"racf_sw_only_0anc_{src}_input", {}).get("post_consolidation_log_cost") is not None
    ]
    gaps = [p["log_cost"] - p["post_consolidation_log_cost"] for p in plans]
    assert min(gaps) > -1e-6 and len(gaps) - sum(d > 1e-6 for d in gaps) == 22 and sum(d > 1e-6 for d in gaps) == 4
    out += [(M, "rebuilt plans", f"we built {len(gaps)} plans without direct cuts ({len(gaps) // 2} circuits"),
            (M, "rebuilt plans, largest gap", f"by a factor of at most ${math.exp(max(gaps)):.1f}$")]

    # RACF benchmark (main Table IV discussion)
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
    out.append((M, "Grover n=6 old gap", f"${ratio:.3f}$ times worse"))
    modes = ("racf_sw_only_0anc", "racf_ufrecht_0anc", "racf_schumann_1anc", "racf_schumann_1anc_counted")
    tmax = max(x[m]["runtime_s"] for x in b.values() for m in modes if m in x)
    out.append((M, "max SCIP time Table IV", f"under ${math.ceil(tmax * 10) / 10:.1f}$~s"))

    # Hardware gate sets (main Table III discussion)
    hw = {x["name"]: x for x in load("results/racf/racf_phase2_hardware_bases.json")["benchmarks"]}
    # longest single RACF solve over Tables III and IV (Sect. V-D)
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
    out.append((M, "plan comparisons", f"giving {len(comps)} plan comparisons"))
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
    out.append((S, "chain points inside CI (supp.)", f"on {inside['chain']} of {points['chain']} points for each cut"))
    out.append((S, "Ufrecht points inside CI (supp.)", f"on {inside['ufrecht']} of {points['ufrecht']} points for each cut"))

    # Supplementary four-qubit finite-shot tables (prose around them)
    mc = load("results/audits/monte_carlo_shots.json")["intro_4q"]
    out.append((S, "native P1 ZZZZ empirical", f"observed value is ${mc['records']['native_P1']['rmse'][0]:.4f}$ "
                f"($\\mathrm{{Ratio}}={mc['ratios']['native_P1_over_P0']['ZZZZ']['ratio']:.3f}$ natively)"))
    gen = load("results/audits/taxonomy_and_scaling_benchmark.json")["generic_state_and_noise"]
    nat = gen["generic_intro_4q"]["ratios"]["native_P1_over_P0"]
    exp = gen["generic_intro_4q"]["ratios"]["expanded_P0_over_P1"]
    lo, hi = nat["ZZZZ"]["ci95"]
    out.append((S, "generic native ZZZZ", f"ratio is ${nat['ZZZZ']['ratio']:.3f}$ $[{lo:.3f},{hi:.3f}]$"))
    out.append((S, "generic native XIII", f"native ${nat['XIII']['ratio']:.3f}\\times$ on $XIII$"))
    out.append((S, "generic expanded", f"expanded ${exp['ZZZZ']['ratio']:.3f}\\times$ and ${exp['XIII']['ratio']:.3f}\\times$"))
    wording = {"ideal": "without noise", "noisy": "with noise"}
    for key, label in (("generic_ccp_ideal", "ideal"), ("generic_ccp_depolarizing_p2q_0p01", "noisy")):
        r = [v[o]["ratio"] for v in gen[key]["ratios"].values() for o in ("ZZZZ", "XIII")]
        out.append((S, f"generic CCP {label} range", f"${min(r):.2f}\\times$--${max(r):.2f}\\times$ {wording[label]}"))

    # Seed check (main VI-D and Supplementary)
    sc = load("results/racf/finite_shot_seed_check.json")
    cs = sc["classical_summary"]
    out.append((S, "classical MSE ratio", f"${cs['mean_mse_ratio']:.3f}\\pm{cs['se']:.3f}$"))
    old = load("results/racf/racf_phase3_finite_shot_seeds0-99.json")
    r0 = np.array([np.mean(np.square(x["ideal"]["errors"])) / x["ideal"]["predicted_rmse"] ** 2 for x in old["records"]])
    out.append((S, "earlier run ideal ratio", f"noise-free mean MSE ratio of ${r0.mean():.3f}$"))
    out.append((S, "earlier run inside CI", f"on {old['summary']['inside_ci']} of {old['summary']['num_points']} points"))
    fb = sc["aer_fresh_block"]
    out.append((S, "fresh block mean+-se", f"${fb['mean_mse_ratio']:.2f}\\pm{fb['se']:.2f}$"))

    # Amortization (main Table V discussion)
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
             for f in ("certicut.tex", "supplementary.tex")}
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
