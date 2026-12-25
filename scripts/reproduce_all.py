"""Regenerate every table and figure of the manuscript.

Usage (from the repository root, inside the pinned environment):

    python scripts/reproduce_all.py            # fast: tables + figures from stored JSON, tests, PDFs
    python scripts/reproduce_all.py --full     # rerun every experiment first (several hours)
    python scripts/reproduce_all.py --list     # print the table/figure -> script -> output map

The fast mode needs only the files tracked in git. The full mode overwrites the JSON files
under results/ and then runs the fast mode on the new outputs.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PY = sys.executable

# (artifact in the paper, producing command, output files)
EXPERIMENTS: list[tuple[str, list[str], list[str]]] = [
    ("Secondary: regime counts and regret rows (96 MQT Bench pairs)", ["scripts/run_benchmarks.py"],
     ["results/e12_representation_placement_regret.json"]),
    ("Secondary: Grover statevector check", ["scripts/run_grover_statevector_check.py"],
     ["results/audits/grover_deep_statevector_check.json"]),
    ("Secondary: block consolidation (53 configurations)", ["scripts/run_block_consolidation_benchmark.py"],
     ["results/upgrade_2026/block_regrouping_summary.json"]),
    ("Secondary: Weyl-cost check", ["scripts/run_weyl_cost_check.py"], []),
    ("Main Table II, Fig. 3 (CCP/Toffoli counterexamples, 8 pipelines)",
     ["scripts/run_normalization_limits_benchmark.py"], ["results/audits/normalization_limits_extended.json"]),
    ("Secondary: weighted QAOA, QPE scale/SWAP ablation", ["scripts/run_scale_swap_qaoa_benchmark.py"],
     ["results/audits/scale_swap_qaoa_audit.json"]),
    ("Secondary: finite-shot tables, full-term enumeration rows", ["scripts/spike_followup.py", "shots"],
     ["results/upgrade_2026/exact_term_shots.json"]),
    ("Secondary: finite-shot tables, Monte Carlo rows", ["scripts/run_finite_shot_and_find_cuts.py"],
     ["results/audits/monte_carlo_shots.json"]),
    ("Secondary: regimes, modular circuits, noise tables", ["scripts/run_taxonomy_and_scaling_benchmark.py"],
     ["results/audits/taxonomy_and_scaling_benchmark.json"]),
    ("Secondary: LOCC wire-cut enumeration", ["scripts/run_locc_wire_cut_check.py"],
     ["results/racf/locc_wire_cut_check.json"]),
    ("Two-stage wire-cut check (not in the paper; superseded by the wire-cut MIP)",
     ["scripts/run_racf_wirecut_check.py"], ["results/racf/racf_wirecut_check.json"]),
    ("Table V and appendix table (RACF benchmark)", ["scripts/run_racf_benchmark.py"],
     ["results/racf/racf_phase1_benchmark.json"]),
    ("Main Table IV (four hardware gate sets)", ["scripts/run_racf_phase2_hardware_bases.py"],
     ["results/racf/racf_phase2_hardware_bases.json"]),
    ("Secondary: regimes and find_cuts per gate set", ["scripts/run_racf_phase2_supplement.py"],
     ["results/racf/racf_phase2_supplement.json"]),
    ("Main Fig. 4 (finite-shot RMSE parity)", ["scripts/run_racf_phase3_finite_shot.py"],
     ["results/racf/racf_phase3_finite_shot.json", "results/racf/fig_phase3_rmse_parity.pdf"]),
    ("Secondary: finite-shot ancilla-free ZX cut (needs the Fig. 4 run above)", ["scripts/run_racf_zx_finite_shot.py"],
     ["results/racf/racf_zx_finite_shot.json"]),
    ("Secondary: chain cut as dynamic circuits", ["scripts/run_chain_cut_dynamic.py"],
     ["results/racf/chain_cut_dynamic.json"]),
    ("Secondary: ablation of the joint choice", ["scripts/run_racf_ablation.py"],
     ["results/racf/racf_ablation.json"]),
    ("Secondary: optimum after consolidation and CCZ cost thresholds", ["scripts/run_racf_cost_checks.py"],
     ["results/racf/racf_cost_checks.json"]),
    ("Table VII: controlled phases across three fragments", ["scripts/run_racf_fragment_family.py"],
     ["results/racf/racf_fragment_family.json"]),
    ("Appendix table: RACF with gate and wire cuts in one MIP", ["scripts/run_racf_wire_mip.py"],
     ["results/racf/racf_wire_mip.json"]),
    ("Wire cuts with classical communication", ["scripts/run_racf_wire_mip.py", "--locc"],
     ["results/racf/racf_wire_mip_locc.json"]),
    ("Appendix: search for cuts cheaper than the chain cut", ["scripts/run_chain_cut_optimality.py"],
     ["results/racf/chain_cut_optimality.json"]),
    ("Table III: cut of CCZ with two rounds of measurements", ["scripts/run_ccz_multi_round_cut.py"],
     ["results/racf/ccz_multi_round_cut.json"]),
    ("Appendix: cut of CCZ with three rounds of measurements",
     ["scripts/run_ccz_multi_round_cut.py", "--rounds", "3", "--seeds", "2", "--workers", "10", "--time-limit", "400", "--out", "results/racf/ccz_three_round_cut.json"],
     ["results/racf/ccz_three_round_cut.json"]),
    ("Appendix: readout errors in the CCZ cuts", ["scripts/run_chain_cut_readout.py"],
     ["results/racf/chain_cut_readout.json"]),
    ("Gate noise and unequal readout errors in the CCZ cuts", ["scripts/run_chain_cut_noise.py"],
     ["results/racf/chain_cut_noise.json"]),
    ("Secondary: first finite-shot run (seeds 0..99 shared by all points)",
     ["scripts/run_racf_phase3_finite_shot.py", "--legacy-seeds", "--trials", "100",
      "--output", "results/racf/racf_phase3_finite_shot_seeds0-99.json",
      "--report", "results/racf/RACF_PHASE3_REPORT_seeds0-99.md",
      "--figure", "results/racf/fig_phase3_rmse_parity_seeds0-99"],
     ["results/racf/racf_phase3_finite_shot_seeds0-99.json"]),
    ("Secondary: seed check of the first run's noise-free deficit",
     ["scripts/run_finite_shot_seed_check.py", "--fresh-block"],
     ["results/racf/finite_shot_seed_check.json"]),
    ("Main Table VIII, Fig. 5 (stability-certificate amortization)",
     ["scripts/run_stability_amortization.py", "--maxiter", "1000", "--exact-28"],
     ["results/stability/amortization.json", "results/stability/fig_amortization.pdf"]),
]

# Figures copied from results/ into paper/figures/
FIGURE_COPIES = [
    ("results/racf/fig_phase3_rmse_parity.pdf", "paper/figures/fig_phase3_rmse_parity.pdf"),
    ("results/stability/fig_amortization.pdf", "paper/figures/fig_amortization.pdf"),
]

# Stand-alone TikZ figures
TIKZ = ["fig_pipeline.tex", "fig_certicut_architecture.tex", "fig_ccp_counterexample.tex"]


def _env() -> dict[str, str]:
    env = dict(os.environ)
    env["PYTHONPATH"] = str(ROOT) + os.pathsep + env.get("PYTHONPATH", "")
    env.setdefault("PYTHONHASHSEED", "0")
    return env


def run(cmd: list[str], cwd: Path = ROOT, check: bool = True) -> int:
    t0 = time.perf_counter()
    print(f"\n>>> {' '.join(cmd)}", flush=True)
    r = subprocess.run(cmd, cwd=cwd, env=_env())
    print(f"<<< exit {r.returncode} in {time.perf_counter() - t0:.1f} s", flush=True)
    if check and r.returncode != 0:
        sys.exit(f"command failed: {' '.join(cmd)}")
    return r.returncode


def list_map() -> None:
    for what, cmd, outs in EXPERIMENTS:
        print(f"- {what}\n    script: {' '.join(cmd)}\n    output: {', '.join(outs) or '(stdout only)'}")
    print("- Tables III-V and appendix tables\n    script: scripts/make_paper_tables.py\n"
          "    output: paper/tables/*.tex")
    print("- Circuit definitions and finite-shot cases\n"
          "    script: scripts/export_benchmark_definitions.py\n"
          "    output: paper/tables/tab_shot_cases.tex, "
          "results/racf/benchmark_definitions.json")


def full_rerun() -> None:
    for _, cmd, _ in EXPERIMENTS:
        run([PY, *cmd])


def fast() -> None:
    missing = [o for _, _, outs in EXPERIMENTS for o in outs if not (ROOT / o).exists()]
    if missing:
        sys.exit("missing result files (run with --full):\n  " + "\n  ".join(missing))
    run([PY, "scripts/run_racf_phase2_supplement.py", "--report-only"])
    run([PY, "scripts/run_stability_amortization.py", "--figure-only"])
    run([PY, "scripts/make_paper_tables.py"])
    run([PY, "scripts/export_benchmark_definitions.py"])
    run([PY, "scripts/make_ieee_bib.py"])
    for src, dst in FIGURE_COPIES:
        shutil.copyfile(ROOT / src, ROOT / dst)
        print(f"copied {src} -> {dst}")
    # numbers quoted in the text must match the stored results
    run([PY, "scripts/check_paper_numbers.py", "--skip-tables"])


def _pdflatex_bibtex_build(stem: str, cwd: Path) -> None:
    run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", f"{stem}.tex"], cwd=cwd)
    run(["bibtex", stem], cwd=cwd)
    run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", f"{stem}.tex"], cwd=cwd)
    run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", f"{stem}.tex"], cwd=cwd)


def build_pdfs() -> None:
    if shutil.which("pdflatex") is None:
        print("pdflatex not found: skipping PDF build")
        return
    figs = ROOT / "paper" / "figures"
    for t in TIKZ:
        run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", t], cwd=figs)
    paper = ROOT / "paper"
    if shutil.which("latexmk") is not None and shutil.which("perl") is not None:
        run(["latexmk", "-pdf", "-interaction=nonstopmode", "-halt-on-error", "certicut.tex"], cwd=paper)
        # arXiv version with the IEEE preprint notice
        run(["latexmk", "-pdf", "-interaction=nonstopmode", "-halt-on-error", "certicut_arxiv.tex"], cwd=paper)
    else:
        _pdflatex_bibtex_build("certicut", paper)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--full", action="store_true", help="rerun every experiment before building tables")
    ap.add_argument("--list", action="store_true", help="print the artifact map and exit")
    ap.add_argument("--no-tests", action="store_true", help="skip the pytest suite")
    ap.add_argument("--no-pdf", action="store_true", help="skip LaTeX compilation")
    a = ap.parse_args()
    if a.list:
        list_map()
        return
    if a.full:
        full_rerun()
    fast()
    if not a.no_pdf:
        build_pdfs()
    if not a.no_tests:
        run([PY, "-m", "pytest", "-q"])
    print("\nreproduce_all: done")


if __name__ == "__main__":
    main()
