from __future__ import annotations

import argparse
import hashlib
import json
import platform
import subprocess
import sys
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "final_manifest.json"

FILES = [
    ".gitignore",
    "README.md",
    "CITATION.cff",
    "requirements.txt",
    "requirements-lock.txt",
    "reproducibility/ENVIRONMENT.md",
    "reproducibility/verify_environment.py",
    "results/README.md",
    "results/legacy/README.md",
    "paper/ARTIFACT_VERSIONS.md",
    "certicut/circuits/ingestion.py",
    "certicut/costs/qpd.py",
    "certicut/graph/interaction.py",
    "certicut/optimization/exact.py",
    "certicut/optimization/k_partition.py",
    "certicut/optimization/pj_regret.py",
    "scripts/run_e12_representation_placement_regret.py",
    "scripts/generate_e12_summary.py",
    "scripts/reproduce_e12.py",
    "scripts/generate_release_manifest.py",
    "scripts/generate_block_regrouping_summary.py",
    "scripts/audit_qft_single_solution_ties.py",
    "scripts/audit_qft_exact_sets.py",
    "scripts/audit_qpe14_exact.py",
    "scripts/check_paper_qpe_witness.py",
    "scripts/run_benchmarks.py",
    "scripts/run_grover_statevector_check.py",
    "scripts/run_block_consolidation_benchmark.py",
    "scripts/run_weyl_cost_check.py",
    "scripts/run_normalization_limits_benchmark.py",
    "scripts/run_scale_swap_qaoa_benchmark.py",
    "scripts/run_finite_shot_and_find_cuts.py",
    "scripts/run_taxonomy_and_scaling_benchmark.py",
    "scripts/spike_block_regrouping.py",
    "scripts/spike_gamma_oracle.py",
    "scripts/spike_normalization_limits.py",
    "scripts/spike_commuting_witness.py",
    "scripts/spike_followup.py",
    "scripts/summarize_followup.py",
    "tests/test_ingestion.py",
    "tests/test_release_e12_regression.py",
    "tests/test_e12_solver_consistency.py",
    "tests/test_qft_tie_audit.py",
    "tests/test_qft_exact_set_audit.py",
    "tests/test_qpe14_exact_audit.py",
    "tests/test_qcec_criterion_parsing.py",
    "tests/test_manuscript_qpd_cost_claims.py",
    "tests/test_manuscript_qaoa_scaling_claim.py",
    "tests/test_manuscript_supporting_claims.py",
    "tests/test_manuscript_block_normalization_claims.py",
    "results/e12_representation_placement_regret.json",
    "results/e12_canonical_summary.json",
    "results/e12_qft_single_solution_tie_audit.json",
    "results/e12_qft_exact_set_audit.json",
    "results/e12_qpe14_exhaustive_audit.json",
    "results/phase11_3_heterogeneous_qpd_nonzero_summary.json",
    "results/phase11_3_algorithm_heterogeneous_audit.json",
    "results/phase12_e7_heterogeneous_scaling_summary.json",
    "results/e9_k_heterogeneous_scaling_replicated_summary.json",
    "results/upgrade_2026/e16_baseline_suite/summary.json",
    "results/upgrade_2026/block_regrouping_summary.json",
    "results/upgrade_2026/gamma_oracle_audit.json",
    "results/upgrade_2026/exact_term_shots.json",
    "results/upgrade_2026/official_find_cuts.json",
    "results/upgrade_2026/normalization_limits/search.json",
    "results/upgrade_2026/normalization_limits/repeated.json",
    "results/upgrade_2026/normalization_limits/commuting_witness.json",
    "results/audits/normalization_limits_extended.json",
    "results/audits/scale_swap_qaoa_audit.json",
    "results/audits/monte_carlo_shots.json",
    "results/audits/grover_deep_statevector_check.json",
    "results/audits/taxonomy_and_scaling_benchmark.json",
    "results/phase12_e8_finite_shot_summary.json",
    "results/e11_exact_model_regret.json",
    "certicut/circuits/racf_natural.py",
    "certicut/costs/hardware_bases.py",
    "certicut/costs/multi_qubit.py",
    "certicut/optimization/racf.py",
    "certicut/qiskit_bridge/finite_shot_prediction.py",
    "scripts/run_racf_benchmark.py",
    "scripts/run_racf_phase2_hardware_bases.py",
    "scripts/run_racf_phase2_supplement.py",
    "scripts/run_racf_phase3_finite_shot.py",
    "scripts/run_locc_wire_cut_check.py",
    "scripts/run_stability_amortization.py",
    "scripts/make_paper_tables.py",
    "scripts/export_benchmark_definitions.py",
    "scripts/run_finite_shot_seed_check.py",
    "scripts/check_paper_numbers.py",
    "scripts/make_ieee_bib.py",
    "scripts/reproduce_all.py",
    "scripts/verify_references.py",
    "tests/test_racf.py",
    "tests/test_racf_phase23.py",
    "tests/test_ccz_optimality_proof.py",
    "tests/test_locc_wire_cut.py",
    "results/racf/racf_phase1_benchmark.json",
    "results/racf/racf_phase2_hardware_bases.json",
    "results/racf/racf_phase2_supplement.json",
    "results/racf/racf_phase3_finite_shot.json",
    "results/racf/racf_phase3_finite_shot_seeds0-99.json",
    "results/racf/racf_phase3_finite_shot_batched_sampler.json",
    "results/racf/locc_wire_cut_check.json",
    "results/stability/amortization.json",
    "results/reference_check.json",
    "paper/certicut.tex",
    "paper/references.bib",
    "paper/references_ieee.bib",
    "paper/certicut.pdf",
    "paper/figures/fig_pipeline.tex",
    "paper/figures/fig_pipeline.pdf",
    "paper/figures/fig_phase3_rmse_parity.pdf",
    "paper/figures/fig_amortization.pdf",
    "paper/tables/tab_hardware_bases.tex",
    "paper/tables/tab_racf_multiqubit.tex",
    "paper/tables/tab_amortization.tex",
    "paper/tables/tab_racf_full.tex",
    "paper/tables/tab_shot_cases.tex",
    "paper/tables/tab_ccz_cuts.tex",
    "paper/tables/tab_optimality.tex",
    "paper/tables/tab_wire.tex",
    "results/racf/benchmark_definitions.json",
    "results/racf/finite_shot_seed_check.json",
    "paper/figures/fig_cut_style.tex",
    "paper/figures/fig_certicut_architecture.tex",
    "paper/figures/fig_certicut_architecture.pdf",
    "paper/figures/fig_ccp_counterexample.tex",
    "paper/figures/fig_ccp_counterexample.pdf",
    "paper/figures/fig_draper_n16_topology.pdf",
    "paper/tables/e12_regret_rows.tex",
    "certicut/costs/chain_cut.py",
    "certicut/optimization/racf_wire.py",
    "certicut/qiskit_bridge/zx_cut.py",
    "paper/tables/tab_thresholds.tex",
    "paper/tables/tab_fragment_family.tex",
    "results/racf/ccz_conditioned_cut.json",
    "results/racf/ccz_multi_round_cut.json",
    "results/racf/ccz_three_round_cut.json",
    "results/racf/chain_cut_dynamic.json",
    "results/racf/chain_cut_optimality.json",
    "results/racf/chain_cut_readout.json",
    "results/racf/racf_ablation.json",
    "results/racf/racf_wire_mip.json",
    "results/racf/racf_wirecut_check.json",
    "results/racf/racf_zx_finite_shot.json",
    "scripts/run_ccz_multi_round_cut.py",
    "scripts/run_chain_cut_dynamic.py",
    "scripts/run_chain_cut_optimality.py",
    "scripts/run_chain_cut_readout.py",
    "scripts/run_racf_ablation.py",
    "scripts/run_racf_wire_mip.py",
    "scripts/run_racf_wirecut_check.py",
    "scripts/run_racf_zx_finite_shot.py",
    "scripts/verify_conditioned_ccz_cut.py",
    "tests/test_ccz_multi_round_cut.py",
    "scripts/run_racf_cost_checks.py",
    "scripts/run_racf_fragment_family.py",
    "results/racf/racf_cost_checks.json",
    "results/racf/racf_fragment_family.json",
    "tests/test_racf_cost_checks.py",
    "scripts/run_chain_cut_noise.py",
    "results/racf/chain_cut_noise.json",
    "results/racf/racf_wire_mip_locc.json",
    "tests/test_chain_cut_noise.py",
    "tests/test_chain_cut_vs_lowering.py",
    "tests/test_chain_cut.py",
    "tests/test_chain_cut_dynamic.py",
    "tests/test_chain_cut_optimality.py",
    "tests/test_conditioned_ccz_cut.py",
    "tests/test_racf_wire.py",
    "tests/test_zx_cut.py",
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def git_head() -> str:
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()


def git_status_porcelain() -> list[str]:
    output = subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True)
    return [line for line in output.splitlines() if line.strip()]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pytest-passed", type=int, required=True)
    parser.add_argument("--pdf-pages", type=int, required=True)
    args = parser.parse_args()

    summary = json.loads((ROOT / "results/e12_canonical_summary.json").read_text(encoding="utf-8"))
    from pyscipopt import Model
    model = Model()
    model.hideOutput(True)
    scip = ".".join(str(v) for v in (model.getMajorVersion(), model.getMinorVersion(), model.getTechVersion()))
    versions = {
        "qiskit": metadata.version("qiskit"),
        "qiskit_addon_cutting": metadata.version("qiskit-addon-cutting"),
        "qiskit_aer": metadata.version("qiskit-aer"),
        "scipy": metadata.version("scipy"),
        "pyscipopt": metadata.version("pyscipopt"),
        "kahip": metadata.version("kahip"),
        "mqt_bench": metadata.version("mqt.bench"),
        "mqt_qcec": metadata.version("mqt-qcec"),
        "mqt_core": metadata.version("mqt-core"),
        "nanobind_backend": metadata.version("nanobind-backend"),
        "matplotlib": metadata.version("matplotlib"),
        "pytest": metadata.version("pytest"),
        "scip": scip,
    }
    missing = [name for name in FILES if not (ROOT / name).exists()]
    if missing:
        raise SystemExit(f"release files missing: {missing}")
    manifest = {
        "manifest_schema": "certicut-release-v4",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "manuscript_title": "Representation-Aware Circuit Cutting: Limits of Local Normalization and Cheaper Cuts for Multi-Controlled Gates",
        "source_git_commit": git_head(),
        "source_tree_clean": not bool(git_status_porcelain()),
        "source_tree_changes": git_status_porcelain(),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "versions": versions,
        "validation": {
            "pytest": {"passed": args.pytest_passed, "failed": 0},
            "latex_build": "latexmk certicut",
            "pdf_pages": args.pdf_pages,
            "environment_check": "reproducibility/verify_environment.py",
        },
        "canonical_e12": summary,
        "file_sha256": {name: sha256(ROOT / name) for name in FILES},
    }
    OUT.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(OUT)


if __name__ == "__main__":
    main()
