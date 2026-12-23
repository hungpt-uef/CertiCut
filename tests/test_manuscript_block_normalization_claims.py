from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
UPGRADE = ROOT / "results" / "upgrade_2026"
AUDITS = ROOT / "results" / "audits"
TEX_PATH = ROOT / "paper" / "certicut.tex"
BIB_PATH = ROOT / "paper" / "references.bib"
BBL_PATH = ROOT / "paper" / "certicut.bbl"
SUPP_PATH = ROOT / "paper" / "supplementary.tex"
SUPP_BBL_PATH = ROOT / "paper" / "supplementary.bbl"
TABLES = ROOT / "paper" / "tables"


def _tex_all() -> str:
    """Main text, supplement, and generated tables: the full set of reported numbers."""
    parts = [TEX_PATH.read_text(encoding="utf-8"), SUPP_PATH.read_text(encoding="utf-8")]
    parts += [p.read_text(encoding="utf-8") for p in sorted(TABLES.glob("*.tex"))]
    return "\n".join(parts)


def _load(rel: str):
    return json.loads((UPGRADE / rel).read_text(encoding="utf-8"))


def _load_audit(rel: str):
    return json.loads((AUDITS / rel).read_text(encoding="utf-8"))


def test_block_consolidation_53_config_audit_and_table_iii() -> None:
    payload = _load("block_regrouping_summary.json")
    assert not payload["errors"]
    records = payload["records"]
    assert len(records) == 53
    assert sum(r["raw"]["overlap"] == 0 for r in records) == 12
    assert sum(r["grouped"]["overlap"] == 0 for r in records) == 1
    assert sum(bool(r["grouped"]["edge_objectives_equal"]) for r in records) == 51
    assert all(sum(r["nonincrease_violations"].values()) == 0 for r in records)

    raw_path = UPGRADE / "block_regrouping_spike.json"
    if raw_path.exists():
        import hashlib
        h = hashlib.sha256()
        with raw_path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1 << 20), b""):
                h.update(chunk)
        assert h.hexdigest() == payload["source_sha256"]

    by_key = {(r["name"], r["K"]): r for r in records}
    qpe14 = by_key[("qpeexact_14", 2)]
    assert qpe14["details"]["cx"]["block_count"] == 194
    assert qpe14["details"]["cx_grouped"]["block_count"] == 94
    assert qpe14["details"]["native_grouped"]["block_count"] == 94
    assert qpe14["grouped"]["J_a"] == pytest.approx(28.19001160486163, abs=1e-6)
    assert qpe14["grouped"]["J_b"] == pytest.approx(28.19001160486163, abs=1e-6)
    p_cx_grp = qpe14["optimal_partitions"][str(qpe14["grouped"]["argmin_a"][0])]
    p_nat_grp = qpe14["optimal_partitions"][str(qpe14["grouped"]["argmin_b"][0])]
    assert [i for i, v in enumerate(p_cx_grp) if v == 0] == [0, 1, 2, 3, 10, 11, 12]
    assert p_cx_grp == p_nat_grp

    expected_table = {
        ("qpeexact_6", 2): (4.39445, 0.0, 9.96),
        ("qpeexact_14", 2): (6.59167, 0.0, 75.55),
        ("qpeexact_14", 3): (4.39445, 0.0, 101.70),
        ("qft_14", 2): (0.0, 0.0, 87.30),
        ("grover_10", 2): (1494.11, 889.05, 212.79),
    }
    for key, (d_raw, d_grp, log10_red) in expected_table.items():
        r = by_key[key]
        assert r["raw"]["delta_min_b_to_a"] == pytest.approx(d_raw, abs=1e-2 if d_raw > 100 else 1e-5)
        assert r["grouped"]["delta_min_b_to_a"] == pytest.approx(d_grp, abs=1e-2 if d_grp > 100 else 1e-8)
        red = (r["raw"]["J_a"] - r["grouped"]["J_a"]) / math.log(10)
        assert red == pytest.approx(log10_red, abs=1e-2)

    g6 = by_key[("grover_6", 2)]
    assert g6["grouped"]["J_a"] == pytest.approx(453.645262, abs=1e-6)
    assert g6["grouped"]["J_b"] == pytest.approx(452.720633, abs=1e-6)
    assert g6["grouped"]["overlap"] >= 1
    assert not g6["grouped"]["edge_objectives_equal"]

    g10 = by_key[("grover_10", 2)]
    assert g10["grouped"]["J_a"] == pytest.approx(6980.604178, abs=1e-6)
    assert g10["grouped"]["J_b"] == pytest.approx(9702.084955, abs=1e-6)
    assert g10["grouped"]["delta_min_a_to_b"] == pytest.approx(1300.442439, abs=1e-6)
    assert g10["grouped"]["overlap"] == 0

    for rec, exp_cx, exp_nat, exp_symdiff, exp_diff in [
        (g6, 15, 15, 0, 13),
        (g10, 35, 32, 3, 29),
    ]:
        for suffix in ("", "_grouped"):
            a = {(u, v): w for u, v, w in rec["details"]["cx" + suffix]["edges"] if w > 1e-8}
            b = {(u, v): w for u, v, w in rec["details"]["native" + suffix]["edges"] if w > 1e-8}
            assert len(a) == exp_cx
            assert len(b) == exp_nat
            assert len(a.keys() ^ b.keys()) == exp_symdiff
            assert sum(abs(a[e] - b[e]) > 1e-8 for e in a.keys() & b.keys()) == exp_diff


def test_weyl_oracle_audit_50049_occurrences() -> None:
    payload = _load("gamma_oracle_audit.json")
    assert len(payload["records"]) == 53
    assert payload["summary"] == {"blocks": 50049, "mismatches": 0}
    max_err = max(v["max_absolute_error"] for r in payload["records"] for v in r["variants"].values())
    assert max_err == pytest.approx(3.552713678800501e-15, rel=1e-6)


def test_normalization_limits_commuting_and_multiqubit_ccp_witnesses() -> None:
    search = _load("normalization_limits/search.json")
    assert len(search["records"]) == 177
    assert len(search["witnesses"]) == 0
    assert len(search["rejected"]) == 3
    assert all(r["seed"] == 8 and r["level"] == 3 for r in search["rejected"])
    assert all(r["comparison"]["edge_objectives_equal"] for r in search["records"])
    assert max(r["repeat_delta_max"] for r in search["records"]) == pytest.approx(0.0, abs=1e-12)

    repeated = _load("normalization_limits/repeated.json")
    assert len(repeated) == 9
    for r in repeated:
        base = r["stages"][1]["scores"]
        for stage in r["stages"][2:]:
            assert np.allclose(base, stage["scores"], atol=1e-12)

    ext = _load_audit("normalization_limits_extended.json")
    csum = ext["commuting_witness_pass_audit"]["summary"]
    assert csum["consolidate"]["disjoint_count"] == 14
    assert csum["commutative_cancellation_then_consolidate"]["disjoint_count"] == 14
    assert csum["opt_level_3_then_consolidate"]["disjoint_count"] == 14
    assert csum["commutative_inverse_cancellation_then_consolidate"]["disjoint_count"] == 0
    assert csum["commutative_inverse_cancellation_then_consolidate"]["objectives_equal_count"] == 15

    cases = {c["alpha_label"]: c for c in ext["multiqubit_ccp_witness"]["cases"]}
    assert set(cases) == {"pi/4", "pi/2", "pi"}
    expected_ccp = {
        "pi/4": (7.22, 13.95, 21.69, 41.91),
        "pi/2": (30.27, 58.50, 13.45, 16.12),
        "pi": (197.99, 382.65, 7.19, 4.61),
    }
    for label, (ga, gb, rab, rba) in expected_ccp.items():
        case = cases[label]
        assert case["dense_operator_equiv"] is True
        assert len(case["pipelines"]) == 8
        for pdata in case["pipelines"].values():
            comp = pdata["comparison"]
            assert comp["overlap"] == 0
            assert comp["Gamma_a"] == pytest.approx(ga, abs=1e-2)
            assert comp["Gamma_b"] == pytest.approx(gb, abs=1e-2)
            assert comp["R_a_to_b"] == pytest.approx(rab, abs=1e-2)
            assert comp["R_b_to_a"] == pytest.approx(rba, abs=1e-2)
            assert pdata["max_weyl_err"] < 2e-15

    # Algorithmic Toffoli carry-fanout CCX(0,1,2) * CX(2,3) across all 8 pipelines
    toff = ext["algorithmic_toffoli_carry_fanout"]
    assert toff["dense_operator_equiv_to_ccx_cx"] is True
    assert len(toff["pipelines"]) == 8
    for pdata in toff["pipelines"].values():
        comp = pdata["comparison"]
        assert comp["overlap"] == 0
        assert comp["Gamma_a"] == pytest.approx(197.99, abs=1e-2)
        assert comp["Gamma_b"] == pytest.approx(1781.95, abs=1e-2)
        assert comp["R_a_to_b"] == pytest.approx(1.544, abs=1e-3)
        assert comp["R_b_to_a"] == pytest.approx(21.460, abs=1e-3)
        assert pdata["max_weyl_err"] < 2e-15

    # Official Qiskit find_cuts certified global optimality (minimum_reached=True)
    fc = ext["official_find_cuts_executable"]
    assert fc["ccp_pi4"]["rep_A"]["minimum_reached"] is True
    assert fc["ccp_pi4"]["rep_B"]["minimum_reached"] is True
    assert fc["ccp_pi4"]["rep_A"]["sampling_overhead"] == pytest.approx(7.218175, abs=1e-5)
    assert fc["ccp_pi4"]["rep_B"]["sampling_overhead"] == pytest.approx(13.949862, abs=1e-5)
    assert fc["toffoli_carry_fanout"]["rep_A"]["minimum_reached"] is True
    assert fc["toffoli_carry_fanout"]["rep_B"]["minimum_reached"] is True
    assert fc["toffoli_carry_fanout"]["rep_A"]["sampling_overhead"] == pytest.approx(197.99495, abs=1e-4)
    assert fc["toffoli_carry_fanout"]["rep_B"]["sampling_overhead"] == pytest.approx(1781.95454, abs=1e-4)

    # Seed-8 level-3 outliers retain R=1 and exact unique optima when included
    s8 = ext["seed8_level3_outlier_audit"]
    assert len(s8) == 3
    for row in s8:
        assert row["phase_aligned_max_abs_error"] < 4e-7
        assert row["phase_aligned_frobenius_error"] < 3e-6
        assert row["comparison"]["overlap"] == 1
        assert row["comparison"]["R_a_to_b"] == pytest.approx(1.0, abs=1e-8)


def test_scale_invariant_bounds_virtual_swap_weighted_qaoa_and_grover_reltol() -> None:
    ext = _load_audit("scale_swap_qaoa_audit.json")

    sb = ext["scale_invariant_bounds_96"]
    assert sb["total_records"] == 96
    assert sb["exact_tier_count"] == 48
    assert sb["exact_certified_raw_l1"]["either"] == 25
    assert sb["exact_certified_scale_invariant"]["either"] == 33
    g16 = next(r for r in sb["records"] if (r["family"], r["n"], r["K"]) == ("grover", 16, 3))
    assert g16["raw_l1"] == pytest.approx(371287.2, abs=0.2)
    assert g16["scale_regret_bound_a_to_b"] == pytest.approx(135757.1, abs=0.2)
    assert g16["scale_regret_bound_b_to_a"] == pytest.approx(75505.3, abs=0.2)

    swaps = {(r["n"], r["K"]): r for r in ext["qpe_virtual_swap_ablation"]}
    assert swaps[(6, 2)]["swaps_absorbed"] == 2 and swaps[(6, 2)]["raw"]["overlap"] == 1
    assert swaps[(14, 2)]["swaps_absorbed"] == 6 and swaps[(14, 2)]["raw"]["overlap"] == 1
    assert swaps[(14, 3)]["swaps_absorbed"] == 6 and swaps[(14, 3)]["raw"]["overlap"] == 2
    assert all(r["raw"]["R_b_to_a"] == pytest.approx(1.0, abs=1e-8) for r in swaps.values())

    qaoa = ext["nonuniform_qaoa_audit"]
    p1 = qaoa["p1_weighted_6q_witness"]
    assert p1["dense_operator_equiv"] is True
    assert p1["raw"]["overlap"] == 0
    assert p1["raw"]["Gamma_a"] == pytest.approx(6561.0, rel=1e-6)
    assert p1["raw"]["Gamma_b"] == pytest.approx(13.95, abs=1e-2)
    assert p1["raw"]["R_b_to_a"] == pytest.approx(6561.0, rel=1e-6)
    assert p1["raw"]["R_a_to_b"] == pytest.approx(2.435, abs=1e-3)
    assert p1["grouped"]["edge_objectives_equal"] is True
    assert qaoa["seeded_sweep_summary"] == {
        "total": 30,
        "raw_disjoint_count": 3,
        "grouped_disjoint_count": 0,
        "grouped_objectives_equal_count": 30,
    }

    grover_rt = ext["grover_relative_tolerance_audit"]
    assert len(grover_rt) == 6
    for row in grover_rt:
        assert row["statuses"] == ["optimal", "optimal"]
        assert row["reltol_delta_a_to_b"] == pytest.approx(row["old_delta_a_to_b"], abs=1e-5)
        assert row["reltol_delta_b_to_a"] == pytest.approx(row["old_delta_b_to_a"], abs=1e-5)

    gsv = _load_audit("grover_deep_statevector_check.json")["records"]
    assert [r["n"] for r in gsv] == [12, 14, 16]
    for r in gsv:
        assert r["passed"] is True
        assert r["max_phase_aligned_l2_error"] < 1e-11


def test_finite_shot_full_term_and_unbiased_monte_carlo_table() -> None:
    rows = _load("exact_term_shots.json")
    assert len(rows) == 8
    tex = _tex_all()

    rng = np.random.default_rng(2026)
    for rep in ("native", "expanded"):
        for pol in ("uniform", "coefficient"):
            p0 = next(r for r in rows if (r["representation"], r["policy"], r["plan"]) == (rep, pol, 0))
            p1 = next(r for r in rows if (r["representation"], r["policy"], r["plan"]) == (rep, pol, 1))
            # Unified transfer/optimum convention: native P*=P0 (transfer=P1); expanded P*=P1 (transfer=P0)
            a, b = (p1, p0) if rep == "native" else (p0, p1)
            for j, _obs in enumerate(("ZZZZ", "XIII")):
                ea = np.array(a["estimates"])[:, j] - a["reference"][j]
                eb = np.array(b["estimates"])[:, j] - b["reference"][j]
                idx = rng.integers(0, 100, (10000, 100))
                ratios = np.sqrt(np.mean(ea[idx] ** 2, axis=1) / np.mean(eb[idx] ** 2, axis=1))
                lo, hi = np.quantile(ratios, [0.025, 0.975])
                ratio = a["rmse"][j] / b["rmse"][j]
                assert f"{a['rmse'][j]:.4f}" in tex
                assert f"{b['rmse'][j]:.4f}" in tex
                assert f"{ratio:.3f}" in tex
                assert f"[{lo:.3f},\\,{hi:.3f}]" in tex

    mc = _load_audit("monte_carlo_shots.json")
    for block_key, ratio_pairs in [
        ("intro_4q", [("native_P1_over_P0", "native_P1", "native_P0"), ("expanded_P0_over_P1", "expanded_P0", "expanded_P1")]),
        ("ccp_pi4_4q", [("rep_A_transfer_PB_over_PA", "rep_A_P_B_star", "rep_A_P_A_star"), ("rep_B_transfer_PA_over_PB", "rep_B_P_A_star", "rep_B_P_B_star")]),
    ]:
        blk = mc[block_key]
        for rkey, num_k, den_k in ratio_pairs:
            assert blk["records"][num_k]["total_frag_shots"] == 4095
            assert blk["records"][den_k]["total_frag_shots"] == 4095
            for j, oname in enumerate(("ZZZZ", "XIII")):
                stat = blk["ratios"][rkey][oname]
                lo, hi = stat["ci95"]
                assert f"{blk['records'][num_k]['rmse'][j]:.4f}" in tex
                assert f"{blk['records'][den_k]['rmse'][j]:.4f}" in tex
                assert f"{stat['ratio']:.3f}" in tex
                assert f"[{lo:.3f},\\,{hi:.3f}]" in tex


def test_official_find_cuts_integration_check() -> None:
    rows = _load("official_find_cuts.json")
    by_rep = {r["representation"]: r for r in rows}
    assert set(by_rep) == {"cx", "native", "cx_grouped", "native_grouped"}
    expected = {
        "cx": (3.279185e93, 98),
        "native": (2.506827e17, 52),
        "cx_grouped": (3.292622e12, 49),
        "native_grouped": (3.292622e12, 49),
    }
    for rep, (exp_ov, exp_cuts) in expected.items():
        r = by_rep[rep]
        assert "error" not in r
        assert r["metadata"]["minimum_reached"] is False
        assert r["cut_count"] == exp_cuts
        assert r["metadata"]["sampling_overhead"] == pytest.approx(exp_ov, rel=1e-5)
        assert math.log(r["metadata"]["sampling_overhead"]) == pytest.approx(r["recomputed_log_overhead"], abs=1e-9)


def test_three_regime_taxonomy_wire_lo_generic_noise_and_modular_scaling() -> None:
    d = _load_audit("taxonomy_and_scaling_benchmark.json")
    tex = _tex_all()

    # 1. Three-Regime Taxonomy counts and SWAP-virtualized QPE Regime II inflation
    tr = d["three_regime_and_scip"]
    assert tr["regime_counts_96"] == {
        "I_strict_equal": 71,
        "II_degeneracy_inflation": 17,
        "III_disjoint": 8,
    }
    qpe_v = {(r["n"], r["K"]): r for r in tr["qpe_virtual_swap_regimes"]}
    assert qpe_v[(6, 2)]["R_max_cx_to_nat"] == pytest.approx(13.9, abs=0.1)
    assert qpe_v[(14, 2)]["R_max_cx_to_nat"] == pytest.approx(4.513e7, rel=1e-3)
    assert qpe_v[(14, 3)]["R_max_cx_to_nat"] == pytest.approx(1.141e10, rel=1e-3)
    assert all(r["delta_max_nat_to_cx"] == pytest.approx(0.0, abs=1e-8) for r in qpe_v.values())

    # 2. Official find_cuts with wire_lo=True chooses 0 wire cuts and preserves disjoint optima
    wl = d["wire_lo_find_cuts"]
    for key, ga, gb in [("ccp_pi4", 7.22, 13.95), ("toffoli_carry_fanout", 197.99, 1781.95)]:
        assert wl[key]["rep_A"]["minimum_reached"] is True and wl[key]["rep_A"]["wire_cuts"] == 0
        assert wl[key]["rep_B"]["minimum_reached"] is True and wl[key]["rep_B"]["wire_cuts"] == 0
        assert wl[key]["rep_A"]["sampling_overhead"] == pytest.approx(ga, abs=1e-2)
        assert wl[key]["rep_B"]["sampling_overhead"] == pytest.approx(gb, abs=1e-2)

    # 3. Exact pooled-shot variance + generic 4q state + depolarizing noise Table 7 values
    gn = d["generic_state_and_noise"]
    assert gn["exact_pooled_shot_native_P1_zzzz_rmse"] == pytest.approx(0.01775, abs=1e-4)
    for sec_key, ratio_keys in [
        ("generic_intro_4q", ["native_P1_over_P0", "expanded_P0_over_P1"]),
        ("generic_ccp_ideal", ["rep_A_transfer_PB_over_PA", "rep_B_transfer_PA_over_PB"]),
        ("generic_ccp_depolarizing_p2q_0p01", ["rep_A_transfer_PB_over_PA", "rep_B_transfer_PA_over_PB"]),
    ]:
        for rk in ratio_keys:
            for obs in ("ZZZZ", "XIII"):
                stat = gn[sec_key]["ratios"][rk][obs]
                if (sec_key, rk, obs) == ("generic_intro_4q", "native_P1_over_P0", "ZZZZ"):
                    # The one row below 1: the exact pooled-variance prediction is also below 1 (about 0.83).
                    assert stat["ci95"][1] < 1.0
                else:
                    assert stat["ci95"][0] > 1.0
                assert f"{stat['ratio']:.3f}" in tex

    # 4. Scalable modular two-cluster circuits n in {12, 16, 20, 24}
    mods = d["scalable_modular_n12_to_24"]["instances"]
    assert len(mods) == 8
    for row in mods:
        assert row["statuses"] == ["optimal", "optimal", "optimal", "optimal"]
        if row["sv_phase_aligned_l2_error"] is not None:
            assert row["sv_phase_aligned_l2_error"] < 1e-12
        if row["kind"] == "ccp_pi4_bridge":
            assert row["Gamma_A"] == pytest.approx(7.22, abs=1e-2)
            assert row["Gamma_B"] == pytest.approx(13.95, abs=1e-2)
            assert row["R_A_to_B"] == pytest.approx(21.69, abs=1e-2)
            assert row["R_B_to_A"] == pytest.approx(41.91, abs=1e-2)
        else:
            assert row["Gamma_A"] == pytest.approx(197.99, abs=1e-2)
            assert row["Gamma_B"] == pytest.approx(1781.95, abs=1e-2)
            assert row["R_B_to_A"] == pytest.approx(21.46, abs=1e-2)


def test_manuscript_structural_citation_and_pdf_hygiene() -> None:
    tex = _tex_all()
    main_tex = TEX_PATH.read_text(encoding="utf-8")
    supp_tex = SUPP_PATH.read_text(encoding="utf-8")
    main_inputs = set(re.findall(r"\\input\{tables/([^}]+)\}", main_tex))
    supp_inputs = set(re.findall(r"\\input\{tables/([^}]+)\}", supp_tex))
    table_tex = "\n".join((TABLES / f"{t}.tex").read_text(encoding="utf-8") for t in sorted(main_inputs))
    supp_tex = supp_tex + "\n" + "\n".join((TABLES / f"{t}.tex").read_text(encoding="utf-8") for t in sorted(supp_inputs))
    bib = BIB_PATH.read_text(encoding="utf-8")

    # Citations (main + supplement) match bib keys 1-to-1; Mengoni 2026 lists all authors
    cited = {k.strip() for m in re.findall(r"\\cite\{([^}]+)\}", tex) for k in m.split(",")}
    bib_keys = set(re.findall(r"@\w+\{([^,\s]+),", bib))
    assert cited == bib_keys
    assert len(bib_keys) == 52
    for req_cite in ("sleator1995", "barenco1995", "quartz2022", "qweaver2026", "liu2026sace",
                     "brandhofer2024", "ufrecht2023", "schumann2025zx", "frohler2026", "tamura2026"):
        assert req_cite in cited, f"Missing required citation: {req_cite}"
    mengoni_entry = re.search(r"@article\{mengoni2026,.*?\n\}", bib, re.S)
    assert mengoni_entry is not None and "and others" not in mengoni_entry.group(0)
    for bbl_path in (BBL_PATH, SUPP_BBL_PATH):
        assert "???" not in bbl_path.read_text(encoding="utf-8")

    # Labels are unique per document; every reference resolves in the right document
    main_labels = re.findall(r"\\label\{([^}]+)\}", main_tex + "\n" + table_tex)
    supp_labels = re.findall(r"\\label\{([^}]+)\}", supp_tex)
    assert len(main_labels) == len(set(main_labels))
    assert len(supp_labels) == len(set(supp_labels))
    main_refs = set(re.findall(r"\\(?:eq)?ref\{([^}]+)\}", main_tex + "\n" + table_tex))
    main_local = {r for r in main_refs if not r.startswith("S-")}
    main_to_supp = {r[2:] for r in main_refs if r.startswith("S-")}
    main_to_supp |= set(re.findall(r"\\sref\{([^}]+)\}", main_tex))
    main_to_supp -= {"#1", "S-#1"}
    main_local -= {"S-#1"}
    supp_refs = set(re.findall(r"\\(?:eq)?ref\{([^}]+)\}", supp_tex)) - {"M-#1"}
    supp_to_main = set(re.findall(r"\\mref\{([^}]+)\}", supp_tex + "\n" + table_tex)) - {"#1"}
    assert main_local <= set(main_labels), main_local - set(main_labels)
    assert main_to_supp <= set(supp_labels), main_to_supp - set(supp_labels)
    assert supp_refs <= set(supp_labels), supp_refs - set(supp_labels)
    assert supp_to_main <= set(main_labels), supp_to_main - set(main_labels)
    refs = main_local | main_to_supp | supp_refs | supp_to_main

    # Critical results are referenced from somewhere
    for required_ref in (
        "fig:pipeline", "fig:architecture", "fig:ccp-witness", "fig:parity", "fig:amortization",
        "fig:draper-topology",
        "prop:scale-bounds", "cor:scaling", "prop:block-correspondence", "thm:hierarchy",
        "prop:racf-dominance", "eq:orbitope", "eq:pooled-var", "eq:ccp-witness", "eq:commuting-witness",
        "tab:hardware-bases", "tab:racf", "tab:comparison", "tab:amortization", "tab:ccp-witness",
        "tab:e12_regret", "tab:qpe-cross-cost", "tab:block-results", "tab:scalable-modular",
        "tab:finite-shots", "tab:generic-noise", "tab:s-findcuts-bases",
        "app:countqpd", "app:grover", "app:scope",
    ):
        assert required_ref in refs, f"Missing reference to {required_ref}"

    # Institutional dual affiliation (UEF + HUTECH), email, and single AI disclosure
    assert "Ho Chi Minh City University of Economics and Finance (UEF)" in main_tex
    assert "Ho Chi Minh City University of Technology (HUTECH)" in main_tex
    assert "hungpt@uef.edu.vn" in main_tex
    assert "phungtronghung0808@gmail.com" not in tex
    assert tex.count("ChatGPT") == 1
    assert tex.count("Claude") == 1
    assert tex.count("Gemini") == 1

    # Abstract stays under 200 words
    abstract = main_tex[main_tex.index(r"\begin{abstract}") : main_tex.index(r"\end{abstract}")]
    assert len(abstract.split()) <= 200

    # No leaked draft, legacy, internal experiment codes, AI-style jargon, or misrounded 198.00
    vis_tex = re.sub(r"(?m)%.*$", "", tex)
    vis_tex = re.sub(r"\\(?:label|ref|eqref|mref|sref|includegraphics(?:\[[^\]]*\])?)\{[^}]+\}", "", vis_tex)
    for forbidden in (
        "legacy",
        "Delta_{\\mathrm{E6}}",
        "spike_",
        "referee_extensions",
        "q1_extensions",
        "reproduce_e12",
        "198.00",
        "required before submission",
        "supersedes the initial 20-trial",
        "existing graph ingestion rejects",
        "original exhaustive audit",
        "dense-verified",
        "dense-operator",
        "GPT-5.6",
        "Opus~4.8",
        "manuscript structuring",
        "schematic layout refinement",
        "reveals a nuanced picture",
        "Crucially,",
    ):
        assert forbidden not in vis_tex, f"Forbidden string found: {forbidden}"
    for forbidden_word in ("witness", "audit", "corpus", "provenance", "predeclared", "auditable"):
        assert not re.search(rf"\b{forbidden_word}\w*\b", vis_tex, re.I), (
            f"Forbidden AI-style word found in visible manuscript text: {forbidden_word}"
        )
    # No raw code/variable/function/file identifiers in manuscript prose, tables, or captions
    assert not re.search(r"\\(?:texttt|path)\{", vis_tex), "Raw monospace code/path identifier found in TeX"
    assert not re.search(r"[A-Za-z0-9]+\\_[A-Za-z0-9]+", vis_tex), "Raw snake_case identifier found in TeX"
    assert not re.search(r"\b[A-Za-z0-9_-]+\.py\b", vis_tex), "Raw Python filename found in TeX"

    # Compiled PDF contains zero truncated arXiv/DOI URIs
    certicut_pdf = (ROOT / "paper" / "certicut.pdf").read_bytes()
    uris = {m.decode("latin1") for m in re.findall(rb"/URI\s*\(([^)]+)\)", certicut_pdf)}
    assert len(uris) >= 45
    for u in uris:
        if "arXiv." in u:
            assert re.search(r"arXiv\.\d{4}\.\d{5}$", u), f"Truncated arXiv URI: {u}"
        if "doi.org/10." in u:
            assert len(u) >= 32, f"Truncated DOI URI: {u}"
