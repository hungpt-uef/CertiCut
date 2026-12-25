"""Cost checks behind Sects. III-B, V-D, VI-B, and VI-C."""

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from certicut.costs.chain_cut import largest_dual_value, tau_bounds  # noqa: E402
from run_racf_ablation import circuits  # noqa: E402
from run_racf_cost_checks import _scores, ccz_threshold  # noqa: E402
from run_racf_fragment_family import INFEASIBLE_SUPPORTS, evaluate  # noqa: E402
from run_stability_amortization import eta  # noqa: E402


@pytest.mark.parametrize("seed", range(20))
def test_eta_is_the_infimum_also_with_zero_weights(seed: int) -> None:
    rng = np.random.default_rng(seed)
    a, b = (rng.uniform(0, 2, 6) * rng.integers(0, 2, 6) for _ in range(2))
    grid = np.concatenate([[1e-9], np.linspace(1e-3, 50, 50_000)])
    ratios = b[a > 0] / a[a > 0]
    betas = np.concatenate([grid, ratios[ratios > 0]])
    brute = np.abs(b[None, :] - betas[:, None] * a[None, :]).sum(axis=1).min()
    assert eta(b, a) == pytest.approx(brute, abs=1e-6)


def test_eta_when_the_infimum_is_not_attained() -> None:
    assert eta(np.array([1.0, 0.0]), np.array([0.0, 1.0])) == 1.0
    assert eta(np.array([1.0, 2.0]), np.zeros(2)) == 3.0


@pytest.mark.parametrize("name,power,other", [("hardware: MQT half_adder n=7", 2, 81), ("hardware: VBE adder 3b", 3, 9)])
def test_ccz_cost_needed_by_the_adders(name: str, power: int, other: int) -> None:
    found = ccz_threshold(dict(circuits())[name])
    assert found["max_ccz_overhead"] == pytest.approx((1e4 / other) ** (1 / power))


def test_smallest_member_of_the_fragment_family() -> None:
    cost = evaluate(3, None, 60.0)["log_cost"]
    assert round(math.exp(cost["joint"])) == 585 and round(math.exp(cost["direct_only"])) == 9549


def test_the_rule_has_no_plan_on_the_infeasible_example() -> None:
    sets = [set(s) for s in INFEASIBLE_SUPPORTS]
    assert all(len(a & b) <= 1 for i, a in enumerate(sets) for b in sets[:i])
    assert len(set().union(*sets)) < 2 * len(sets)  # four disjoint pairs do not fit
    assert all(len({q // 2 for q in s}) == 3 for s in sets)
    stored = json.loads((ROOT / "results/racf/racf_fragment_family.json").read_text(encoding="utf-8"))
    cost = stored["infeasible_example"]["log_cost"]
    assert cost["direct_only"] is None and cost["joint"] < cost["lowered_only"] - 1.0


@pytest.mark.parametrize("alpha,m,n", [(math.pi / 4, 2, 2), (math.pi, 2, 2), (math.pi, 3, 2), (math.pi, 3, 3), (math.pi, 4, 2)])
def test_chain_cut_cost_is_certified_over_all_angles(alpha: float, m: int, n: int) -> None:
    lower, upper = tau_bounds(alpha, m, n)
    assert -1e-10 <= (upper - lower) / upper < 1.1e-9


def test_largest_dual_value_is_never_below_a_fine_grid() -> None:
    rng = np.random.default_rng(1)
    t = np.linspace(0, 2 * np.pi, 20_001)
    u = np.stack([np.ones_like(t), np.cos(t), np.sin(t)], axis=1)
    for _ in range(100):
        dual = rng.normal(size=(3, 3))
        w = u @ dual
        assert largest_dual_value(dual) >= (np.abs(w[:, 0]) + np.hypot(w[:, 1], w[:, 2])).max() - 1e-12


def test_exhaustive_merge_check_reproduces_a_stored_value() -> None:
    stored = json.loads((ROOT / "results/racf/racf_cost_checks.json").read_text(encoding="utf-8"))["exhaustive"]
    name = "C3P(pi/4) bridge n=6"
    assert _scores((name, 0, 1000))[1] == pytest.approx(stored[name]["log_cost"], abs=1e-9)
