"""Building blocks of the numerical optimality search for the chain cut."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from run_chain_cut_optimality import (  # noqa: E402
    Search,
    ascend,
    ccz_dual,
    chain_columns,
    configurations,
    gate_moments,
    instrument,
)
from run_chain_cut_readout import CUTS, cut_channel, superop  # noqa: E402


@pytest.mark.parametrize(("alpha", "m", "n"), [(math.pi, 2, 1), (math.pi / 4, 2, 1), (math.pi, 3, 1), (math.pi, 2, 2)])
def test_chain_cut_reproduces_the_gate_in_the_reduced_coordinates(alpha: float, m: int, n: int) -> None:
    weights, columns = chain_columns(alpha, m, n)
    assert np.abs(np.array(columns).T @ weights - gate_moments(alpha, m, n).ravel()).max() < 1e-9


def test_closed_form_dual_has_the_chain_value_and_is_not_exceeded() -> None:
    dual, search = ccz_dual(), Search(2, 1, 3)
    assert (dual * gate_moments(math.pi, 2, 1)).sum() == pytest.approx((22 + math.sqrt(97)) / 9, abs=1e-12)
    values = [search.maximise(dual, a, b)[0] for _, a in search.configs[0] for _, b in search.configs[1]]
    assert max(values) <= 1.0 + 1e-9


def test_ascent_never_decreases_the_objective() -> None:
    search, f = Search(2, 1, 5), np.random.default_rng(1).normal(size=7)
    for _, parts in search.configs[0]:
        ops = search.unitary(4), search.unitary(4)
        for _ in range(5):
            before = f @ instrument(*ops, parts)
            ops = ascend(*ops, parts, f, 1)
            assert f @ instrument(*ops, parts) >= before - 1e-10


def test_configurations_cover_all_adaptive_measurements() -> None:
    assert len(configurations(1)) == 3 and len(configurations(2)) == 9 + 0
    assert all(sum(rank for rank, _ in c) == 8 for c in configurations(3))


@pytest.mark.parametrize("cut", CUTS)
def test_readout_channels_are_exact_without_errors(cut: str) -> None:
    gate = superop(np.diag([1.0] * 7 + [-1.0]))
    assert np.abs(cut_channel(cut, 0.0) - gate).max() < 1e-9
    assert np.abs(cut_channel(cut, 0.01) - gate).max() > 1e-3
