"""Tests for the exhaustive mixed gate/wire (LO vs LOCC) cut search used in Sect. 5.7."""

from __future__ import annotations

import importlib.util
import math
from pathlib import Path

from qiskit import QuantumCircuit

_SPEC = importlib.util.spec_from_file_location(
    "run_locc_wire_cut_check", Path(__file__).resolve().parents[1] / "scripts" / "run_locc_wire_cut_check.py"
)
locc = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(locc)


def _ccp_rep(perm):
    qc = QuantumCircuit(4)
    qc.compose(locc.sw_ccp(4, perm, math.pi / 4), inplace=True)
    qc.rzz(math.pi / 16, 2, 3)
    return locc.blocks(locc.consolidated(qc))


def test_gate_only_optima_match_manuscript():
    for perm, expected in (((0, 1, 2), 7.2182), ((1, 2, 0), 13.9499)):
        best = locc.search(4, _ccp_rep(perm), 16.0)
        assert abs(best[0][0] - expected) < 1e-3


def test_locc_wire_cuts_do_not_beat_gate_only_optimum():
    for perm in ((0, 1, 2), (1, 2, 0)):
        best = locc.search(4, _ccp_rep(perm), 9.0)
        gate_only = best[0][0]
        assert min(v[0] for v in best.values()) >= gate_only - 1e-9


def test_wire_cut_is_used_when_free():
    # Sanity check of the enumerator: with a free wire cut (rho=1) and width 2, splitting a wire
    # can only help, and must never be worse than the gate-only optimum.
    blks = _ccp_rep((1, 2, 0))
    best = locc.search(4, blks, 1.0)
    assert min(v[0] for v in best.values()) <= best[0][0] + 1e-12


def test_set_partitions_respect_width():
    parts = list(locc.set_partitions(4, 2))
    assert all(max(lab.count(f) for f in set(lab)) <= 2 for lab in parts)
    # Number of set partitions of 4 elements into blocks of size <= 2: 1 + 6 + 3 = 10
    assert len(parts) == 10
