"""Building blocks of the gate-noise calculation for the CCZ cuts."""

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from run_chain_cut_noise import P2, channel, cut_terms, noisy_superop, signed_measurement  # noqa: E402
from run_chain_cut_readout import signed_measurement as symmetric_measurement, superop  # noqa: E402


def test_noiseless_ufrecht_cut_is_the_gate() -> None:
    gate = superop(np.diag([1.0] * 7 + [-1.0]))
    assert np.abs(channel(cut_terms("ufrecht", False, (0.0, 0.0))) - gate).max() < 1e-9


def test_depolarizing_noise_on_one_cx() -> None:
    cx = np.eye(4)[[0, 3, 2, 1]]  # control is qubit 0
    zero = np.zeros((4, 4))
    zero[0, 0] = 1.0
    noisy, count = noisy_superop(cx, True)
    out = (noisy @ zero.ravel()).reshape(4, 4)
    assert count == 1
    # single-qubit gates may surround the CX, so only bound the loss from below by the CX error
    assert 1.0 - out[0, 0].real >= 0.75 * P2 - 1e-12
    assert abs(np.trace(out) - 1.0) < 1e-12


def test_equal_flips_match_the_symmetric_model() -> None:
    for adaptive in (True, False):
        np.testing.assert_allclose(signed_measurement(2, (0.02, 0.02), adaptive), symmetric_measurement(2, 0.02, adaptive))
