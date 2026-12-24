"""The stored cuts of CCZ with several rounds of measurements, checked from their unitaries alone."""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from run_ccz_multi_round_cut import measurement_trees, verify  # noqa: E402
from certicut.costs.chain_cut import chain_cut_gamma  # noqa: E402

RACF = ROOT / "results" / "racf"


@pytest.mark.parametrize("name,rounds,overhead", [("ccz_multi_round_cut", 2, 12.03), ("ccz_three_round_cut", 3, 11.94)])
def test_stored_cut_reproduces_ccz(name: str, rounds: int, overhead: float) -> None:
    path = RACF / f"{name}.json"
    assert json.loads(path.read_text(encoding="utf-8"))["rounds"] == rounds
    result = verify(path)
    assert result["channel_error"] < (1e-14 if rounds == 2 else 1e-9) and result["unitary_error"] < 1e-13
    assert round(result["overhead"], 2) == overhead
    assert result["one_norm"] < chain_cut_gamma(np.pi, 2, 1) - 0.05


def test_verification_notices_a_wrong_sign(tmp_path: Path) -> None:
    data = json.loads((RACF / "ccz_multi_round_cut.json").read_text(encoding="utf-8"))
    term = max(data["terms"], key=lambda t: abs(t["coefficient"]))
    term["A"]["outcomes"][0]["sign"] *= -1
    (tmp_path / "cut.json").write_text(json.dumps(data), encoding="utf-8")
    assert verify(tmp_path / "cut.json")["channel_error"] > 1e-2


def test_adaptive_measurement_trees() -> None:
    assert len(measurement_trees(1)) == 2
    # none, one qubit (2), one qubit and then the other on one outcome (4), all measured
    assert len(measurement_trees(2)) == 8
