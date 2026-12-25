import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_conditioned_ccz_cut_reproduces_the_gate():
    spec = importlib.util.spec_from_file_location("verify_conditioned_ccz_cut", ROOT / "scripts" / "verify_conditioned_ccz_cut.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    result = module.verify()
    assert result["terms"] == 64
    assert round(result["overhead"], 2) == 11.75
    assert result["channel_error"] < 5e-8
    assert result["trace_error"] < 1e-12
    # adding the residual with local operations gives an exact cut, so 11.75 is an upper bound
    assert result["correction_norm"] < 1e-5 and round(result["overhead_exact_cut"], 2) == 11.75
