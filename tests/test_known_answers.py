"""Model M1 rebuilds to the stored truth, and both baseline methods recover sources whose depth theory gives exactly.

The scripts run in a temporary folder, so no stored result is touched.
"""
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
TRUTH = Path("cases/itakpe/data/m1_truth.json")


def run(folder, *command):
    env = {**os.environ, "PYTHONPATH": str(ROOT / "src"), "MPLBACKEND": "Agg", "PYTHONUTF8": "1"}
    return subprocess.run([sys.executable, *command], cwd=folder, env=env, capture_output=True, text=True)


def numbers(value):
    if isinstance(value, dict):
        return [n for v in value.values() for n in numbers(v)]
    if isinstance(value, list):
        return [n for v in value for n in numbers(v)]
    return [value] if isinstance(value, (int, float)) else []


def test_model_m1_rebuilds_to_the_stored_truth(tmp_path):
    (tmp_path / TRUTH).parent.mkdir(parents=True)
    result = run(tmp_path, "-m", "camde.itakpe.m1")
    assert result.returncode == 0, result.stderr
    new, stored = (json.loads((folder / TRUTH).read_text()) for folder in (tmp_path, ROOT))
    assert numbers(new) == pytest.approx(numbers(stored), rel=1e-9)


@pytest.mark.parametrize("script", ["validate_euler.py", "validate_spi.py"])
def test_method_recovers_the_exact_depth(tmp_path, script):
    for folder in ("data", "validation"):
        (tmp_path / "cases/itakpe" / folder).mkdir(parents=True)
    shutil.copy(ROOT / TRUTH, tmp_path / TRUTH)
    result = run(tmp_path, str(ROOT / "scripts/validation" / script))
    assert result.returncode == 0, result.stderr
