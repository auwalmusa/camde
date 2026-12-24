"""The stored results can be read by any program, not only by Python."""
import json
from pathlib import Path

import pytest

CASE = Path(__file__).resolve().parents[1] / "cases/itakpe"


def refuse(constant):
    raise ValueError(f"{constant} is not valid JSON")


@pytest.mark.parametrize("path", sorted(p for p in CASE.rglob("*.json") if "archive" not in p.parts), ids=lambda p: p.name)
def test_every_result_is_valid_json(path):
    json.loads(path.read_text(encoding="utf-8"), parse_constant=refuse)
