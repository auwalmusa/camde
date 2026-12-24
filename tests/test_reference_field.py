"""The Earth's field computed now equals the one stored with the case, and the one every model was built in."""
import json
from pathlib import Path

import pytest

from camde import core

CASE = Path(__file__).resolve().parents[1] / "cases" / "itakpe"
KEYS = ("total_nT", "inclination_deg", "declination_deg")


def test_field_matches_the_stored_metadata():
    stored = json.loads((CASE / "camde_itakpe_metadata.json").read_text())["geomagnetic_reference"]["field"]
    assert [float(v) for v in core.reference_field()] == pytest.approx([stored[k] for k in KEYS], rel=1e-9)


@pytest.mark.parametrize("model", ["m1", "m2", "m3", "m4", "m5"])
def test_every_model_uses_that_field(model):
    stored = json.loads((CASE / "data" / f"{model}_truth.json").read_text())["field"]
    assert [stored[k] for k in KEYS] == pytest.approx([float(v) for v in core.reference_field()], rel=1e-9)
