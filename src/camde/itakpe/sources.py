"""The separate sources of CAMDE-Itakpe models M1, M2, M3 and M5, as camde.scoring needs them.

M4 is a continuous basement: it has no separate sources and is scored against its local true top (docs/itakpe.md).
"""
import json
from functools import partial

from camde.itakpe import m2, m3, m5
from camde.itakpe.paths import DATA
from camde.scoring import Source, rectangle_distance


def _prism(sides):
    """A vertical prism [west, east, south, north, bottom, top], z up from the ground."""
    west, east, south, north, _, top = sides
    return Source(-top, partial(rectangle_distance, sides=sides), ((west + east) / 2, (south + north) / 2))


def m1():
    with open(f"{DATA}/m1_truth.json") as f:
        return {"prism": _prism(json.load(f)["prism_wesnbt_m"])}


def m2_pair(ratio):
    """Bodies A and B at separation d/z = ratio. The zones are the same when only one of them is present."""
    a, b, _ = m2.configuration(ratio)
    return {"A": _prism(a), "B": _prism(b)}


def m3_step(azimuth):
    """The fault step: its outline is the fault trace, a line through the origin."""
    return {"step": Source(m3.Z1, partial(m3.distance_to_trace, azimuth=azimuth), (0.0, 0.0))}


def m5_bodies():
    return {name: Source(m5.Z_TOP, partial(m5.outline_distance, name=name), m5.centre(name)) for name in m5.BODIES}
