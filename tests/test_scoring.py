"""The scoring rule against a case worked out by hand.

Two square bodies, 1 km wide. A is centred at (0, 0) with its true top 1,000 m below ground; B is centred at
(3000, 0) with its true top 2,000 m below ground. The sensor is 80 m above the ground.
"""
from functools import partial

import numpy as np
import pytest

from camde import scoring
from camde.itakpe import m5, sources

A = scoring.Source(1000.0, partial(scoring.rectangle_distance, sides=(-500, 500, -500, 500)), (0.0, 0.0))
B = scoring.Source(2000.0, partial(scoring.rectangle_distance, sides=(2500, 3500, -500, 500)), (3000.0, 0.0))
PAIR = {"A": A, "B": B}


@pytest.mark.parametrize("x, y, owner", [
    (0, 0, "A"),                # inside A
    (-1100, -1300, "A"),        # 600 m and 800 m beyond A's corner: exactly 1,000 m away, still in
    (-1101, -1300, None),       # just over 1,000 m from A, and nearer A than B: belongs to no body
    (1500, 0, "A"),             # exactly halfway between the centres: the body listed first
    (1501, 0, "B"),             # nearer B's centre, and 999 m from its outline
    (3000, 2500, "B"),          # exactly 2,000 m from B
    (3000, 2501, None),
])
def test_each_point_belongs_to_the_body_worked_out_by_hand(x, y, owner):
    zone = scoring.zones(np.array([float(x)]), np.array([float(y)]), PAIR)
    assert [name for name in PAIR if zone[name][0]] == ([owner] if owner else [])


def test_euler_estimate_is_the_median_inside_the_zone():
    solutions = np.array([[0, 0, 900], [100, 0, 1300], [0, 100, 1000], [0, 5000, 9000]], dtype=float)
    zone = scoring.zones(solutions[:, 0], solutions[:, 1], PAIR)
    assert scoring.euler_estimate(solutions, zone["A"]) == 1000.0       # the far 9,000 m solution does not count
    assert scoring.euler_estimate(solutions, zone["B"]) is None         # missed


def test_spi_estimate_is_the_strongest_crest_inside_the_zone():
    crests = np.array([[0, 0, 1080, 0.02, 0.0020], [200, 0, 700, 0.01, 0.0010], [0, 5000, 400, 0.01, 0.0090]])
    zone = scoring.zones(crests[:, 0], crests[:, 1], PAIR)
    found = scoring.spi_estimate(crests, zone["A"], sensor_height_m=80.0)
    assert (found["estimate_m"], found["estimate_below_sensor_m"], found["in_zone"]) == (1000.0, 1080.0, 2)
    missed = scoring.spi_estimate(crests, zone["B"], sensor_height_m=80.0)
    assert missed["missed"] and missed["estimate_m"] is None


def test_no_solutions_at_all_is_a_miss():
    none = np.zeros((0, 3))
    zone = scoring.zones(none[:, 0], none[:, 1], PAIR)
    assert scoring.euler_estimate(none, zone["A"]) is None


def test_m5_nearest_centre_gives_the_same_zones_as_the_nearest_outline():
    x, y = (a.ravel() for a in np.meshgrid(np.arange(-11_000, 11_001, 50.0), np.arange(-11_000, 11_001, 50.0)))
    zone = scoring.zones(x, y, sources.m5_bodies())
    band, block = m5.outline_distance(x, y, "band"), m5.outline_distance(x, y, "block")
    assert (zone["band"] == ((band <= block) & (band <= m5.Z_TOP))).all() and zone["band"].any()
    assert (zone["block"] == ((block < band) & (block <= m5.Z_TOP))).all() and zone["block"].any()


def test_true_tops_of_the_models():
    tops = lambda bodies: {name: s.true_top_m for name, s in bodies.items()}
    assert tops(sources.m2_pair(2)) == {"A": 1200.0, "B": 2400.0}
    assert tops(sources.m3_step(45.0)) == {"step": 1000.0}
    assert tops(sources.m5_bodies()) == {"band": 1000.0, "block": 1000.0}
