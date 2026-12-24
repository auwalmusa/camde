"""The CAMDE scoring rule in one place: which source a depth belongs to, and the depth a method gives each source.

This is scoring rule v2 (docs/protocol.md, section 5; post hoc: written after the first M2 run). Every script that
marks a method on separate sources calls these functions, so two scripts cannot mark the same method differently.
The sources of each model are defined in camde.itakpe.sources. The camde command (camde.submissions) applies the same
functions to any other method.
"""
from typing import Callable, NamedTuple

import numpy as np

TOLERANCE = 0.15                            # a depth passes within 15% of the true depth, both below ground


class Source(NamedTuple):
    true_top_m: float                       # depth to the top of the outline, below ground
    distance: Callable                      # (easting, northing) -> horizontal distance from the outline, m
    centre: tuple[float, float]             # easting, northing, m


def rectangle_distance(x, y, sides):
    """Horizontal distance from points to a rectangle [west, east, south, north, ...], zero inside it."""
    west, east, south, north = sides[:4]
    return np.hypot(np.maximum.reduce([west - x, 0 * x, x - east]), np.maximum.reduce([south - y, 0 * y, y - north]))


def nearest_source(x, y, sources):
    """Name of the source whose centre is nearest to each point; an exact tie goes to the source listed first."""
    distances = [np.hypot(x - s.centre[0], y - s.centre[1]) for s in sources.values()]
    return np.array(list(sources))[np.argmin(distances, axis=0)]


def zones(x, y, sources):
    """{source name: which points lie in its zone}.

    A zone is every point no further from the source's outline than its true top (below ground), measured
    horizontally, that is nearer its centre than any other source's centre.
    """
    nearest = nearest_source(x, y, sources)
    return {name: (nearest == name) & (s.distance(x, y) <= s.true_top_m) for name, s in sources.items()}


def body_depth(depth, zone, strength=None):
    """The one depth a method gives a source: the median of its solutions in the source's zone or, for a method that
    ranks its solutions, the strongest of them. None if there are none: the source is missed."""
    if not zone.any():
        return None
    return float(np.median(depth[zone]) if strength is None else depth[zone][np.argmax(strength[zone])])


def euler_estimate(solutions, zone):
    """Median depth of the solutions in a source's zone, or None if it was missed.

    solutions: rows of (easting, northing, depth below ground), from baselines.windowed_euler.
    """
    return body_depth(solutions[:, 2], zone)


def spi_estimate(solutions, zone, sensor_height_m):
    """Fitted depth below ground of the strongest crest (largest local wavenumber) in a source's zone, with details.

    solutions: rows of (easting, northing, depth below sensor, relative standard error, local wavenumber at the
    crest), from baselines.spi_solutions. A source with no crest in its zone is missed: its depths are None.
    """
    if not zone.any():
        return {"in_zone": 0, "missed": True, "estimate_m": None, "estimate_below_sensor_m": None,
                "crest_easting_northing_m": None, "crest_rel_se": None, "crest_k_per_km": None,
                "median_in_zone_m": None}
    inside = solutions[zone]
    best = inside[np.argmax(inside[:, 4])]
    return {"in_zone": int(zone.sum()), "missed": False, "estimate_m": float(best[2] - sensor_height_m),
            "estimate_below_sensor_m": float(best[2]),
            "crest_easting_northing_m": [float(best[0]), float(best[1])],
            "crest_rel_se": float(best[3]), "crest_k_per_km": float(best[4] * 1000.0),
            "median_in_zone_m": float(np.median(inside[:, 2] - sensor_height_m))}


def relative_errors(depth, truth):
    """Every solution against the true depth below it, for a model whose source is a continuous surface (M4)."""
    if not len(depth):
        return {"n": 0, "median_rel_err": None, "median_abs_rel_err": None, "within_15pct": None}
    error = (depth - truth) / truth
    return {"n": int(len(depth)), "median_rel_err": float(np.median(error)),
            "median_abs_rel_err": float(np.median(np.abs(error))),
            "within_15pct": float(np.mean(np.abs(error) <= TOLERANCE))}
