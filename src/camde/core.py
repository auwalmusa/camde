"""CAMDE core: geomagnetic field, survey geometry and forward modelling shared by every model.

Coordinates are local Cartesian metres: easting, northing, upward. Ground is at 0 m.
"""
import datetime as dt

import harmonica as hm
import numpy as np

MU0 = 4e-7 * np.pi

# Reference site: Itakpe iron ore mine, Kogi State. Field from IGRF-14 at epoch 2025.0.
REFERENCE = {
    "site": "Itakpe mine, Kogi State, Nigeria",
    "latitude_deg": 7.618,
    "longitude_deg": 6.318,
    "igrf_model": "IGRF-14",
    "epoch": 2025.0,
}

# The Nigerian Geological Survey Agency's aeromagnetic survey specification (its document covers one survey, dated
# 07/12/06 to 31/05/07, and does not name the area). Also Jimoh et al. 2021 p. 110; Tawey et al. 2020 p. 15 states 2 km ties
# (src/camde/itakpe/metadata.py).
SURVEY = {
    "line_spacing_m": 500.0,
    "line_azimuth_deg": 135.0,
    "tie_spacing_m": 5000.0,
    "tie_azimuth_deg": 45.0,
    "terrain_clearance_m": 80.0,
    "sample_interval_m": 7.0,
}


def epoch_to_datetime(epoch):
    """Decimal year to datetime: 2025.0 is 1 January 2025, 00:00; the fraction counts the year's real length."""
    year = int(np.floor(epoch))
    start = dt.datetime(year, 1, 1)
    return start + (dt.datetime(year + 1, 1, 1) - start) * (epoch - year)


def reference_field(epoch=None):
    """Return total intensity (nT), inclination and declination (degrees) at the reference site.

    epoch is a decimal year; the default, None, uses REFERENCE["epoch"] (the value every model uses).
    """
    import ppigrf

    # Height 0 km above the WGS84 ellipsoid, taken as ground level at the site. ppigrf evaluates IGRF
    # at this date, interpolating the model coefficients linearly in time.
    date = epoch_to_datetime(REFERENCE["epoch"] if epoch is None else epoch)
    be, bn, bu = ppigrf.igrf(REFERENCE["longitude_deg"], REFERENCE["latitude_deg"], 0.0, date)
    be, bn, bu = (float(np.squeeze(v)) for v in (be, bn, bu))
    total = np.sqrt(be**2 + bn**2 + bu**2)
    inclination = np.degrees(np.arctan2(-bu, np.hypot(be, bn)))  # positive downward
    declination = np.degrees(np.arctan2(be, bn))
    return total, inclination, declination


def _lines(half_width, spacing, azimuth_deg, step, kind, id_offset):
    """Straight lines at a given azimuth, one passing through the origin, clipped to a square."""
    a = np.radians(azimuth_deg)
    along = np.array([np.sin(a), np.cos(a)])        # direction of flight
    across = np.array([np.cos(a), -np.sin(a)])      # perpendicular, for line offsets
    reach = half_width * np.sqrt(2.0)
    n = int(np.floor(reach / spacing))
    t = np.arange(-reach, reach + step, step)
    out = []
    for i, s in enumerate(np.arange(-n, n + 1) * spacing):
        pts = s * across[None, :] + t[:, None] * along[None, :]
        keep = (np.abs(pts[:, 0]) <= half_width) & (np.abs(pts[:, 1]) <= half_width)
        if keep.sum() < 2:
            continue
        pts = pts[keep]
        out.append((np.full(len(pts), id_offset + i), np.full(len(pts), kind), pts))
    return out


def survey_points(half_width_m=10_000.0):
    """Flight and tie lines at the NGSA specification over a square of the given half-width."""
    lines = _lines(half_width_m, SURVEY["line_spacing_m"], SURVEY["line_azimuth_deg"],
                   SURVEY["sample_interval_m"], "flight", 1000)
    lines += _lines(half_width_m, SURVEY["tie_spacing_m"], SURVEY["tie_azimuth_deg"],
                    SURVEY["sample_interval_m"], "tie", 9000)
    line_id = np.concatenate([l[0] for l in lines])
    kind = np.concatenate([l[1] for l in lines])
    xy = np.concatenate([l[2] for l in lines])
    up = np.full(len(xy), SURVEY["terrain_clearance_m"])
    return line_id, kind, (xy[:, 0], xy[:, 1], up)


def induced_magnetization(susceptibility, total_nT, inclination, declination):
    """Induced magnetisation vector (A/m) along the ambient field. Self-demagnetisation ignored."""
    intensity = susceptibility * total_nT * 1e-9 / MU0
    return np.array(hm.magnetic_angles_to_vec(intensity, inclination, declination)), intensity


def total_field_anomaly(coordinates, prisms, magnetization, inclination, declination):
    """Total-field anomaly (nT) of one or more prisms, projected on the ambient field direction."""
    b = hm.prism_magnetic(coordinates, prisms, magnetization, field="b")
    return hm.total_field_anomaly(b, inclination, declination)
