"""CAMDE-Itakpe M4: uniformly dipping basement (stationarity, which spectral methods assume).

Design, with the source of each choice:
  why blocks   a uniformly magnetised basement with a planar top gives a constant field: nothing to estimate.
               The signal comes from magnetisation varying inside the basement. This is a simplified form of the
               ensemble of blocks that spectral depth methods assume (Spector & Grant 1970,
               doi:10.1190/1.1440092): theirs vary in depth, width, thickness and magnetisation; here every
               block has the same width, the depth follows the dip and only the susceptibility is random.
  blocks       1 km square columns over +/-20 km, susceptibility contrast Gaussian, mean 0, standard
               deviation 0.01 SI, uncorrelated, fixed seed 20261215 (published). Only the random part is
               modelled: the mean of a planar-topped basement adds no anomaly, and leaving it out also
               avoids building artificial contacts from the steps of a staircase top. (Ours.)
  top          a plane dipping east, 3,000 m below ground at the centre; dips 0, 2, 4, 6 degrees. Each
               column's top is the plane's depth at the column centre (a staircase of at most 105 m steps).
               0 degrees is the stationary reference, so the dip effect is isolated. At 6 degrees the
               top runs from about 1.5 to 4.5 km across the survey, close to the 1.83 to 4.62 km found for
               deeper sources in the Bida Basin (Tsepav & Mallam 2017). (Ours.)
  bottom       flat at 15 km. (Ours; it affects only wavelengths far longer than the 2.5 km windows.)
  same blocks  the same random susceptibilities at every dip, so only the geometry changes.
Field, survey and induced-only magnetisation are identical to M1 to M3.
Outputs: survey data for every dip, the exact field on the 125 m scoring grid for every dip (the control
input), and the truth: block geometry and susceptibilities.
"""
import json
import time

import numpy as np
import verde as vd

from camde import core
from camde.itakpe.paths import DATA

F, INC, DEC = core.reference_field()
SEED, SIGMA, BLOCK, EXTENT, Z_CENTRE, Z_BOTTOM = 20261215, 0.01, 1000.0, 20_000.0, 3000.0, 15_000.0
DIPS = [0.0, 2.0, 4.0, 6.0]
H, HALF_WIDTH, SPACING = core.SURVEY["terrain_clearance_m"], 14_000.0, 125.0

edges = np.arange(-EXTENT, EXTENT, BLOCK)
WEST, SOUTH = [a.ravel() for a in np.meshgrid(edges, edges)]
CHI = np.random.default_rng(SEED).normal(0.0, SIGMA, WEST.size)


def top_depth(e, dip):
    """Depth (below ground, positive) of the dipping plane at easting e."""
    return Z_CENTRE + e * np.tan(np.radians(dip))


def prisms(dip):
    tops = top_depth(WEST + BLOCK / 2, dip)
    return np.column_stack([WEST, WEST + BLOCK, SOUTH, SOUTH + BLOCK, np.full(WEST.size, -Z_BOTTOM), -tops])


def magnetization():
    mvec, _ = core.induced_magnetization(1.0, F, INC, DEC)
    return tuple(np.asarray(c) * CHI for c in mvec)


def true_top(e, n, dip):
    """The model's own basement top (the staircase) at any horizontal position."""
    col = np.clip(np.floor((e + EXTENT) / BLOCK), 0, edges.size - 1)
    return top_depth(-EXTENT + (col + 0.5) * BLOCK, dip)


def forward(dip):
    p, m = prisms(dip), magnetization()
    return lambda x, y, z: core.total_field_anomaly((x, y, z), p, m, INC, DEC)


if __name__ == "__main__":
    line_id, kind, (e, n, u) = core.survey_points(HALF_WIDTH)
    ge, gn = vd.grid_coordinates((-HALF_WIDTH, HALF_WIDTH, -HALF_WIDTH, HALF_WIDTH), spacing=SPACING)
    store = {"line_id": line_id, "is_tie": kind, "easting_m": e, "northing_m": n, "height_m": u}
    grids = {"easting_m": ge, "northing_m": gn}
    truth = {"model": "M4", "case": "CAMDE-Itakpe", "depth_frame": "every depth is below ground unless the key says below_sensor",
             "what_it_tests": "Stationarity (dipping basement)",
             "field": {"total_nT": F, "inclination_deg": INC, "declination_deg": DEC, "epoch": 2025.0},
             "seed": SEED, "susceptibility_std_SI": SIGMA, "block_m": BLOCK, "extent_m": EXTENT,
             "top_depth_at_centre_m": Z_CENTRE, "bottom_depth_m": Z_BOTTOM, "dips_deg": DIPS,
             "sensor_height_above_ground_m": H, "n_prisms": int(WEST.size),
             "susceptibility_sample": {"mean": float(CHI.mean()), "std": float(CHI.std())}, "per_dip": {}}
    for dip in DIPS:
        t0 = time.time()
        fwd = forward(dip)
        store[f"tfa_dip{int(dip)}"] = fwd(e, n, u)
        grids[f"tfa_dip{int(dip)}"] = fwd(ge, gn, np.full_like(ge, H))
        inside = (np.abs(e) <= HALF_WIDTH)
        truth["per_dip"][str(int(dip))] = {
            "top_range_in_survey_m": [float(top_depth(-HALF_WIDTH, dip)), float(top_depth(HALF_WIDTH, dip))],
            "anomaly_range_nT": [float(store[f"tfa_dip{int(dip)}"].min()), float(store[f"tfa_dip{int(dip)}"].max())]}
        print(f"dip {dip:>3.0f} deg: top {top_depth(-HALF_WIDTH, dip):6.0f} to {top_depth(HALF_WIDTH, dip):6.0f} m "
              f"across the survey; anomaly {store[f'tfa_dip{int(dip)}'].min():6.2f} to "
              f"{store[f'tfa_dip{int(dip)}'].max():5.2f} nT ({time.time() - t0:.0f} s)", flush=True)
    np.savez_compressed(f"{DATA}/m4_survey.npz", **store)
    np.savez_compressed(f"{DATA}/m4_grids.npz", **grids)
    np.savez_compressed(f"{DATA}/m4_blocks.npz", west=WEST, south=SOUTH, chi=CHI)
    json.dump(truth, open(f"{DATA}/m4_truth.json", "w"), indent=1)
    print(f"{WEST.size} prisms; susceptibility sample mean {CHI.mean():.5f}, std {CHI.std():.5f} SI")
