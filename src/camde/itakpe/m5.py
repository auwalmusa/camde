"""CAMDE-Itakpe M5: thin sheet beside thick block, same depth to top (structural index choice).

Design, with the source of each choice:
  the trap     Euler is normally run with one structural index for a whole map (Oasis default SI 1).
               A thin sheet (correct SI 1) and a thick block (its edges are contacts, correct SI 0) at the
               same depth cannot both be right under one index. M5 measures what each choice costs on each.
  thin sheet   a vertical magnetite-rich band 50 m wide and 8 km long (both ours): thin against its depth of
               1 km, and long enough to act as a sheet and not as a compact body.
  thick block  6 km wide, same strike length (ours). Susceptibility 0.05 SI as in M1 to M4.
  depths       both tops 1,000 m below ground, both bottoms 10 km.
  band chi     0.5 SI, the bottom of the published range for magnetite-rich BIF (bedding-parallel 0.5 to
               2.0 SI; lower across bedding by 2 to 4: Clark & Schmidt 1994, for Western Australia). Anisotropy, remanence (Q of
               1 to 2 is common in BIF; that is M6's subject) and self-demagnetisation are ignored.
               An equal-strength scaling (as in M2) was tried first and rejected: it needed 2.5 SI.
  strike       NE-SW (45 deg), across the NGSA flight lines (135 deg), so the line-parallel effect found
               in M3 cannot confound this test. Modelled in a frame rotated with the strike (as in M3).
  placement    band centred 6 km north-west of the origin, block 2 to 8 km south-east: 8 depths apart,
               where M2 found interference negligible.
"""
import json

import matplotlib.pyplot as plt
import numpy as np

from camde import core
from camde.itakpe.paths import DATA
from camde.scoring import rectangle_distance

F, INC, DEC = core.reference_field()
AZ, H, Z_TOP, Z_BOT, LS = 45.0, core.SURVEY["terrain_clearance_m"], 1000.0, 10_000.0, 4000.0
CHI_BLOCK, BAND_W = 0.05, 50.0
HALF_WIDTH = 14_000.0
# Local frame: x' across strike, y' along strike (as m3.to_local). [x'w, x'e, y's, y'n, bottom, top], z up.
BODIES = {"band": np.array([-6000 - BAND_W / 2, -6000 + BAND_W / 2, -LS, LS, -Z_BOT, -Z_TOP]),
          "block": np.array([2000.0, 8000.0, -LS, LS, -Z_BOT, -Z_TOP])}


def to_local(e, n, azimuth=AZ):
    t = np.radians(azimuth)
    return e * np.cos(t) - n * np.sin(t), e * np.sin(t) + n * np.cos(t)


def _mag(chi):
    mvec, _ = core.induced_magnetization(chi, F, INC, DEC - AZ)
    return tuple(np.atleast_1d(c) for c in mvec)


def forward_body(name, chi):
    m = _mag(chi)
    def f(e, n, u):
        xl, yl = to_local(e, n)
        return core.total_field_anomaly((xl, yl, u), BODIES[name][None, :], m, INC, DEC - AZ)
    return f


def outline_distance(e, n, name):
    return rectangle_distance(*to_local(e, n), BODIES[name])


def centre(name):
    """Easting and northing of a body's centre."""
    west, east, south, north = BODIES[name][:4]
    return to_local((west + east) / 2, (south + north) / 2, -AZ)       # turning back by the same angle


CHI_BAND = 0.5


def forward(which=("band", "block")):
    fs = [forward_body(k, CHI_BAND if k == "band" else CHI_BLOCK) for k in which]
    return lambda e, n, u: sum(f(e, n, u) for f in fs)


if __name__ == "__main__":
    line_id, kind, (e, n, u) = core.survey_points(HALF_WIDTH)
    store = {"line_id": line_id, "is_tie": kind, "easting_m": e, "northing_m": n, "height_m": u}
    for k in ["band", "block"]:
        store[f"tfa_{k}"] = forward((k,))(e, n, u)
    truth = {"model": "M5", "case": "CAMDE-Itakpe", "depth_frame": "every depth is below ground unless the key says below_sensor",
             "what_it_tests": "Structural index choice: thin sheet vs thick block",
             "field": {"total_nT": F, "inclination_deg": INC, "declination_deg": DEC, "epoch": 2025.0},
             "strike_azimuth_deg": AZ, "sensor_height_above_ground_m": H,
             "depth_to_top_m": Z_TOP, "depth_to_bottom_m": Z_BOT,
             "bodies_local_frame": {k: v.tolist() for k, v in BODIES.items()},
             "susceptibility_SI": {"block": CHI_BLOCK, "band_equivalent": CHI_BAND},
             "correct_structural_index": {"band": 1, "block_edges": 0},
             "peaks_abs_nT": {k: float(np.abs(store[f'tfa_{k}']).max()) for k in ["band", "block"]}}
    np.savez_compressed(f"{DATA}/m5_survey.npz", **store)
    json.dump(truth, open(f"{DATA}/m5_truth.json", "w"), indent=1)
    print(f"Band equivalent susceptibility {CHI_BAND:.3f} SI (block {CHI_BLOCK} SI). "
          f"Peaks over the survey: band {truth['peaks_abs_nT']['band']:.2f} nT, block {truth['peaks_abs_nT']['block']:.2f} nT")

    import verde as vd
    ge, gn = vd.grid_coordinates((-HALF_WIDTH, HALF_WIDTH, -HALF_WIDTH, HALF_WIDTH), spacing=100)
    g = forward()(ge, gn, np.full_like(ge, H))
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    lim = np.abs(g).max()
    im = ax.pcolormesh(ge / 1000, gn / 1000, g, cmap="RdBu_r", vmin=-lim, vmax=lim, shading="auto")
    t = np.radians(AZ)
    for k, c in [("band", "black"), ("block", "gold")]:
        p = BODIES[k]
        xs = [p[0], p[1], p[1], p[0], p[0]]; ys = [p[2], p[2], p[3], p[3], p[2]]
        ex = [x * np.cos(t) + y * np.sin(t) for x, y in zip(xs, ys)]
        ny = [-x * np.sin(t) + y * np.cos(t) for x, y in zip(xs, ys)]
        ax.plot(np.array(ex) / 1000, np.array(ny) / 1000, color=c, lw=2, label=f"{k}, top 1,000 m")
    ax.set_xlim(-12, 12); ax.set_ylim(-12, 12); ax.set_aspect("equal"); ax.legend(loc="lower left", fontsize=8)
    ax.set_title("M5: 50 m magnetite band (left) and 6 km block (right), NE-SW strike")
    ax.set_xlabel("Easting (km)"); ax.set_ylabel("Northing (km)"); plt.colorbar(im, ax=ax, label="nT", shrink=0.8)
    fig.tight_layout(); fig.savefig(f"{DATA}/m5_anomaly.png", dpi=140)
