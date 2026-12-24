"""CAMDE-Itakpe M2: two prisms at different depths with overlapping anomalies (source interference).

Design, with the source of each choice:
  A    the M1 prism: 1 km square, top 1,200 m, bottom 5,000 m below ground, susceptibility 0.05 SI.
  B    A scaled by 2 about the ground surface: 2 km square, top 2,400 m, bottom 10,000 m, same susceptibility.
       Ours, from first principles: the field of a uniformly magnetised body is unchanged when body and
       observation distance are scaled together, so B's anomaly matches A's in strength (to within the
       80 m sensor height). Neither source can be swamped, so M2 tests interference, not detectability.
       The 2:1 depth ratio matches the two-prism example in Oyekan (2025, arXiv:2505.22780) (tops at 4 and 8 km).
  d    centre separation along easting, A at -d/2, B at +d/2, swept as a separation-to-depth ratio
       d/z = 2, 3, 4, 6, 10 with z = A's depth to top. The d/z parameter follows Melo et al. (2013,
       doi:10.1190/geo2012-0515.1), who used 1, 2, 4, 6, 8 and 10 and where d/z = 10 is the weakly interfering
       case. These values, and measuring z to the top, are ours.
  Field, survey geometry and induced-only magnetisation are identical to M1. Survey half-width 14 km,
  so every configuration sits well inside it.

Every configuration stores the fields of A alone and B alone. Together = A + B, exactly, because the
field is linear in the sources; scoring uses all three, so interference = together minus alone.
"""
import json

import matplotlib.pyplot as plt
import numpy as np

from camde import core
from camde.itakpe.paths import DATA

F, INC, DEC = core.reference_field()
CHI, Z_A = 0.05, 1200.0
A0 = np.array([-500.0, 500.0, -500.0, 500.0, -5000.0, -1200.0])      # [w, e, s, n, bottom, top], z up
B0 = 2.0 * A0                                                         # scaled by 2 about the surface
RATIOS = [2, 3, 4, 6, 10]
HALF_WIDTH = 14_000.0

mvec, intensity = core.induced_magnetization(CHI, F, INC, DEC)
MAG = tuple(np.atleast_1d(c) for c in mvec)
MAG2 = tuple(np.repeat(c, 2) for c in MAG)          # one vector per prism when both are modelled together


def place(prism, east_shift):
    p = prism.copy(); p[0] += east_shift; p[1] += east_shift
    return p


def configuration(ratio):
    d = ratio * Z_A
    return place(A0, -d / 2), place(B0, +d / 2), d


if __name__ == "__main__":
    line_id, kind, (e, n, u) = core.survey_points(HALF_WIDTH)
    store = {"line_id": line_id, "is_tie": kind, "easting_m": e, "northing_m": n, "height_m": u}
    truth = {"model": "M2", "case": "CAMDE-Itakpe", "depth_frame": "every depth is below ground unless the key says below_sensor",
             "what_it_tests": "Source interference",
             "field": {"total_nT": F, "inclination_deg": INC, "declination_deg": DEC, "epoch": 2025.0},
             "susceptibility_SI": CHI, "magnetization_A_per_m": float(intensity),
             "sensor_height_above_ground_m": core.SURVEY["terrain_clearance_m"], "configurations": []}
    print(f"Survey: {len(e):,} samples. Field F = {F:.0f} nT, I = {INC:.2f}, D = {DEC:.2f}\n")
    print(f"{'d/z':>4} {'d (km)':>7} {'A peak |nT|':>12} {'B peak |nT|':>12} {'A at B centre':>14}")
    for r in RATIOS:
        pa, pb, d = configuration(r)
        ta = core.total_field_anomaly((e, n, u), np.array([pa]), MAG, INC, DEC)
        tb = core.total_field_anomaly((e, n, u), np.array([pb]), MAG, INC, DEC)
        store[f"tfa_A_r{r}"], store[f"tfa_B_r{r}"] = ta, tb
        # How strongly the sources overlap: A's anomaly near B's centre, relative to B's own peak
        near_b = np.hypot(e - d / 2, n) < 300
        overlap = np.abs(ta[near_b]).max() / np.abs(tb).max()
        truth["configurations"].append({
            "ratio_d_over_z": r, "separation_m": d,
            "A": {"prism_wesnbt_m": pa.tolist(), "depth_to_top_below_ground_m": 1200.0,
                  "depth_to_bottom_below_ground_m": 5000.0, "centre_en_m": [-d / 2, 0.0]},
            "B": {"prism_wesnbt_m": pb.tolist(), "depth_to_top_below_ground_m": 2400.0,
                  "depth_to_bottom_below_ground_m": 10000.0, "centre_en_m": [d / 2, 0.0]},
            "peak_abs_nT": {"A": float(np.abs(ta).max()), "B": float(np.abs(tb).max())},
            "A_anomaly_at_B_centre_over_B_peak": float(overlap)})
        print(f"{r:>4} {d / 1000:>7.1f} {np.abs(ta).max():>12.2f} {np.abs(tb).max():>12.2f} {100 * overlap:>13.1f}%")
    np.savez_compressed(f"{DATA}/m2_survey.npz", **store)
    json.dump(truth, open(f"{DATA}/m2_truth.json", "w"), indent=1)

    # Figure: the closest and the farthest configurations
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    import verde as vd
    for ax, r in zip(axes, [2, 10]):
        pa, pb, d = configuration(r)
        ge, gn = vd.grid_coordinates((-HALF_WIDTH, HALF_WIDTH, -HALF_WIDTH, HALF_WIDTH), spacing=100)
        g = core.total_field_anomaly((ge, gn, np.full_like(ge, core.SURVEY["terrain_clearance_m"])), np.array([pa, pb]), MAG2, INC, DEC)
        lim = np.abs(g).max()
        im = ax.pcolormesh(ge / 1000, gn / 1000, g, cmap="RdBu_r", vmin=-lim, vmax=lim, shading="auto")
        for p, c, lab in [(pa, "gold", "A, top 1.2 km"), (pb, "black", "B, top 2.4 km")]:
            ax.add_patch(plt.Rectangle((p[0] / 1000, p[2] / 1000), (p[1] - p[0]) / 1000, (p[3] - p[2]) / 1000,
                                       fill=False, ec=c, lw=2, label=lab))
        ax.set_xlim(-10, 10); ax.set_ylim(-8, 8); ax.set_aspect("equal")
        ax.set_title(f"M2, d/z = {r} (centres {d / 1000:.1f} km apart)")
        ax.set_xlabel("Easting (km)"); ax.set_ylabel("Northing (km)"); ax.legend(loc="lower left", fontsize=8)
        plt.colorbar(im, ax=ax, label="Total-field anomaly (nT)", shrink=0.8)
    fig.tight_layout(); fig.savefig(f"{DATA}/m2_anomaly.png", dpi=150)
