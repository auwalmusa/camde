"""CAMDE-Itakpe M3: faulted basement step (contact geometry and structural index choice).

Design, with the source of each choice:
  depths   basement 1,000 m below ground on the upthrown side, 3,500 m on the downthrown side. Both are design
           values inside published ranges. Shallow magnetic sources in parts of the Anambra and southern Bida
           basins: 0.41 to 1.85 km (Onyema et al. 2025, abstract). Deeper sources in the Bida Basin: 1.83 to
           4.62 km, mean 3.06 km, from spectral analysis (Tsepav & Mallam 2017, abstract). Published thicknesses
           of the basin differ between studies (Salawu et al. 2021), and we found none checked against drilling.
  physics  for a vertical step, everything below 3,500 m is a uniform slab, whose 2D field is zero. The whole
           anomaly comes from the block between 1,000 and 3,500 m on the upthrown side: a vertical contact
           with a finite depth extent. Its SPI peak is known in closed form, k = 1/z_top + 1/z_bottom
           (Salem et al. 2014, eq. 5), so theory predicts SPI's contact-model bias before anything is run.
           The bottom of the magnetic basement therefore does not matter and is not modelled.
  strikes  four, as two controlled pairs:
             N-S vs E-W      field along strike vs across it (the low-latitude effect)
             NW-SE vs NE-SW  same angle to the field; NW-SE is the Bida Basin trend
                             (Jimoh et al. 2021, p. 110) and runs parallel to
                             NGSA flight lines (135 deg), NE-SW runs across them: isolates line direction
  geometry the fault trace passes through the origin; the upthrown side lies to the right of the strike
           direction. Bodies extend 5,000 km (as in the SPI validation, where 5,000 km brought the far-edge
           effect down to 0.25% for the weakest case).
  rotation Harmonica prisms are axis-aligned, so each fault is modelled in a frame rotated with it, with the
           declination rotated by the same angle. The total-field anomaly is a scalar, so this is exact.
Field, survey, susceptibility (0.05 SI) and induced-only magnetisation are identical to M1 and M2.
"""
import json

import matplotlib.pyplot as plt
import numpy as np

from camde import core
from camde.itakpe.paths import DATA

F, INC, DEC = core.reference_field()
CHI, Z1, Z2, L, H = 0.05, 1000.0, 3500.0, 5_000_000.0, core.SURVEY["terrain_clearance_m"]
STRIKES = {"N-S": 0.0, "NE-SW": 45.0, "E-W": 90.0, "NW-SE": 135.0}
HALF_WIDTH = 14_000.0
BLOCK_LOCAL = np.array([[0.0, L, -L, L, -Z2, -Z1]])      # x' across strike (upthrown side > 0), y' along strike


def to_local(e, n, azimuth):
    """Coordinates across (x') and along (y') a fault striking at `azimuth` degrees from north."""
    t = np.radians(azimuth)
    return e * np.cos(t) - n * np.sin(t), e * np.sin(t) + n * np.cos(t)


def forward(azimuth):
    d_local = DEC - azimuth
    mvec, _ = core.induced_magnetization(CHI, F, INC, d_local)
    mag = tuple(np.atleast_1d(c) for c in mvec)

    def f(e, n, u):
        xl, yl = to_local(e, n, azimuth)
        return core.total_field_anomaly((xl, yl, u), BLOCK_LOCAL, mag, INC, d_local)
    return f


def distance_to_trace(e, n, azimuth):
    return np.abs(to_local(e, n, azimuth)[0])


# Theory (Salem et al. 2014, eq. 5) for exact 2D data: contact-model SPI depth below the sensor
SPI_CONTACT_THEORY_BELOW_GROUND = 1.0 / (1.0 / (Z1 + H) + 1.0 / (Z2 + H)) - H

if __name__ == "__main__":
    line_id, kind, (e, n, u) = core.survey_points(HALF_WIDTH)
    store = {"line_id": line_id, "is_tie": kind, "easting_m": e, "northing_m": n, "height_m": u}
    truth = {"model": "M3", "case": "CAMDE-Itakpe", "depth_frame": "every depth is below ground unless the key says below_sensor",
             "what_it_tests": "Contact geometry and structural index choice",
             "field": {"total_nT": F, "inclination_deg": INC, "declination_deg": DEC, "epoch": 2025.0},
             "susceptibility_SI": CHI, "sensor_height_above_ground_m": H,
             "basement_depth_upthrown_m": Z1, "basement_depth_downthrown_m": Z2,
             "fault": "vertical, through the origin; upthrown side to the right of the strike direction",
             "scoring_truth": "depth to the top of the step, 1,000 m, for solutions within 1,000 m of the trace",
             "theory_spi_contact_depth_below_ground_m": SPI_CONTACT_THEORY_BELOW_GROUND,
             "strikes": {}}
    print(f"Survey: {len(e):,} samples. I = {INC:.2f}, D = {DEC:.2f}. "
          f"Theory, SPI contact model on exact data: {SPI_CONTACT_THEORY_BELOW_GROUND:.0f} m below ground\n")
    for name, az in STRIKES.items():
        t = forward(az)(e, n, u)
        store[f"tfa_{name}"] = t
        truth["strikes"][name] = {"azimuth_deg": az, "local_declination_deg": DEC - az,
                                  "field_angle_to_strike_deg": abs(((DEC - az) + 90) % 180 - 90),
                                  "peak_to_peak_nT": float(t.max() - t.min())}
        print(f"{name:<6} azimuth {az:>5.0f}: field {truth['strikes'][name]['field_angle_to_strike_deg']:4.1f} deg "
              f"from strike, anomaly {t.min():7.2f} to {t.max():6.2f} nT")
    np.savez_compressed(f"{DATA}/m3_survey.npz", **store)
    json.dump(truth, open(f"{DATA}/m3_truth.json", "w"), indent=1)

    import verde as vd
    ge, gn = vd.grid_coordinates((-HALF_WIDTH, HALF_WIDTH, -HALF_WIDTH, HALF_WIDTH), spacing=100)
    fig, axes = plt.subplots(1, 4, figsize=(20, 5.2))
    for ax, (name, az) in zip(axes, STRIKES.items()):
        g = forward(az)(ge, gn, np.full_like(ge, H))
        lim = np.abs(g).max()
        im = ax.pcolormesh(ge / 1000, gn / 1000, g, cmap="RdBu_r", vmin=-lim, vmax=lim, shading="auto")
        t = np.radians(az)
        s = np.array([-14, 14])
        ax.plot(s * np.sin(t), s * np.cos(t), "k--", lw=1.2, label="fault trace")
        ax.set_xlim(-12, 12); ax.set_ylim(-12, 12); ax.set_aspect("equal")
        ax.set_title(f"M3, strike {name}\nfield {truth['strikes'][name]['field_angle_to_strike_deg']:.0f} deg from strike")
        ax.set_xlabel("Easting (km)"); ax.set_ylabel("Northing (km)")
        plt.colorbar(im, ax=ax, label="nT", shrink=0.75)
    axes[0].legend(loc="lower left", fontsize=8)
    fig.tight_layout(); fig.savefig(f"{DATA}/m3_anomaly.png", dpi=130)
