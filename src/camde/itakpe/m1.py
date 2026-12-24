"""CAMDE-Itakpe, model M1: a single isolated vertical prism. The control case.

Writes the flight-line data, the ground truth and a figure to cases/itakpe/data/.
Run, from the repository root: python -m camde.itakpe.m1
"""
import json
import platform

import harmonica as hm
import matplotlib.pyplot as plt
import numpy as np
import verde as vd

from camde import core
from camde.itakpe.paths import DATA

# ---- Model definition: the truth, chosen by construction ---------------------------------
DEPTH_TO_TOP_M = 1200.0        # below ground
DEPTH_TO_BOTTOM_M = 5000.0
HALF_SIDE_M = 500.0            # 1 km x 1 km in plan
SUSCEPTIBILITY_SI = 0.05       # magnetite-bearing rock; low enough that self-demagnetisation is negligible

prism = np.array([[-HALF_SIDE_M, HALF_SIDE_M, -HALF_SIDE_M, HALF_SIDE_M,
                   -DEPTH_TO_BOTTOM_M, -DEPTH_TO_TOP_M]])   # west, east, south, north, bottom, top

F, inc, dec = core.reference_field()
mvec, m_intensity = core.induced_magnetization(SUSCEPTIBILITY_SI, F, inc, dec)
magnetization = tuple(np.atleast_1d(c) for c in mvec)

# ---- Survey at NGSA specification and forward model ----------------------------------------
line_id, kind, coords = core.survey_points(half_width_m=10_000.0)
tfa = core.total_field_anomaly(coords, prism, magnetization, inc, dec)

# ---- Write data and truth -----------------------------------------------------------------
np.savetxt(f"{DATA}/m1_survey.csv",
           np.column_stack([line_id, kind == "tie", coords[0], coords[1], coords[2], tfa]),
           delimiter=",", fmt=["%d", "%d", "%.3f", "%.3f", "%.3f", "%.6f"],
           header="line_id,is_tie,easting_m,northing_m,height_m,tfa_nT", comments="")

truth = {
    "project": "CAMDE", "case": "CAMDE-Itakpe", "model": "M1",
    "depth_frame": "every depth is below ground unless the key says below_sensor",
    "description": "Single isolated vertical prism, induced magnetisation only",
    "prism_wesnbt_m": prism[0].tolist(),
    "depth_to_top_below_ground_m": DEPTH_TO_TOP_M,
    "depth_to_top_below_sensor_m": DEPTH_TO_TOP_M + core.SURVEY["terrain_clearance_m"],
    "depth_to_bottom_below_ground_m": DEPTH_TO_BOTTOM_M,
    "susceptibility_SI": SUSCEPTIBILITY_SI,
    "magnetization_A_per_m": m_intensity,
    "field": {"total_nT": F, "inclination_deg": inc, "declination_deg": dec, **core.REFERENCE},
    "survey": core.SURVEY,
    "n_samples": int(len(tfa)),
    "software": {"python": platform.python_version(), "harmonica": hm.__version__,
                 "numpy": np.__version__},
}
with open(f"{DATA}/m1_truth.json", "w") as f:
    json.dump(truth, f, indent=2)

# ---- Figure: gridded map for display, flight lines overlaid, centre-line profile ----------
region = (-10_000, 10_000, -10_000, 10_000)
grid_coords = vd.grid_coordinates(region, spacing=100, extra_coords=core.SURVEY["terrain_clearance_m"])
grid_tfa = core.total_field_anomaly(grid_coords, prism, magnetization, inc, dec)

centre = (line_id == line_id[kind == "flight"][np.argmin(np.hypot(coords[0], coords[1])[kind == "flight"])])
dist = (coords[0][centre] - coords[0][centre][0]) * np.sin(np.radians(135)) \
     + (coords[1][centre] - coords[1][centre][0]) * np.cos(np.radians(135))
dist = dist - dist[np.argmin(np.hypot(coords[0][centre], coords[1][centre]))]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6), gridspec_kw={"width_ratios": [1, 1.15]})
lim = np.abs(grid_tfa).max()
im = ax1.pcolormesh(grid_coords[0] / 1000, grid_coords[1] / 1000, grid_tfa, cmap="RdBu_r",
                    vmin=-lim, vmax=lim, shading="auto")
for lid in np.unique(line_id[kind == "flight"])[::2]:
    sel = line_id == lid
    ax1.plot(coords[0][sel] / 1000, coords[1][sel] / 1000, color="k", lw=0.25, alpha=0.35)
ax1.plot(coords[0][centre] / 1000, coords[1][centre] / 1000, color="k", lw=1.4, label="Profile line")
ax1.add_patch(plt.Rectangle((-0.5, -0.5), 1, 1, fill=False, ec="gold", lw=2, label="Prism outline"))
ax1.set_aspect("equal"); ax1.set_xlabel("Easting (km)"); ax1.set_ylabel("Northing (km)")
ax1.set_title(f"M1 total-field anomaly at 80 m clearance\nI = {inc:.2f}°, D = {dec:.2f}°, F = {F:.0f} nT (IGRF-14, Itakpe)")
ax1.legend(loc="lower left", fontsize=8)
plt.colorbar(im, ax=ax1, label="nT", shrink=0.8)

ax2.plot(dist / 1000, tfa[centre], color="#1F3864", lw=1.6)
ax2.axhline(0, color="grey", lw=0.6)
ax2.axvspan(-0.5 * np.sqrt(2), 0.5 * np.sqrt(2), color="gold", alpha=0.18, label="Prism (along the diagonal)")
ax2.set_xlabel("Distance along profile, NW to SE (km)"); ax2.set_ylabel("Total-field anomaly (nT)")
ax2.set_title(f"Profile over the prism. True depth to top: {DEPTH_TO_TOP_M:.0f} m below ground")
ax2.legend(fontsize=8); ax2.grid(alpha=0.25)
fig.tight_layout()
fig.savefig(f"{DATA}/m1_anomaly.png", dpi=150)

print(f"Field: F={F:.1f} nT  I={inc:.2f}  D={dec:.2f}")
print(f"Magnetisation: {m_intensity:.3f} A/m")
print(f"Survey samples: {len(tfa):,}  flight lines: {len(np.unique(line_id[kind=='flight']))}  tie lines: {len(np.unique(line_id[kind=='tie']))}")
print(f"Anomaly range on survey: {tfa.min():.2f} to {tfa.max():.2f} nT")
print(f"Value at the sample nearest the prism centre: {tfa[np.argmin(np.hypot(coords[0], coords[1]))]:.2f} nT")
