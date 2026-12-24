"""Euler and SPI on CAMDE-Itakpe M1, one isolated body, under the rules in force (docs/protocol.md).

  pipelines   control (exact field, exact derivatives) and realistic (survey lines, block median, minimum curvature:
              src/camde/gridding.py), so that an error can be traced to the method or to the processing
  Euler       total-field anomaly, not reduced to the pole; structural index (SI) 1, 2 and 3, every result kept; the
              frozen 2.5 km window and three more (1.75, 3.5 and 4.5 km) to show what the window size does
  SPI         four inputs: the anomaly (TMI) from both pipelines; the body forward-modelled with a vertical field
              (control ideal RTP); and the realistic grid reduced to the pole by FFT with Harmonica (realistic FFT RTP)
  scoring     camde.scoring (rule v2, post hoc): Euler, the median of the solutions in the body's zone; SPI, the
              strongest accepted crest in it. Solutions more than 7.5 km from the centre are left out

Until 23 Dec 2026 M1 was scored by three scripts that also carried earlier rules. Their results are kept in
cases/itakpe/archive/earlier_scoring_rules/.

Run: python scripts/baselines/score_m1.py
"""
import json

import harmonica as hm
import matplotlib.pyplot as plt
import numpy as np
import verde as vd
import xrft

from camde import baselines, core, gridding, scoring
from camde.itakpe import sources
from camde.itakpe.paths import BASELINES, DATA

truth = json.load(open(f"{DATA}/m1_truth.json"))
body = sources.m1()
TOP = body["prism"].true_top_m
CENTROID = (TOP + truth["depth_to_bottom_below_ground_m"]) / 2
F, inc, dec = truth["field"]["total_nT"], truth["field"]["inclination_deg"], truth["field"]["declination_deg"]
prism = np.array([truth["prism_wesnbt_m"]])
H, SPACING, HALF_WIDTH, AREA = core.SURVEY["terrain_clearance_m"], 125.0, 10_000, 7_500
SIS, WINDOWS, FROZEN_WINDOW = [1, 2, 3], [14, 20, 28, 36], 20                  # windows in cells, moved by half a window


def km(window):
    return window * SPACING / 1000


def inside(x, y):
    return (np.abs(x) <= AREA) & (np.abs(y) <= AREA)


e, n = vd.grid_coordinates((-HALF_WIDTH, HALF_WIDTH, -HALF_WIDTH, HALF_WIDTH), spacing=SPACING)
u = np.full_like(e, H)


def forward(inclination, declination):
    mvec, _ = core.induced_magnetization(truth["susceptibility_SI"], F, inclination, declination)
    mag = tuple(np.atleast_1d(c) for c in mvec)
    return lambda x, y, z: core.total_field_anomaly((x, y, z), prism, mag, inclination, declination)


def result(solutions, estimate, zone):
    """What is stored for one method and setting. solutions: easting, northing, depth below ground."""
    missed, stray = estimate is None, solutions[~zone, 2]
    return {"accepted": len(solutions), "in_zone": int(zone.sum()), "missed": missed, "estimate_m": estimate,
            "error_m": None if missed else estimate - TOP,
            "error_pct": None if missed else 100 * (estimate - TOP) / TOP,
            "spurious": len(stray), "spurious_median_m": float(np.median(stray)) if len(stray) else None}


def text(r):
    return "missed" if r["missed"] else f"{r['estimate_m']:,.0f} m ({r['error_pct']:+.0f}%)"


# ---- The two pipelines -------------------------------------------------------------------------------------------
tmi, pole = forward(inc, dec), forward(90.0, 0.0)
control = baselines.exact_derivatives(tmi, e, n, u)
d = np.loadtxt(f"{DATA}/m1_survey.csv", delimiter=",", skiprows=1)
grid = gridding.grid_survey(d[:, 2], d[:, 3], d[:, 5], e, n)
realistic = gridding.realistic_fields(grid)
pad = {"easting": grid.easting.size // 3, "northing": grid.northing.size // 3}
reduced = xrft.unpad(hm.reduction_to_pole(xrft.pad(grid, pad), inc, dec), pad)
reduced = gridding.realistic_fields(reduced.assign_coords(easting=grid.easting, northing=grid.northing))
print(f"M1. True top {TOP:,.0f} m, centroid {CENTROID:,.0f} m. Every depth is below ground. "
      f"Largest gridding error: {np.abs(realistic['field'] - control['field']).max():.3f} nT")

# ---- Euler -------------------------------------------------------------------------------------------------------
euler, solutions = {}, {}
print("\nEuler: estimate (error), by window size")
print(f"{'pipeline':<11}{'SI':>3}" + "".join(f"{f'{km(w):g} km':>18}" for w in WINDOWS))
for pipe, fields in [("control", control), ("realistic", realistic)]:
    for si in SIS:
        row = []
        for w in WINDOWS:
            s = baselines.windowed_euler(fields, e, n, u, si, w, w // 2, SPACING, AREA)
            s = s[inside(s[:, 0], s[:, 1])]
            zone = scoring.zones(s[:, 0], s[:, 1], body)["prism"]
            r = result(s, scoring.euler_estimate(s, zone), zone)
            euler[f"{pipe}|SI{si}|{km(w):g}km"] = {"pipeline": pipe, "si": si, "window_km": km(w),
                                                  "frozen_window": w == FROZEN_WINDOW, **r}
            solutions[(pipe, si, w)] = s
            row.append(text(r))
        print(f"{pipe:<11}{si:>3}" + "".join(f"{cell:>18}" for cell in row))

# ---- SPI ---------------------------------------------------------------------------------------------------------
inputs = {"control TMI": baselines.local_wavenumber_exact(tmi, e, n, u),
          "control ideal RTP": baselines.local_wavenumber_exact(pole, e, n, u),
          "realistic TMI": baselines.local_wavenumber_grid(realistic, SPACING),
          "realistic FFT RTP": baselines.local_wavenumber_grid(reduced, SPACING)}
spi, crests = {}, {}
print("\nSPI: estimate (error), by source model")
print(f"{'input':<19}" + "".join(f"{model:>22}" for model in baselines.SPI_MODELS))
for name, k in inputs.items():
    spi[name], row = {}, []
    for model, s in baselines.spi_solutions(k, e, n, mask=inside(e, n)).items():
        s = s[inside(s[:, 0], s[:, 1])]                   # a fitted crest can lie up to two node steps from its node
        zone = scoring.zones(s[:, 0], s[:, 1], body)["prism"]
        best = scoring.spi_estimate(s, zone, H)
        crests[(name, model)] = s
        r = result(np.column_stack([s[:, :2], s[:, 2] - H]), best["estimate_m"], zone)
        spi[name][model] = {**r, "estimate_below_sensor_m": best["estimate_below_sensor_m"],
                            "crest_easting_northing_m": best["crest_easting_northing_m"],
                            "crest_rel_se": best["crest_rel_se"], "crest_k_per_km": best["crest_k_per_km"]}
        row.append(text(r))
    print(f"{name:<19}" + "".join(f"{cell:>22}" for cell in row))

# ---- The two methods under the same source model (SPI n = SI + 1), realistic pipeline ----------------------------
pairs = []
print("\nSame source model, realistic pipeline, 2.5 km window, anomaly not reduced to the pole:")
for si, model in [(1, "thin sheet"), (2, "horizontal cylinder")]:
    a, b = euler[f"realistic|SI{si}|2.5km"], spi["realistic TMI"][model]
    gap = b["estimate_m"] - a["estimate_m"]
    pairs.append({"euler_si": si, "spi_model": model, "euler_m": a["estimate_m"], "spi_m": b["estimate_m"],
                  "difference_m": gap, "difference_pct_of_true_top": 100 * gap / TOP,
                  "euler_error_m": a["error_m"], "spi_error_m": b["error_m"]})
    print(f"  Euler SI {si} {a['estimate_m']:,.0f} m, SPI {model} {b['estimate_m']:,.0f} m: "
          f"{gap:+,.0f} m apart ({100 * gap / TOP:+.0f}% of the true top)")

json.dump({"model": "M1", "case": "CAMDE-Itakpe", "rules": __doc__,
           "depth_frame": "every depth is below ground unless the key says below_sensor", "true_top_m": TOP,
           "euler": euler, "spi": spi, "euler_vs_spi": pairs}, open(f"{BASELINES}/m1_scores.json", "w"), indent=1)


# ---- Figures -----------------------------------------------------------------------------------------------------
def finish_map(ax):
    ax.add_patch(plt.Rectangle((-0.5, -0.5), 1, 1, fill=False, ec="gold", lw=2))
    ax.set_xlim(-6, 6); ax.set_ylim(-6, 6); ax.set_aspect("equal")
    ax.set_xlabel("Easting (km)"); ax.set_ylabel("Northing (km)"); ax.legend(loc="lower left", fontsize=8)


# Euler
colours = {1: "#2E7D32", 2: "#1F3864", 3: "#C55A11"}
fig, (a1, a2) = plt.subplots(1, 2, figsize=(14, 6), gridspec_kw={"width_ratios": [1, 1.15]})
lim = np.abs(realistic["field"]).max()
im = a1.pcolormesh(e / 1000, n / 1000, realistic["field"], cmap="RdBu_r", vmin=-lim, vmax=lim, shading="auto")
for si in SIS:
    s = solutions[("realistic", si, FROZEN_WINDOW)]
    a1.scatter(s[:, 0] / 1000, s[:, 1] / 1000, s=24, color=colours[si], ec="white", lw=0.4, label=f"SI {si}")
a1.set_title("Accepted Euler solutions, realistic pipeline, 2.5 km window\n(gold square: true outline)")
plt.colorbar(im, ax=a1, label="nT", shrink=0.8)
finish_map(a1)
for si in SIS:
    for pipe, style, face in [("control", "-", colours[si]), ("realistic", "--", "white")]:
        y = [euler[f"{pipe}|SI{si}|{km(w):g}km"]["estimate_m"] for w in WINDOWS]
        a2.plot([km(w) for w in WINDOWS], [np.nan if v is None else v for v in y], style, marker="o", ms=7, lw=1.8,
                color=colours[si], mfc=face, mew=1.5, label=f"SI {si}, {pipe}")
a2.axhline(TOP, color="black", lw=1.4)
a2.text(4.6, TOP - 25, f"true top, {TOP:,.0f} m", va="bottom", fontsize=9)
a2.axhline(CENTROID, color="grey", lw=1.2, ls=":")
a2.text(4.6, CENTROID - 25, f"centroid, {CENTROID:,.0f} m", va="bottom", fontsize=9, color="grey")
a2.set_xlim(1.5, 5.4); a2.invert_yaxis(); a2.grid(alpha=0.25)
a2.set_xlabel("Euler window size (km)"); a2.set_ylabel("Estimated depth below ground (m)")
a2.set_title("Euler estimate by window size and structural index\n(solid: control pipeline; dashed: realistic pipeline)")
a2.legend(fontsize=8, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.13))
fig.tight_layout(); fig.savefig(f"{BASELINES}/m1_euler.png", dpi=150, bbox_inches="tight")

# SPI
fig, (a1, a2) = plt.subplots(1, 2, figsize=(15, 6.2), gridspec_kw={"width_ratios": [1, 1.25]})
k = inputs["realistic TMI"]
view = (np.abs(e) <= 6000) & (np.abs(n) <= 6000)
im = a1.pcolormesh(e / 1000, n / 1000, k * 1000, cmap="viridis", shading="auto",
                   vmax=np.percentile(k[view], 99.5) * 1000)                    # colour clipped for display only
s, best = crests[("realistic TMI", "thin sheet")], spi["realistic TMI"]["thin sheet"]["crest_easting_northing_m"]
a1.scatter(s[:, 0] / 1000, s[:, 1] / 1000, s=30, color="white", ec="black", lw=0.6, label="accepted crest")
a1.scatter(best[0] / 1000, best[1] / 1000, marker="*", s=260, color="#C55A11", ec="white", lw=0.8,
           label="strongest crest in the zone: the estimate")
a1.set_title("Local wavenumber, realistic pipeline, thin-sheet model\n(gold square: true outline)")
plt.colorbar(im, ax=a1, label="1/km", shrink=0.8)
finish_map(a1)
model_colours = {"contact": "#2E7D32", "thin sheet": "#1F3864", "horizontal cylinder": "#C55A11"}
for y, name in enumerate(inputs):
    for model, colour in model_colours.items():
        x = spi[name][model]["estimate_m"]
        a2.scatter(np.nan if x is None else x, y, s=70, color=colour, zorder=3,
                   label=f"SPI {model}" if y == 0 else None)
for si, colour in {1: "#1F3864", 2: "#C55A11", 3: "#7F7F7F"}.items():          # same colour: same source model
    a2.scatter(euler[f"realistic|SI{si}|2.5km"]["estimate_m"], len(inputs), s=70, marker="D", color=colour, zorder=3,
               label=f"Euler SI {si}")
labels = [*inputs, "Euler, realistic, 2.5 km"]
a2.axvspan(TOP * (1 - scoring.TOLERANCE), TOP * (1 + scoring.TOLERANCE), color="black", alpha=0.07, lw=0)
a2.axvline(TOP, color="black", lw=1.4); a2.axvline(CENTROID, color="grey", lw=1.2, ls=":")
a2.text(TOP + 25, -0.72, f"true top\n{TOP:,.0f} m", fontsize=8)
a2.text(CENTROID + 25, -0.72, f"centroid\n{CENTROID:,.0f} m", fontsize=8, color="grey")
a2.set_yticks(range(len(labels)), labels); a2.set_ylim(len(labels) - 0.5, -1.1); a2.grid(alpha=0.25, axis="x")
a2.set_xlim(0, 3500); a2.set_xlabel("Estimated depth below ground (m); grey band: within 15% of the true top")
a2.set_title("SPI estimate by input and source model, with Euler for comparison")
a2.legend(fontsize=8, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.12))
fig.tight_layout(); fig.savefig(f"{BASELINES}/m1_spi.png", dpi=150, bbox_inches="tight")
