"""The figure at the top of the README: one simulated survey, one buried body, and the depths two methods give.

Reads the truth and the stored scores of model M1 and writes assets/overview_light.png and overview_dark.png.
Run from the repository root:  python scripts/figures/overview.py
"""
import json

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.font_manager import get_font_names
import numpy as np
import verde as vd

from camde import core
from camde.scoring import TOLERANCE
from camde.itakpe.paths import BASELINES, DATA

# Page colour, text, second text, grid lines, below the true top, blue (negative, or within the tolerance), red (positive)
THEMES = {"light": ("#ffffff", "#16191f", "#57606a", "#e4e7ec", "#f3f4f7", "#1f5fd0", "#c8453a"),
          "dark": ("#0d1117", "#f0f6fc", "#9198a1", "#262c36", "#141a22", "#6ea8fe", "#ff8f82")}
FONT = next((name for name in ("Inter", "Helvetica", "Arial") if name in get_font_names()), "DejaVu Sans")
truth = json.load(open(f"{DATA}/m1_truth.json"))
scores = json.load(open(f"{BASELINES}/m1_scores.json"))
TOP = truth["depth_to_top_below_ground_m"]

euler = [(f"Euler\nindex {n}", scores["euler"][f"realistic|SI{n}|2.5km"]["estimate_m"]) for n in (1, 2, 3)]
spi = [(f"SPI\n{name}", scores["spi"]["realistic TMI"][key]["estimate_m"])
       for name, key in (("contact", "contact"), ("thin sheet", "thin sheet"), ("cylinder", "horizontal cylinder"))]
estimates = euler + spi

# The simulated anomaly at flying height
field = truth["field"]
prism = np.array([truth["prism_wesnbt_m"]])
mvec, _ = core.induced_magnetization(truth["susceptibility_SI"], field["total_nT"], field["inclination_deg"],
                                     field["declination_deg"])
grid = vd.grid_coordinates((-5000, 5000, -5000, 5000), spacing=50, extra_coords=core.SURVEY["terrain_clearance_m"])
anomaly = core.total_field_anomaly(grid, prism, tuple(np.atleast_1d(c) for c in mvec), field["inclination_deg"],
                                   field["declination_deg"])
limit = np.abs(anomaly).max()


def draw(theme):
    page, ink, muted, line, below, blue, red = THEMES[theme]
    plt.rcParams.update({"font.family": FONT, "font.size": 10, "text.color": ink, "axes.labelcolor": muted,
                         "xtick.color": muted, "ytick.color": muted, "axes.edgecolor": line, "axes.facecolor": page})
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 5.2), gridspec_kw={"width_ratios": [1, 1.75], "wspace": 0.24})

    # Left: the simulated anomaly, with contours every 5 nT and the outline of the body
    colours = LinearSegmentedColormap.from_list("anomaly", [blue, page, red])
    im = a.pcolormesh(grid[0] / 1000, grid[1] / 1000, anomaly, cmap=colours, vmin=-limit, vmax=limit, shading="auto",
                      rasterized=True)
    for levels, colour in ((np.arange(-30, 0, 5), blue), (np.arange(5, 10, 5), red)):
        a.contour(grid[0] / 1000, grid[1] / 1000, anomaly, levels=levels, colors=colour, linewidths=0.8,
                  linestyles="solid", alpha=0.8)
    w, e, s, n = (v / 1000 for v in truth["prism_wesnbt_m"][:4])
    a.add_patch(plt.Rectangle((w, s), e - w, n - s, fill=False, ec=ink, lw=1.6, zorder=5))
    a.annotate("buried body\n(from above)", (e, n), (1.95, 2.6), color=ink, fontsize=9.5,
               arrowprops={"arrowstyle": "-", "color": ink, "lw": 0.8})
    a.set_aspect("equal", anchor="N"); a.set_xlabel("Easting (km)"); a.set_ylabel("Northing (km)")
    a.set_title("What the survey sees", loc="left", fontsize=13, fontweight="semibold", pad=10)
    a.tick_params(length=0)
    bar = fig.colorbar(im, ax=a, orientation="horizontal", shrink=0.8, pad=0.13, aspect=36)
    bar.set_label("Magnetic anomaly (nT)"); bar.outline.set_visible(False); bar.ax.tick_params(length=0)

    # Right: the depth each setting gives, drawn like a borehole from the surface
    x = np.arange(len(estimates))
    b.axhspan(TOP, 2300, color=below, zorder=0)
    b.axhspan(TOP * (1 - TOLERANCE), TOP * (1 + TOLERANCE), color=blue, alpha=0.14, lw=0, zorder=1)
    b.axhline(TOP, color=ink, lw=1.6, zorder=2)
    for i, (_, depth) in enumerate(estimates):
        inside = abs(depth - TOP) <= TOLERANCE * TOP
        colour = blue if inside else muted
        b.plot([i, i], [0, depth], color=colour, lw=2, solid_capstyle="round", zorder=3)
        b.plot(i, depth, "o", ms=9, color=colour, mec=page, mew=1.6, zorder=4)
        b.annotate(f"{depth:,.0f} m", (i, depth), (10, 0), textcoords="offset points", va="center", fontsize=10,
                   fontweight="bold" if inside else "normal", color=ink, zorder=5)
    right = len(estimates) - 0.06
    b.text(right, TOP, f"True top\n{TOP:,.0f} m", va="center", fontsize=10, fontweight="bold")
    b.text(right, TOP * (1 - TOLERANCE) - 15, "Blue band:\nwithin 15%", va="bottom", fontsize=9, color=muted)
    b.set_xlim(-0.5, len(estimates) - 0.1); b.set_ylim(2150, 0)
    b.set_xticks(x, [name for name, _ in estimates], fontsize=10, color=ink); b.tick_params(length=0)
    b.set_ylabel("Depth below ground (m)"); b.yaxis.set_major_formatter(lambda v, _: f"{v:,.0f}")
    b.grid(axis="y", color=line, lw=0.8); b.set_axisbelow(True)
    for side in ("top", "right", "bottom", "left"):
        b.spines[side].set_visible(False); a.spines[side].set_visible(False)
    b.set_title("How deep the methods say it is", loc="left", fontsize=13, fontweight="semibold", pad=10)
    fig.savefig(f"assets/overview_{theme}.png", dpi=160, bbox_inches="tight", facecolor=page)
    plt.close(fig)


for name in THEMES:
    draw(name)
print("wrote assets/overview_light.png and overview_dark.png; settings within the band:",
      [name.replace("\n", " ") for name, d in estimates if abs(d - TOP) <= TOLERANCE * TOP])
