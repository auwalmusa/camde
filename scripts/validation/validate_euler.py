"""Validate the Euler pipeline on the two cases where theory gives an exact answer.

Euler's homogeneity equation is satisfied exactly by
  a point dipole (sphere):            structural index 3, depth to the CENTRE
  a semi-infinite vertical pipe:      structural index 2, depth to the TOP
(Thompson 1982; Reid et al. 1990; FitzGerald et al. 2004, Table 2.)

If baselines.windowed_euler recovers these depths, the routine is correct, and any bias it shows on
the finite M1 prism is a property of the source, not a bug. Uses the same window sizes, acceptance
rule and grid as scripts/baselines/score_m1.py, under the same Itakpe field.
"""
import json

import harmonica as hm
import matplotlib.pyplot as plt
import numpy as np
import verde as vd

from camde import baselines, checks, core
from camde.itakpe.paths import DATA, VALIDATION

truth = json.load(open(f"{DATA}/m1_truth.json"))
F, inc, dec = truth["field"]["total_nT"], truth["field"]["inclination_deg"], truth["field"]["declination_deg"]
H = core.SURVEY["terrain_clearance_m"]
SPACING, INNER, WINDOWS = 125.0, 7_500, [14, 20, 28, 36]
e, n = vd.grid_coordinates((-10_000, 10_000, -10_000, 10_000), spacing=SPACING)
u = np.full_like(e, H)
unit_m = np.array(hm.magnetic_angles_to_vec(1.0, inc, dec))

# Case A: point dipole, centre 2,000 m below ground, moment along the ambient field
DIPOLE_DEPTH = 2000.0
def dipole_tfa(x, y, z):
    b = hm.dipole_magnetic((x, y, z), (np.array([0.0]), np.array([0.0]), np.array([-DIPOLE_DEPTH])),
                           tuple(np.atleast_1d(c * 1e10) for c in unit_m), field="b")
    return hm.total_field_anomaly(b, inc, dec)

# Case B: semi-infinite vertical pipe, 20 m x 20 m, top 1,200 m below ground, bottom at 100 km
PIPE_TOP = 1200.0
pipe = np.array([[-10.0, 10.0, -10.0, 10.0, -100_000.0, -PIPE_TOP]])
pmag = tuple(np.atleast_1d(c * 1000.0) for c in unit_m)
def pipe_tfa(x, y, z):
    return core.total_field_anomaly((x, y, z), pipe, pmag, inc, dec)

cases = [("Point dipole (sphere)", dipole_tfa, 3, DIPOLE_DEPTH, "centre"),
         ("Semi-infinite vertical pipe", pipe_tfa, 2, PIPE_TOP, "top")]

criteria = []
fig, axes = plt.subplots(1, 2, figsize=(13, 5))
colors = {1: "#2E7D32", 2: "#1F3864", 3: "#C55A11"}
wkm = np.array(WINDOWS) * SPACING / 1000
for ax, (name, fwd, si_true, d_true, what) in zip(axes, cases):
    fields = baselines.exact_derivatives(fwd, e, n, u)
    print(f"\n{name}: exact answer {d_true:.0f} m to the {what}, theoretical SI {si_true}")
    print(f"  {'SI':>3} " + "".join(f"{w*SPACING/1000:>9.2f} km" for w in WINDOWS))
    for si in (1, 2, 3):
        meds = []
        for w in WINDOWS:
            s = baselines.windowed_euler(fields, e, n, u, si, w, w // 2, SPACING, INNER)
            meds.append(np.median(s[:, 2]) if len(s) else np.nan)
        tag = "  <- theory: exact" if si == si_true else ""
        if si == si_true:                                      # every window size must recover the depth
            criteria.append(checks.at_most(f"{name}, SI {si}, worst depth error over {len(meds)} window sizes",
                                           100 * np.max(np.abs(np.array(meds) - d_true)) / d_true, checks.DEPTH_PCT, "%"))
        print(f"  {si:>3} " + "".join(f"{m:>9.1f} m " if np.isfinite(m) else f"{'none':>11} " for m in meds)
              + f"  err {100*(np.nanmedian(meds)-d_true)/d_true:+.2f}%{tag}")
        ax.plot(wkm, meds, "o-", color=colors[si], lw=2.4 if si == si_true else 1.2,
                ms=8 if si == si_true else 5, label=f"SI {si}" + (" (theoretically exact)" if si == si_true else ""))
    ax.axhline(d_true, color="black", lw=1.2, ls="--", label=f"True depth to {what}, {d_true:,.0f} m")
    ax.invert_yaxis(); ax.set_xlabel("Euler window size (km)"); ax.set_ylabel("Median estimated depth below ground (m)")
    ax.set_title(name); ax.legend(fontsize=8); ax.grid(alpha=0.25)
fig.suptitle("Euler validation: on sources that obey Euler's equation exactly, the correct SI must recover the true depth", fontsize=11)
fig.tight_layout(); fig.savefig(f"{VALIDATION}/euler_validation.png", dpi=150)

checks.finish(criteria)
