"""Validate Euler SI 0 (Reid et al. 1990 offset form, baselines.euler_si0) before it is used on M3.

1. Solver conventions: our general least-squares solver (baselines.euler_system) must reproduce Harmonica's
   EulerDeconvolution for SI 1, 2 and 3 on the same windows, location and uncertainty, so that the 15%
   acceptance rule means the same thing for SI 0 as for the other indices.
2. Exact contacts: a 2D vertical contact of infinite depth extent (bodies 5,000 km), top 1,000 m below the
   sensor, at the Itakpe inclination (east-west strike) and at the pole (north-south strike). Every 2.5 km
   window over the contact must return the true depth with SI 0.
   On a perfectly 2D source the along-strike position is undetermined (the normal matrix has a zero
   eigenvalue: Mushayandebvu et al. 2004, Geophysics 69(2) 489-496), so the standard "solution inside its
   window" test rejects these solutions. That is standard Euler's behaviour, reported, not fixed here.
"""
import json

import harmonica as hm
import numpy as np
import verde as vd

from camde import baselines, checks, core
from camde.itakpe.paths import DATA, VALIDATION

t1 = json.load(open(f"{DATA}/m1_truth.json"))
inc, dec, F = t1["field"]["inclination_deg"], t1["field"]["declination_deg"], t1["field"]["total_nT"]

# 1. Solver conventions against Harmonica, on M1 exact data, every 2.5 km window
e, n = vd.grid_coordinates((-10_000, 10_000, -10_000, 10_000), spacing=125.0)
u = np.full_like(e, core.SURVEY["terrain_clearance_m"])
mvec, _ = core.induced_magnetization(0.05, F, inc, dec)
mag = tuple(np.atleast_1d(c) for c in mvec)
fwd = lambda x, y, z: core.total_field_anomaly((x, y, z), np.array([t1["prism_wesnbt_m"]]), mag, inc, dec)
f = baselines.exact_derivatives(fwd, e, n, u)
worst_loc, worst_sd = 0.0, 0.0
for si in [1, 2, 3]:
    for i in range(30, 130, 10):
        for j in range(30, 130, 10):
            s = (slice(i, i + 20), slice(j, j + 20))
            eu = hm.EulerDeconvolution(structural_index=si)
            eu.fit((e[s], n[s], u[s]), (f["field"][s], f["de"][s], f["dn"][s], f["du"][s]))
            p, cov, _ = baselines.euler_system(e[s], n[s], u[s], f["de"][s], f["dn"][s], f["du"][s], f["field"][s], si)
            worst_loc = np.maximum(worst_loc, np.abs(np.array(eu.location_) - p[:3]).max())
            worst_sd = np.maximum(worst_sd, abs(np.sqrt(abs(eu.covariance_[2, 2])) - np.sqrt(abs(cov[2, 2]))))
print(f"1. Our solver vs Harmonica, SI 1-3, 300 windows: max location difference {worst_loc:.2e} m, "
      f"max depth-uncertainty difference {worst_sd:.2e} m")

# 2. Exact contacts with SI 0
e, n = vd.grid_coordinates((-5000, 5000, -5000, 5000), spacing=125.0)
u = np.zeros_like(e)
L, Z = 5_000_000.0, 1000.0
rows = []
print("2. Exact 2D contact, top 1,000 m below the sensor, windowed Euler SI 0 (2.5 km windows):")
for label, prism, (i, d) in [("E-W strike, I = -10.44", [-L, L, 0, L, -L, -Z], (inc, dec)),
                             ("N-S strike, pole", [0, L, -L, L, -L, -Z], (90.0, 0.0))]:
    mv, _ = core.induced_magnetization(0.05, F, i, d)
    mg = tuple(np.atleast_1d(c) for c in mv)
    fw = lambda x, y, z: core.total_field_anomaly((x, y, z), np.array([prism]), mg, i, d)
    f = baselines.exact_derivatives(fw, e, n, u)
    deps, across, along = [], [], []
    for i in range(0, 62, 10):
        for j in range(0, 62, 10):
            sl = (slice(i, i + 20), slice(j, j + 20))
            ce, cn = e[sl].mean(), n[sl].mean()
            if (abs(cn) if label.startswith("E-W") else abs(ce)) > 1000:
                continue                                   # windows over the contact only
            x0, y0, z0, sd = baselines.euler_si0(e[sl], n[sl], u[sl], f["de"][sl], f["dn"][sl], f["du"][sl])
            deps.append(-z0)
            across.append(abs(y0) if label.startswith("E-W") else abs(x0))
            along.append(abs(x0 - ce) if label.startswith("E-W") else abs(y0 - cn))
    deps = np.array(deps)
    accepted = baselines.windowed_euler(f, e, n, u, 0, 20, 10, 125.0, 4000)
    rows.append({"case": label, "windows_over_contact": len(deps), "median_depth_m": float(np.median(deps)),
                 "max_abs_depth_error_pct": float(100 * np.abs(deps - Z).max() / Z),
                 "max_across_strike_error_m": float(max(across)), "median_along_strike_offset_m": float(np.median(along)),
                 "accepted_by_standard_window_test": int(len(accepted))})
    print(f"   {label:<24} {len(deps)} windows over the contact: depth median {np.median(deps):7.1f} m, worst "
          f"{100 * np.abs(deps - Z).max() / Z:.2f}%; across-strike error <= {max(across):.1f} m; along-strike "
          f"offset median {np.median(along) / 1000:.0f} km -> {len(accepted)} pass the window test")
json.dump({"solver_vs_harmonica": {"max_location_diff_m": worst_loc, "max_sd_diff_m": worst_sd},
           "exact_contacts": rows}, open(f"{VALIDATION}/euler_si0_validation.json", "w"), indent=1)

checks.finish([checks.at_most("Solver vs Harmonica, location", worst_loc, checks.SAME_M, "m"),
               checks.at_most("Solver vs Harmonica, depth uncertainty", worst_sd, checks.SAME_M, "m")]
              + [checks.at_most(f"SI 0 contact, {r['case']}, worst depth error", r["max_abs_depth_error_pct"],
                                checks.DEPTH_PCT, "%") for r in rows])
