"""Test of the SPI solution rule (baselines.spi_solutions, after the USGS LOCDEP procedure).

Nothing here tunes the rule. The 5 x 5 crest window, the fit of a 2D curve and the 15% standard error follow the
LOCDEP program (Phillips 1997) as described and used by Casto (2001, pp. 57 and 71); the 5-node fit, the offset h0 with
its test and the curves for the sheet and the cylinder are ours. The tests only check the rule, on cases that already
exist, before it is frozen for M3.
  A  exact 2D cases on a grid: every accepted solution must give the true depth
  B  M1: control (exact) vs realistic (survey, minimum-curvature grid), old rule vs new
  C  M2: the same comparison per source, rule v2 zones
"Noise-robust" means the realistic pipeline gives what exact data give.
"""
import json

import numpy as np
import verde as vd

from camde import baselines, checks, core, gridding, scoring
from camde.itakpe import m2, sources
from camde.itakpe.paths import ARCHIVE, DATA, VALIDATION

t1 = json.load(open(f"{DATA}/m1_truth.json"))
inc, dec, F = t1["field"]["inclination_deg"], t1["field"]["declination_deg"], t1["field"]["total_nT"]
CHI, H, SPACING = 0.05, core.SURVEY["terrain_clearance_m"], 125.0
MODELS = baselines.SPI_MODELS


def fwd_for(prisms, i, d):
    mvec, _ = core.induced_magnetization(CHI, F, i, d)
    mag = tuple(np.repeat(np.atleast_1d(c), len(prisms)) for c in mvec)
    return lambda x, y, z: core.total_field_anomaly((x, y, z), np.array(prisms, dtype=float), mag, i, d)


def asig(f):
    return np.sqrt(f["de"] ** 2 + f["dn"] ** 2 + f["du"] ** 2)


# ---- A: exact 2D cases on a grid ------------------------------------------------------------------
print("A. Exact 2D cases on a 125 m grid, depth 1,000 m below the sensor (bodies 5,000 km long)")
e, n = vd.grid_coordinates((-5000, 5000, -5000, 5000), spacing=SPACING)
u = np.zeros_like(e)
L, Z = 5_000_000.0, 1000.0
cases = {"contact": ([0, L, -L, L, -L, -Z], "contact"), "thin sheet": ([-10, 10, -L, L, -L, -Z], "thin sheet")}
resA = []
for name, (p_ns, model) in cases.items():
    for strike, (i, d) in [("E-W, I = -10.44", (inc, dec)), ("N-S, pole", (90.0, 0.0))]:
        p = p_ns if strike.startswith("N-S") else [p_ns[2], p_ns[3], p_ns[0], p_ns[1], p_ns[4], p_ns[5]]
        fwd = fwd_for([p], i, d)
        k = baselines.local_wavenumber_exact(fwd, e, n, u)
        sol = baselines.spi_solutions(k, e, n, models={model: MODELS[model]})[model]
        dep = sol[:, 2]
        resA.append({"body": name, "case": strike, "accepted": len(sol), "median_m": float(np.median(dep)),
                     "max_abs_error_pct": float(100 * np.abs(dep - Z).max() / Z)})
        print(f"   {name:<11} {strike:<16} {len(sol):>3} accepted, median {np.median(dep):7.1f} m, "
              f"worst error {100 * np.abs(dep - Z).max() / Z:.2f}%")

# ---- B: M1 -----------------------------------------------------------------------------------------
print("\nB. M1 (true top 1,200 m below ground). Depths below ground.")
e, n = vd.grid_coordinates((-10_000, 10_000, -10_000, 10_000), spacing=SPACING)
u = np.full_like(e, H)
prism = t1["prism_wesnbt_m"]
fwd = fwd_for([prism], inc, dec)
d1 = np.loadtxt(f"{DATA}/m1_survey.csv", delimiter=",", skiprows=1)
pipes = {"control": (baselines.exact_derivatives(fwd, e, n, u), baselines.local_wavenumber_exact(fwd, e, n, u))}
f = gridding.realistic_fields(gridding.grid_survey(d1[:, 2], d1[:, 3], d1[:, 5], e, n))
pipes["realistic"] = (f, baselines.local_wavenumber_grid(f, SPACING))
resB = {}
print(f"   {'pipeline':<10}{'old: level-4 peaks':>19}{'old median (contact)':>21}{'new: accepted':>15}"
      f"{'new median (contact)':>21}{'in zone':>8}{'strongest in zone, contact / sheet / cylinder':>48}")
for pipe, (fld, k) in pipes.items():
    a = asig(fld)
    region = (np.abs(e) <= 7500) & (np.abs(n) <= 7500) & (a >= 0.02 * a.max())
    old = baselines.blakely_simpson_peaks(k, 4) & region
    old_med = float(np.median(1 / k[old] - H))
    sols = baselines.spi_solutions(k, e, n, mask=region)
    row = {"old_peaks": int(old.sum()), "old_median_contact_m": old_med}
    strongest = []
    for model in MODELS:
        s = sols[model]
        best = scoring.spi_estimate(s, scoring.zones(s[:, 0], s[:, 1], sources.m1())["prism"], H)
        row[model] = {"accepted": len(s), "median_m": float(np.median(s[:, 2]) - H) if len(s) else None,
                      "in_zone": best["in_zone"], "strongest_in_zone_m": best["estimate_m"]}
        strongest.append(row[model]["strongest_in_zone_m"])
    resB[pipe] = row
    c = row["contact"]
    print(f"   {pipe:<10}{row['old_peaks']:>19}{old_med:>19.0f} m{c['accepted']:>15}{c['median_m']:>19.0f} m"
          f"{c['in_zone']:>8}" + "".join(f"{x:>14.0f} m" if x is not None else "        MISSED" for x in strongest))

# ---- C: M2 -----------------------------------------------------------------------------------------
print("\nC. M2, both sources present, rule v2 zones. Strongest accepted crest per source (thin-sheet model),")
print("   realistic minus control. Old rule (strongest level-4 peak) for comparison.")
old_scores = json.load(open(f"{ARCHIVE}/earlier_scoring_rules/m2_scores.json"))
oldrow = {(q["pipeline"], q["source"], q["d_over_z"]): q["together_m"] for q in old_scores["rows"]
          if q["rule"] == "v2" and q["method"] == "SPI thin sheet"}
e, n = vd.grid_coordinates((-14_000, 14_000, -14_000, 14_000), spacing=SPACING)
u = np.full_like(e, H)
d2 = np.load(f"{DATA}/m2_survey.npz")
resC = []
print(f"   {'d/z':>4}{'src':>4}{'control new':>13}{'realistic new':>15}{'diff new':>10}{'diff old':>10}"
      f"{'spurious accepted (real.)':>27}")
for r in m2.RATIOS:
    pa, pb, _ = m2.configuration(r)
    fwd = fwd_for([pa, pb], inc, dec)
    pp = {"control": (baselines.exact_derivatives(fwd, e, n, u), baselines.local_wavenumber_exact(fwd, e, n, u))}
    fr = gridding.realistic_fields(gridding.grid_survey(d2["easting_m"], d2["northing_m"],
                                                        d2[f"tfa_A_r{r}"] + d2[f"tfa_B_r{r}"], e, n))
    pp["realistic"] = (fr, baselines.local_wavenumber_grid(fr, SPACING))
    est, spur = {}, {}
    for pipe, (fld, k) in pp.items():
        a = asig(fld)
        region = (np.abs(e) <= 11_000) & (np.abs(n) <= 11_000) & (a >= 0.02 * a.max())
        s = baselines.spi_solutions(k, e, n, mask=region, models={"thin sheet": 2})["thin sheet"]
        zones = scoring.zones(s[:, 0], s[:, 1], sources.m2_pair(r))
        in_any = zones["A"] | zones["B"]
        for src in "AB":
            est[(pipe, src)] = scoring.spi_estimate(s, zones[src], H)["estimate_m"]
        spur[pipe] = int((~in_any).sum())
    for src in "AB":
        c, rl = est[("control", src)], est[("realistic", src)]
        oc, orl = oldrow[("control", src, r)], oldrow[("realistic", src, r)]
        dnew = None if c is None or rl is None else rl - c
        dold = None if oc is None or orl is None else orl - oc
        resC.append({"d_over_z": r, "source": src, "control_new_m": c, "realistic_new_m": rl,
                     "diff_new_m": dnew, "diff_old_m": dold, "spurious_realistic": spur["realistic"],
                     "spurious_control": spur["control"]})
        fmt = lambda x: "MISSED" if x is None else f"{x:.0f} m"
        fmd = lambda x: "n/a" if x is None else f"{x:+.0f} m"
        print(f"   {r:>4}{src:>4}{fmt(c):>13}{fmt(rl):>15}{fmd(dnew):>10}{fmd(dold):>10}"
              f"{spur['realistic']:>14} (control {spur['control']})")

json.dump({"A_exact_2D": resA, "B_M1": resB, "C_M2": resC}, open(f"{VALIDATION}/spi_rule_validation.json", "w"), indent=1)

# Part A has an exact answer. Parts B and C compare pipelines and carry no pass criterion.
checks.finish([checks.at_most(f"SPI rule, {r['body']}, {r['case']}, worst of {r['accepted']} accepted depths",
                              r["max_abs_error_pct"], checks.DEPTH_PCT, "%") for r in resA])
