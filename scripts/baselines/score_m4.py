"""Euler and SPI on CAMDE-Itakpe M4 (dipping random-block basement), scored against the local basement depth.

Rules fixed before the first run (frozen rules; only the T2-style scoring below is new, and it is fixed here):
  pipelines   control = the exact field on the 125 m grid, derivatives by the same grid operators as the
              realistic pipeline (finite differences across, FFT upward). Exact derivatives, as in M1 to M3,
              would cost 35 forward runs of 1,600 prisms per dip. The control here removes survey sampling
              and gridding error only. realistic = survey lines, block median, minimum curvature.
  Euler       standard, SI 0 to 3, 2.5 km windows, 50% overlap, frozen acceptance
  SPI         frozen solution rule (USGS LOCDEP procedure); fitted depth of every accepted crest
  scoring     every solution within 11 km of the origin is scored against the model's own basement top at
              its location (m4.true_top). Relative error = (estimate - truth) / truth.
              Per method and dip: number of solutions, median relative error (bias), median absolute
              relative error, share within +/-15%.
  dip effect  median relative error at each dip minus the same at 0 deg (the stationary reference)
  agreement   matched pairs (Euler SI 0 / SPI contact, SI 1 / SPI thin sheet): difference of their median
              relative errors (agreement) beside each one's median relative error (accuracy)
The spectral centroid baseline, the method M4 was built to expose, is not built yet.
Added AFTER the first run, as a description (not a pre-set metric): coverage, the share of solutions over
the deeper half of the basement (true depth above the 3,000 m centre value), and the deepest true depth at
which any solution was found. The first-run figure, made under the former 2% cutoff, prompted this description;
for coverage with and without the cutoff, see the archived results in cases/itakpe/archive/frozen_cutoff_2pct/.
Amendment (post hoc, 17 Dec 2026): the gradient cutoff is removed. It was 2%: Euler skipped a
window whose largest gradient was under 2% of the map maximum, and SPI kept only crests where the analytic signal was
at least 2% of its maximum. Now no window is skipped for low gradient (baselines.windowed_euler default 0.0) and the
SPI mask is the scoring area (|e|, |n| <= 11 km) only. Results under the former 2% cutoff are in
cases/itakpe/archive/frozen_cutoff_2pct/.
"""
import json

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

from camde import baselines, gridding, scoring
from camde.itakpe import m4
from camde.itakpe.paths import BASELINES, DATA

H, SPACING, INNER = m4.H, 125.0, 11_000.0
WINDOW, STEP, SIS = 20, 10, [0, 1, 2, 3]
g = np.load(f"{DATA}/m4_grids.npz")
d = np.load(f"{DATA}/m4_survey.npz")
e, n = g["easting_m"], g["northing_m"]
u = np.full_like(e, H)


def as_grid(z):
    return xr.DataArray(z, coords={"northing": n[:, 0], "easting": e[0, :]}, dims=("northing", "easting"))


def solutions(fields, k):
    out = {}
    inside = lambda x, y: (np.abs(x) <= INNER) & (np.abs(y) <= INNER)
    for si in SIS:
        s = baselines.windowed_euler(fields, e, n, u, si, WINDOW, STEP, SPACING, INNER)
        out[f"Euler SI {si}"] = s[inside(s[:, 0], s[:, 1])]
    # SPI mask = scoring area only: analytic-signal cutoff (>= 0.02 x its maximum) removed post hoc, decision 17 Dec 2026
    sp = baselines.spi_solutions(k, e, n, mask=inside(e, n))
    for model, s in sp.items():
        s = s[inside(s[:, 0], s[:, 1])]                   # a fitted crest can lie up to two node steps from its node
        out[f"SPI {model}"] = np.column_stack([s[:, 0], s[:, 1], s[:, 2] - H]) if len(s) else np.zeros((0, 3))
    return out


def summarise(s, dip):
    t = m4.true_top(s[:, 0], s[:, 1], dip)
    out = scoring.relative_errors(s[:, 2], t)
    return {**out, "share_over_deep_half": float(np.mean(t > m4.Z_CENTRE)), "deepest_truth_m": float(t.max())} if len(s) else out


res, keep = {}, {}
for dip in m4.DIPS:
    key = f"tfa_dip{int(dip)}"
    fc = gridding.realistic_fields(as_grid(g[key]))
    fr = gridding.realistic_fields(gridding.grid_survey(d["easting_m"], d["northing_m"], d[key], e, n))
    for pipe, f in [("control", fc), ("realistic", fr)]:
        sols = solutions(f, baselines.local_wavenumber_grid(f, SPACING))
        res[(dip, pipe)] = {m: summarise(s, dip) for m, s in sols.items()}
        keep[(dip, pipe)] = sols
    print(f"dip {dip:.0f} done", flush=True)

METHODS = list(res[(0.0, "control")].keys())
pct = lambda v: "   n/a" if v is None else f"{100 * v:+6.1f}%"
for pipe in ["realistic", "control"]:
    print(f"\n{pipe.upper()}: median relative error (bias), median |error|, share within 15%, count")
    print(f"{'method':<26}" + "".join(f"{f'dip {dip:.0f} deg':>30}" for dip in m4.DIPS))
    for m in METHODS:
        cells = ""
        for dip in m4.DIPS:
            r = res[(dip, pipe)][m]
            cells += (f"{pct(r['median_rel_err'])} |{100 * r['median_abs_rel_err']:4.0f}% |{100 * r['within_15pct']:3.0f}% |{r['n']:4d}"
                      if r["n"] else "no solutions").rjust(30)
        print(f"{m:<26}" + cells)

print("\nCoverage, realistic (observed after the first run): share of solutions over the deeper half | deepest true depth reached")
for m in METHODS:
    print(f"{m:<26}" + "".join((f"{100 * res[(dip, 'realistic')][m]['share_over_deep_half']:4.0f}% | {res[(dip, 'realistic')][m]['deepest_truth_m']:5.0f} m"
                                if res[(dip, "realistic")][m]["n"] else "n/a").rjust(20) for dip in m4.DIPS))

print("\nDip effect, realistic: median relative error minus that at 0 deg (percentage points)")
for m in METHODS:
    base = res[(0.0, "realistic")][m]["median_rel_err"]
    print(f"{m:<26}" + "".join(("n/a" if base is None or res[(dip, 'realistic')][m]['median_rel_err'] is None else
                                f"{100 * (res[(dip, 'realistic')][m]['median_rel_err'] - base):+.1f}").rjust(12)
                               for dip in m4.DIPS))

aad = []
print("\nAgreement vs accuracy, realistic (median relative errors):")
for si, model in [(0, "contact"), (1, "thin sheet")]:
    for dip in m4.DIPS:
        a_, b_ = res[(dip, "realistic")][f"Euler SI {si}"]["median_rel_err"], res[(dip, "realistic")][f"SPI {model}"]["median_rel_err"]
        if a_ is None or b_ is None:
            continue
        aad.append({"dip": dip, "euler_si": si, "spi_model": model, "euler_bias": a_, "spi_bias": b_, "difference": b_ - a_})
        print(f"  dip {dip:.0f}: Euler SI {si} {100 * a_:+5.1f}%  SPI {model:<10} {100 * b_:+5.1f}%  differ {100 * (b_ - a_):+5.1f} points")

json.dump({"rules": __doc__, "gradient_cutoff": 0.0,
           "gradient_cutoff_note": "removed post hoc on 17 Dec 2026; results under the former 2% "
                                   "cutoff in cases/itakpe/archive/frozen_cutoff_2pct/",
           "results": {f"{dip}|{p}": res[(dip, p)] for (dip, p) in res}, "euler_vs_spi": aad},
          open(f"{BASELINES}/m4_scores.json", "w"), indent=1)

# ---- Figure -----------------------------------------------------------------------------------
cols = {"Euler SI 0": "#C55A11", "Euler SI 1": "#1F3864", "Euler SI 2": "#9E9E9E", "Euler SI 3": "#5D4037",
        "SPI contact": "#2E7D32", "SPI thin sheet": "#00897B", "SPI horizontal cylinder": "#7B3F9E"}
fig, (a1, a2) = plt.subplots(1, 2, figsize=(15, 5.6))
for m, c in cols.items():
    for pipe, ls, mk in [("realistic", "-", "o"), ("control", "--", "")]:
        y = [np.nan if res[(dip, pipe)][m]["median_rel_err"] is None else 100 * res[(dip, pipe)][m]["median_rel_err"]
             for dip in m4.DIPS]
        a1.plot(m4.DIPS, y, ls, marker=mk, color=c, lw=1.6 if pipe == "realistic" else 1, label=m if pipe == "realistic" else None)
a1.axhline(0, color="black", lw=1)
a1.set_xticks(m4.DIPS); a1.set_xlabel("Dip of the basement top (degrees)"); a1.set_ylabel("Median relative error (%, depths below ground)")
a1.set_title("M4: depth bias against local basement depth\nsolid: realistic; dashed: exact grid")
a1.legend(fontsize=7, ncol=2); a1.grid(alpha=0.25)
dip = 6.0
for m, c in [("Euler SI 0", "#C55A11"), ("SPI contact", "#2E7D32")]:
    s = keep[(dip, "realistic")][m]
    if len(s):
        a2.scatter(m4.true_top(s[:, 0], s[:, 1], dip), s[:, 2], s=10, color=c, alpha=0.6, label=m)
lim = [1000, 6000]
a2.plot(lim, lim, "k-", lw=1, label="estimate = truth")
a2.set_xlim(lim); a2.set_ylim(0, 8000)
a2.set_xlabel("True basement depth at the solution (m below ground)"); a2.set_ylabel("Estimated depth (m below ground)")
a2.set_title("Dip 6 degrees, realistic: each solution against the local truth"); a2.legend(fontsize=8); a2.grid(alpha=0.25)
fig.tight_layout(); fig.savefig(f"{BASELINES}/m4_scores.png", dpi=140)
