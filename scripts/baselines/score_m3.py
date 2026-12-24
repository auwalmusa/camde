"""Euler and SPI on CAMDE-Itakpe M3 (faulted basement step), under the frozen rules.

Rules fixed before the first run (all already frozen; nothing new is chosen here):
  pipelines   control (exact) and realistic (survey lines, block median, minimum curvature: src/camde/gridding.py)
  grid        125 m over +/-14 km; solutions kept within 11 km of the origin
  Euler       standard (Reid et al. 1990), SI 0 (offset form), 1, 2, 3; 2.5 km windows, 50% overlap;
              accepted if depth error < 15% of depth and the solution lies inside its window
  SPI         frozen solution rule (baselines.spi_solutions: USGS LOCDEP procedure); contact, thin sheet,
              horizontal cylinder; per-source estimate = fitted depth of the strongest accepted crest in zone
  zone        rule v2: within the true depth to the top of the step (1,000 m) of the fault trace
  truth       depth to the top of the step, 1,000 m below ground. Also shown: the theory value for SPI's
              contact model on exact 2D data, 750 m (Salem et al. 2014, eq. 5)
  reported    per method: in-zone count, estimate, error; across-strike position of in-zone solutions
              (positive = upthrown side); spurious solutions outside the zone; MISSED if none in zone
"""
import json

import matplotlib.pyplot as plt
import numpy as np
import verde as vd

from camde import baselines, gridding, scoring
from camde.itakpe import m3, sources
from camde.itakpe.paths import BASELINES, DATA

H, Z1, SPACING, HW, INNER = m3.H, m3.Z1, 125.0, 14_000.0, 11_000.0
WINDOW, STEP, SIS = 20, 10, [0, 1, 2, 3]
THEORY = m3.SPI_CONTACT_THEORY_BELOW_GROUND
e, n = vd.grid_coordinates((-HW, HW, -HW, HW), spacing=SPACING)
u = np.full_like(e, H)
data = np.load(f"{DATA}/m3_survey.npz")


def control(az):
    fwd = m3.forward(az)
    return baselines.exact_derivatives(fwd, e, n, u), baselines.local_wavenumber_exact(fwd, e, n, u)


def realistic(az):
    f = gridding.realistic_fields(gridding.grid_survey(data["easting_m"], data["northing_m"], data[f"tfa_{az[0]}"], e, n))
    return f, baselines.local_wavenumber_grid(f, SPACING)


def score(fields, k, az):
    out, sols, step = {}, {}, sources.m3_step(az)
    inside = lambda x, y: (np.abs(x) <= INNER) & (np.abs(y) <= INNER)
    for si in SIS:
        s = baselines.windowed_euler(fields, e, n, u, si, WINDOW, STEP, SPACING, INNER)
        s = s[inside(s[:, 0], s[:, 1])]
        xl = m3.to_local(s[:, 0], s[:, 1], az)[0]
        z = scoring.zones(s[:, 0], s[:, 1], step)["step"]
        out[f"Euler SI {si}"] = {"in_zone": int(z.sum()), "estimate_m": scoring.euler_estimate(s, z),
                                 "across_strike_median_m": float(np.median(xl[z])) if z.any() else None,
                                 "spurious": int((~z).sum()),
                                 "spurious_median_m": float(np.median(s[~z, 2])) if (~z).any() else None}
        sols[f"Euler SI {si}"] = s
    # SPI region = scoring area only: analytic-signal cutoff (>= 0.02 x its maximum) removed post hoc, decision 17 Dec 2026
    region = inside(e, n)
    sp = baselines.spi_solutions(k, e, n, mask=region)
    for model, s in sp.items():
        s = s[inside(s[:, 0], s[:, 1])]                   # a fitted crest can lie up to two node steps from its node
        xl = m3.to_local(s[:, 0], s[:, 1], az)[0]
        z = scoring.zones(s[:, 0], s[:, 1], step)["step"]
        dep, best = s[:, 2] - H, scoring.spi_estimate(s, z, H)
        out[f"SPI {model}"] = {**{key: best[key] for key in ("in_zone", "estimate_m", "median_in_zone_m")},
                               "across_strike_median_m": float(np.median(xl[z])) if z.any() else None,
                               "spurious": int((~z).sum()),
                               "spurious_median_m": float(np.median(dep[~z])) if (~z).any() else None}
        sols[f"SPI {model}"] = np.column_stack([s[:, 0], s[:, 1], dep]) if len(s) else np.zeros((0, 3))
    return out, sols


res, keep = {}, {}
for name, azd in m3.STRIKES.items():
    res[(name, "control")], _ = score(*control(azd), azd)
    res[(name, "realistic")], keep[name] = score(*realistic((name, azd)), azd)
    print(f"{name} done")

METHODS = list(res[("E-W", "control")].keys())
fmt = lambda v: "MISSED" if v is None else f"{v:,.0f} m"
for pipe in ["realistic", "control"]:
    print(f"\n{pipe.upper()}. Estimate (in-zone count). Truth 1,000 m; SPI contact theory {THEORY:.0f} m")
    print(f"{'method':<26}" + "".join(f"{s:>20}" for s in m3.STRIKES))
    for meth in METHODS:
        cells = ""
        for s in m3.STRIKES:
            r = res[(s, pipe)][meth]
            cells += f"{fmt(r['estimate_m'])} ({r['in_zone']})".rjust(20)
        print(f"{meth:<26}" + cells)
print("\nAcross-strike position of in-zone solutions, realistic (median m; + = upthrown side):")
for meth in METHODS:
    print(f"{meth:<26}" + "".join(
        ("n/a" if res[(s, 'realistic')][meth]['across_strike_median_m'] is None
         else f"{res[(s, 'realistic')][meth]['across_strike_median_m']:+.0f}").rjust(20) for s in m3.STRIKES))
print("\nSpurious solutions outside the zone, realistic (count):")
for meth in METHODS:
    print(f"{meth:<26}" + "".join(f"{res[(s, 'realistic')][meth]['spurious']:>20}" for s in m3.STRIKES))

aad = []
print("\nAgreement vs accuracy, realistic (matched source assumptions):")
for si, model in [(0, "contact"), (1, "thin sheet")]:
    for s in m3.STRIKES:
        de_, ds_ = res[(s, "realistic")][f"Euler SI {si}"]["estimate_m"], res[(s, "realistic")][f"SPI {model}"]["estimate_m"]
        row = {"strike": s, "euler_si": si, "spi_model": model, "euler_m": de_, "spi_m": ds_}
        if de_ is not None and ds_ is not None:
            row.update({"difference_m": ds_ - de_, "euler_error_m": de_ - Z1, "spi_error_m": ds_ - Z1})
            print(f"  Euler SI {si} vs SPI {model:<11} {s:<6}: {de_:6.0f} vs {ds_:6.0f} m, differ {ds_ - de_:+5.0f}, "
                  f"errors {de_ - Z1:+5.0f} / {ds_ - Z1:+5.0f}")
        else:
            print(f"  Euler SI {si} vs SPI {model:<11} {s:<6}: {fmt(de_)} vs {fmt(ds_)}")
        aad.append(row)

json.dump({"rules": __doc__, "gradient_cutoff": 0.0,
           "gradient_cutoff_note": "removed post hoc on 17 Dec 2026; results under the former 2% "
                                   "cutoff in cases/itakpe/archive/frozen_cutoff_2pct/",
           "truth_m": Z1, "theory_spi_contact_m": THEORY,
           "results": {f"{s}|{p}": res[(s, p)] for (s, p) in res}, "euler_vs_spi": aad},
          open(f"{BASELINES}/m3_scores.json", "w"), indent=1)

# ---- Figure -----------------------------------------------------------------------------------
cols = {"N-S": "#7B3F9E", "NE-SW": "#2E7D32", "E-W": "#C55A11", "NW-SE": "#1F3864"}
fig, (a1, a2) = plt.subplots(1, 2, figsize=(16, 6), gridspec_kw={"width_ratios": [1.5, 1]})
xs = np.arange(len(METHODS))
for k_, (s, c) in enumerate(cols.items()):
    for pipe, mk, fc in [("realistic", "o", c), ("control", "D", "white")]:
        y = [np.nan if res[(s, pipe)][m]["estimate_m"] is None else res[(s, pipe)][m]["estimate_m"] for m in METHODS]
        a1.scatter(xs + (k_ - 1.5) * 0.14, y, marker=mk, s=55, color=c, facecolor=fc, lw=1.5, zorder=3,
                   label=f"{s}, {pipe}")
    for j, m in enumerate(METHODS):
        if res[(s, "realistic")][m]["estimate_m"] is None:
            a1.text(j + (k_ - 1.5) * 0.14, 150, "x", color=c, ha="center", fontsize=12, fontweight="bold")
a1.axhline(Z1, color="black", lw=1.4); a1.text(len(METHODS) - 0.4, Z1, " top of step\n 1,000 m", va="center", fontsize=8)
a1.axhline(m3.Z2, color="grey", lw=1, ls=":"); a1.text(len(METHODS) - 0.4, m3.Z2, " deep side\n 3,500 m", va="center", fontsize=8, color="grey")
a1.axhline(THEORY, color="#2E7D32", lw=1, ls="--"); a1.text(len(METHODS) - 0.4, THEORY, " SPI contact\n theory 750 m", va="center", fontsize=8, color="#2E7D32")
a1.set_xticks(xs); a1.set_xticklabels(METHODS, rotation=25, ha="right"); a1.set_xlim(-0.6, len(METHODS) + 0.6)
a1.invert_yaxis(); a1.set_ylabel("Estimated depth below ground (m)"); a1.grid(alpha=0.25, axis="y")
a1.set_title("M3 fault step: estimate per method and strike\nfilled: realistic; open: exact data; x at top: missed (realistic)")
if all(res[(s_, "control")][f"Euler SI {si}"]["estimate_m"] is None for s_ in m3.STRIKES for si in SIS):
    a1.text(-0.5, 3300, "Euler on exact data: no accepted solution\nnear the fault, for any SI or strike",
            ha="left", fontsize=8, color="#444444", style="italic")
a1.legend(fontsize=7, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.28))
s = "NW-SE"
g = gridding.grid_survey(data["easting_m"], data["northing_m"], data["tfa_NW-SE"], e, n).values
lim = np.abs(g).max()
im = a2.pcolormesh(e / 1000, n / 1000, g, cmap="RdBu_r", vmin=-lim, vmax=lim, shading="auto")
t = np.radians(m3.STRIKES[s]); ln = np.array([-14, 14])
a2.plot(ln * np.sin(t), ln * np.cos(t), "k--", lw=1, label="fault trace")
for meth, c, mk in [("Euler SI 0", "#C55A11", "o"), ("SPI contact", "#2E7D32", "^")]:
    q = keep[s][meth]
    a2.scatter(q[:, 0] / 1000, q[:, 1] / 1000, s=14, color=c, marker=mk, ec="white", lw=0.3, label=meth)
a2.set_xlim(-11, 11); a2.set_ylim(-11, 11); a2.set_aspect("equal"); a2.legend(fontsize=8, loc="lower left")
a2.set_title("NW-SE strike (Bida trend), realistic: solutions on the anomaly")
a2.set_xlabel("Easting (km)"); a2.set_ylabel("Northing (km)"); plt.colorbar(im, ax=a2, label="nT", shrink=0.8)
fig.tight_layout(); fig.savefig(f"{BASELINES}/m3_scores.png", dpi=140, bbox_inches="tight")
