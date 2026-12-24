"""Independent verification of M2, in two parts.

1. Physics: both prisms are split into ever-finer cells, each treated as a point dipole with the
   textbook formula in plain NumPy (no Harmonica), and the summed field is compared with Harmonica's
   closed-form two-prism field along an east-west profile through both centres, for the most strongly
   interfering configuration (d/z = 2). The error must fall at second order (a cell-centred midpoint rule).
2. Bookkeeping: the stored survey data are A alone and B alone. Their sum must equal Harmonica's
   two-prism field computed in one call, which checks superposition and the per-prism magnetisation.
"""
import json

import matplotlib.pyplot as plt
import numpy as np

from camde import checks, core
from camde.itakpe import m2
from camde.itakpe.paths import DATA, VALIDATION

truth = json.load(open(f"{DATA}/m2_truth.json"))
F, inc, dec = truth["field"]["total_nT"], truth["field"]["inclination_deg"], truth["field"]["declination_deg"]
I, D = np.radians(inc), np.radians(dec)
unit = np.array([np.cos(I) * np.sin(D), np.cos(I) * np.cos(D), -np.sin(I)])   # east, north, up
M = truth["magnetization_A_per_m"] * unit

pa, pb, d = m2.configuration(2)
x = np.arange(-6000.0, 6000.0 + 1, 50.0)
obs = np.column_stack([x, np.zeros_like(x), np.full_like(x, core.SURVEY["terrain_clearance_m"])])
ref = core.total_field_anomaly((obs[:, 0], obs[:, 1], obs[:, 2]), np.array([pa, pb]), m2.MAG2, inc, dec)


def dipole_sum_tfa(prism, nh, nz):
    W, E, S, N, B, T = prism
    ex, ey, ez = np.linspace(W, E, nh + 1), np.linspace(S, N, nh + 1), np.linspace(B, T, nz + 1)
    cx, cy, cz = np.meshgrid((ex[:-1] + ex[1:]) / 2, (ey[:-1] + ey[1:]) / 2, (ez[:-1] + ez[1:]) / 2, indexing="ij")
    src = np.column_stack([cx.ravel(), cy.ravel(), cz.ravel()])
    m = M * (E - W) / nh * (N - S) / nh * (T - B) / nz
    out = np.zeros(len(obs))
    for k in range(0, len(src), 8000):
        r = obs[:, None, :] - src[None, k:k + 8000, :]
        rn = np.linalg.norm(r, axis=2)
        bvec = 3 * (r @ m)[..., None] * r / rn[..., None] ** 5 - m / rn[..., None] ** 3
        out += bvec.sum(axis=1) @ unit
    return out * 1e-7 * 1e9


levels = [(4, 15), (8, 30), (16, 60), (32, 120)]
errs = []
print(f"Part 1: dipole sum vs Harmonica, d/z = 2, profile peak |{np.abs(ref).max():.2f}| nT")
for nh, nz in levels:
    approx = dipole_sum_tfa(pa, nh, nz) + dipole_sum_tfa(pb, nh, nz)
    errs.append(np.abs(approx - ref).max())
    order = f"  order {np.log2(errs[-2] / errs[-1]):.2f}" if len(errs) > 1 else ""
    print(f"  {nh:>2} x {nh:>2} x {nz:>3} cells per prism: max error {errs[-1]:.5f} nT{order}")

data = np.load(f"{DATA}/m2_survey.npz")
sel = slice(None, None, 10)
pts = (data["easting_m"][sel], data["northing_m"][sel], data["height_m"][sel])
worst = 0.0
for r in m2.RATIOS:
    qa, qb, _ = m2.configuration(r)
    together = core.total_field_anomaly(pts, np.array([qa, qb]), m2.MAG2, inc, dec)
    worst = np.maximum(worst, np.abs(together - (data[f"tfa_A_r{r}"][sel] + data[f"tfa_B_r{r}"][sel])).max())
print(f"\nPart 2: stored A + stored B vs one two-prism call, all 5 configurations: max difference {worst:.2e} nT")

fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.8))
a1.plot(x / 1000, ref, color="black", lw=2, label="Harmonica, closed form")
a1.plot(x / 1000, dipole_sum_tfa(pa, 8, 30) + dipole_sum_tfa(pb, 8, 30), "--", color="#C55A11",
        label="NumPy dipole sum, 8 x 8 x 30")
a1.set_xlabel("Easting (km), profile through both centres"); a1.set_ylabel("Total-field anomaly (nT)")
a1.set_title("M2, d/z = 2: two independent calculations"); a1.legend(fontsize=8); a1.grid(alpha=0.25)
cells = [l[0] for l in levels]
a2.loglog(cells, errs, "o-", color="#1F3864", lw=1.8, label="max error")
a2.loglog(cells, errs[0] * (cells[0] / np.array(cells)) ** 2, ":", color="grey", label="second order")
a2.set_xlabel("Cells across each prism"); a2.set_ylabel("Max error (nT)")
a2.set_title("Error falls at second order, as a midpoint rule must"); a2.legend(fontsize=8)
a2.grid(alpha=0.25, which="both")
fig.tight_layout(); fig.savefig(f"{VALIDATION}/m2_verification.png", dpi=150)

checks.finish([checks.second_order("M2, dipole sum vs Harmonica", errs),
               checks.at_most("M2, stored A + B vs one two-prism call", worst, checks.SAME_NT, "nT")])
