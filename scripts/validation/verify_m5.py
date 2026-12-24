"""Independent verification of M5: NumPy dipole sum (no Harmonica) vs Harmonica, on the profile across strike
through the origin (both bodies), in the frame rotated with the strike. Second-order convergence expected.
Also checks that the stored survey data equal a fresh forward calculation at a sample of points."""
import json

import numpy as np

from camde import checks, core
from camde.itakpe import m5
from camde.itakpe.paths import DATA, VALIDATION

x = np.arange(-10000.0, 10000.0 + 1, 100.0)
obs = np.column_stack([x, np.zeros_like(x), np.full_like(x, m5.H)])
D_LOCAL = m5.DEC - m5.AZ
I, D = np.radians(m5.INC), np.radians(D_LOCAL)
unit = np.array([np.cos(I) * np.sin(D), np.cos(I) * np.cos(D), -np.sin(I)])
ref = sum(core.total_field_anomaly((obs[:, 0], obs[:, 1], obs[:, 2]), m5.BODIES[k][None, :], m5._mag(chi), m5.INC, D_LOCAL)
          for k, chi in [("band", m5.CHI_BAND), ("block", m5.CHI_BLOCK)])


def dipole_sum(prism, chi, nx, ny, nz):
    W, E, S, N, B, T = prism
    _, intensity = core.induced_magnetization(chi, m5.F, m5.INC, D_LOCAL)
    gx, gy, gz = [(np.arange(k) + 0.5) / k for k in (nx, ny, nz)]
    cx, cy, cz = np.meshgrid(W + (E - W) * gx, S + (N - S) * gy, B + (T - B) * gz, indexing="ij")
    src = np.column_stack([cx.ravel(), cy.ravel(), cz.ravel()])
    m = intensity * unit * (E - W) * (N - S) * (T - B) / (nx * ny * nz)
    out = np.zeros(len(obs))
    for k in range(0, len(src), 4000):
        r = obs[:, None, :] - src[None, k:k + 4000, :]
        rn = np.linalg.norm(r, axis=2)
        out += (3 * (r @ m)[..., None] * r / rn[..., None] ** 5 - m / rn[..., None] ** 3).sum(axis=1) @ unit
    return out * 1e-7 * 1e9


errs = []
print(f"Profile across strike, peak |{np.abs(ref).max():.2f}| nT")
for lvl in [1, 2, 4]:
    approx = dipole_sum(m5.BODIES["band"], m5.CHI_BAND, lvl, 8 * lvl, 9 * lvl) + \
             dipole_sum(m5.BODIES["block"], m5.CHI_BLOCK, 6 * lvl, 8 * lvl, 9 * lvl)
    errs.append(np.abs(approx - ref).max())
    order = f", order {np.log2(errs[-2] / errs[-1]):.2f}" if len(errs) > 1 else ""
    print(f"   refinement {lvl}: max error {errs[-1]:.5f} nT{order}", flush=True)

d = np.load(f"{DATA}/m5_survey.npz")
sel = slice(None, None, 50)
fresh = m5.forward()(d["easting_m"][sel], d["northing_m"][sel], d["height_m"][sel])
stored = (d["tfa_band"] + d["tfa_block"])[sel]
print(f"Stored survey vs fresh calculation ({fresh.size} points): max difference {np.abs(fresh - stored).max():.2e} nT")
json.dump({"max_errors_nT": [float(v) for v in errs], "stored_vs_fresh_nT": float(np.abs(fresh - stored).max())},
          open(f"{VALIDATION}/m5_verification.json", "w"), indent=1)

checks.finish([checks.second_order("M5, dipole sum vs Harmonica", errs),
               checks.at_most("M5, stored survey vs fresh calculation", np.abs(fresh - stored).max(), checks.SAME_NT, "nT")])
