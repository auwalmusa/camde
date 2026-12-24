"""Independent verification of M4.

The prism formula itself was verified on M1 to M3. What is new here is the assembly: 1,600 prisms with
random susceptibilities and staircase tops. Check: at 25 scoring-grid nodes, split every prism into ever
finer cells, sum the textbook dipole formula in plain NumPy (no Harmonica), and compare with the stored
exact grid (m4_grids.npz). The error must fall at second order, as a midpoint rule must.
Run for the flat (0 deg) and steepest (6 deg) cases.
"""
import json

import numpy as np

from camde import checks, core
from camde.itakpe import m4
from camde.itakpe.paths import DATA, VALIDATION

g = np.load(f"{DATA}/m4_grids.npz")
ge, gn = g["easting_m"], g["northing_m"]
idx = [(j, i) for j in range(16, 225, 48) for i in range(16, 225, 48)]          # 25 nodes, spread out
obs = np.array([[ge[j, i], gn[j, i], m4.H] for j, i in idx])
I, D = np.radians(m4.INC), np.radians(m4.DEC)
unit = np.array([np.cos(I) * np.sin(D), np.cos(I) * np.cos(D), -np.sin(I)])
_, intensity_per_si = core.induced_magnetization(1.0, m4.F, m4.INC, m4.DEC)


def dipole_sum(dip, nh, nz):
    P = m4.prisms(dip)
    out = np.zeros(len(obs))
    fx = (np.arange(nh) + 0.5) / nh
    fz = (np.arange(nz) + 0.5) / nz
    for p, chi in zip(P, m4.CHI):
        W, E, S, N, B, T = p
        cx, cy, cz = np.meshgrid(W + (E - W) * fx, S + (N - S) * fx, B + (T - B) * fz, indexing="ij")
        src = np.column_stack([cx.ravel(), cy.ravel(), cz.ravel()])
        m = chi * intensity_per_si * unit * (E - W) * (N - S) * (T - B) / (nh * nh * nz)
        r = obs[:, None, :] - src[None, :, :]
        rn = np.linalg.norm(r, axis=2)
        b = 3 * (r @ m)[..., None] * r / rn[..., None] ** 5 - m / rn[..., None] ** 3
        out += b.sum(axis=1) @ unit
    return out * 1e-7 * 1e9


rows = []
for dip in [0.0, 6.0]:
    ref = np.array([g[f"tfa_dip{int(dip)}"][j, i] for j, i in idx])
    errs = []
    print(f"dip {dip:.0f} deg (stored grid values {ref.min():.2f} to {ref.max():.2f} nT at the 25 nodes):")
    for nh, nz in [(1, 6), (2, 12), (4, 24)]:
        errs.append(np.abs(dipole_sum(dip, nh, nz) - ref).max())
        order = f", order {np.log2(errs[-2] / errs[-1]):.2f}" if len(errs) > 1 else ""
        print(f"   {nh} x {nh} x {nz} cells per prism: max error {errs[-1]:.5f} nT{order}", flush=True)
    rows.append({"dip_deg": dip, "max_errors_nT": [float(x) for x in errs]})
json.dump(rows, open(f"{VALIDATION}/m4_verification.json", "w"), indent=1)

checks.finish([checks.second_order(f"M4 dip {r['dip_deg']:.0f} deg, dipole sum vs stored grid", r["max_errors_nT"])
               for r in rows])
