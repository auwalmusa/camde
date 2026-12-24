"""Independent verification of M1.

Splits the prism into ever-finer cells, treats each as a point dipole using the textbook
dipole formula written here in plain NumPy (no Harmonica), and compares the summed field
with Harmonica's closed-form prism along the centre flight line.

If both implementations are correct, the error must shrink as the cells shrink, at second
order (halving the cell size cuts the error by about four), because a cell-centred sum is
a midpoint rule.
"""
import json

import matplotlib.pyplot as plt
import numpy as np

from camde import checks, core
from camde.itakpe.paths import DATA, VALIDATION

truth = json.load(open(f"{DATA}/m1_truth.json"))
W, E, S, N, B, T = truth["prism_wesnbt_m"]
inc, dec, F = truth["field"]["inclination_deg"], truth["field"]["declination_deg"], truth["field"]["total_nT"]

# Magnetisation and field direction from first principles, not from Harmonica.
I, D = np.radians(inc), np.radians(dec)
unit = np.array([np.cos(I) * np.sin(D), np.cos(I) * np.cos(D), -np.sin(I)])   # east, north, up
M = truth["magnetization_A_per_m"] * unit

data = np.loadtxt(f"{DATA}/m1_survey.csv", delimiter=",", skiprows=1)
line_id, x, y, z, tfa = data[:, 0], data[:, 2], data[:, 3], data[:, 4], data[:, 5]
flight = data[:, 1] == 0
centre_line = line_id[flight][np.argmin(np.hypot(x, y)[flight])]
sel = np.where(line_id == centre_line)[0][::4]
obs = np.column_stack([x[sel], y[sel], z[sel]])
# Reference: Harmonica's closed-form prism, recomputed in memory at full float64 precision,
# so the check tests the physics rather than the precision of the saved file.
mvec, _ = core.induced_magnetization(truth["susceptibility_SI"], F, inc, dec)
ref = core.total_field_anomaly((obs[:, 0], obs[:, 1], obs[:, 2]), np.array([truth["prism_wesnbt_m"]]),
                               tuple(np.atleast_1d(c) for c in mvec), inc, dec)


def dipole_sum_tfa(nh, nz):
    """Total-field anomaly from nh x nh x nz cell-centred dipoles filling the prism."""
    ex = np.linspace(W, E, nh + 1); ey = np.linspace(S, N, nh + 1); ez = np.linspace(B, T, nz + 1)
    cx, cy, cz = np.meshgrid((ex[:-1] + ex[1:]) / 2, (ey[:-1] + ey[1:]) / 2, (ez[:-1] + ez[1:]) / 2, indexing="ij")
    src = np.column_stack([cx.ravel(), cy.ravel(), cz.ravel()])
    dV = (E - W) / nh * (N - S) / nh * (T - B) / nz
    m = M * dV                                             # moment of every cell (A m^2)
    out = np.zeros(len(obs))
    for k in range(0, len(src), 8000):
        r = obs[:, None, :] - src[None, k:k + 8000, :]     # observation minus source
        rn = np.linalg.norm(r, axis=2)
        mdotr = r @ m
        bvec = (3 * mdotr[..., None] * r / rn[..., None] ** 5 - m / rn[..., None] ** 3)
        out += (bvec.sum(axis=1) @ unit)                   # project on field direction
    return out * 1e-7 * 1e9                                # mu0/4pi, then tesla to nT


levels = [(4, 15), (8, 30), (16, 60), (32, 120)]
rows, errs, sizes = [], [], []
peak = np.abs(ref).max()
for nh, nz in levels:
    approx = dipole_sum_tfa(nh, nz)
    err = np.abs(approx - ref).max()
    errs.append(err); sizes.append((E - W) / nh)
    rows.append((nh, nz, nh * nh * nz, (E - W) / nh, err, 100 * err / peak))

print(f"Reference: Harmonica closed-form prism, {len(ref)} points on the centre flight line, peak |TFA| = {peak:.3f} nT\n")
print(f"{'cells':>14} {'dipoles':>9} {'cell size':>10} {'max error':>11} {'% of peak':>10} {'order':>7}")
for i, (nh, nz, n, h, e, p) in enumerate(rows):
    order = "" if i == 0 else f"{np.log2(rows[i-1][4] / e):.2f}"
    print(f"{nh:>4}x{nh}x{nz:<5} {n:>9,} {h:>8.1f} m {e:>9.5f} nT {p:>9.4f}% {order:>7}")

fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5))
a1.plot(np.arange(len(ref)), ref, lw=2.5, color="#1F3864", label="Harmonica, closed-form prism")
a1.plot(np.arange(len(ref)), approx, "--", lw=1.4, color="#C55A11", label=f"Independent dipole sum, {rows[-1][2]:,} cells")
a1.set_xlabel("Sample along centre flight line (every 4th)"); a1.set_ylabel("Total-field anomaly (nT)")
a1.set_title("M1: two independent implementations"); a1.legend(); a1.grid(alpha=0.25)
a2.loglog(sizes, errs, "o-", color="#1F3864", label="Measured")
a2.loglog(sizes, errs[0] * (np.array(sizes) / sizes[0]) ** 2, ":", color="grey", label="Second order, expected")
a2.set_xlabel("Horizontal cell size (m)"); a2.set_ylabel("Max error (nT)")
a2.set_title("Convergence: error falls as cells shrink"); a2.legend(); a2.grid(alpha=0.25, which="both")
fig.tight_layout(); fig.savefig(f"{VALIDATION}/m1_verification.png", dpi=150)

checks.finish([checks.second_order("M1, dipole sum vs Harmonica", errs)])
