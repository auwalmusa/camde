"""Independent verification of M3.

The fault block is two-dimensional, so its field can be computed without Harmonica: magnetic surface
charge sigma = M . n on the four faces of the block's cross-section, and the 2D field of a line of charge,
B = (mu0 / 2 pi) * integral of sigma (r - r') / |r - r'|^2 along each face (numerical quadrature, SciPy).
Charges on the end faces far along strike do not exist in 2D, so Harmonica's long prisms must converge to
the 2D answer as their length grows, at a rate of 1 / length (the pattern seen in the SPI validation).
Checked on a profile across strike through the origin, for every strike, at lengths 500 and 5,000 km.
"""
import json

import numpy as np
from scipy.integrate import quad

from camde import checks, core
from camde.itakpe import m3
from camde.itakpe.paths import VALIDATION

MU0 = 4e-7 * np.pi
x = np.arange(-8000.0, 8000.0 + 1, 200.0)           # across strike, x' (upthrown side > 0)
z = m3.H                                            # sensor height, z up


def field_2d(azimuth, Lx):
    """TFA (nT) of the 2D block x' in [0, Lx], z in [-Z2, -Z1], by surface charges."""
    d_local = m3.DEC - azimuth
    I, D = np.radians(m3.INC), np.radians(d_local)
    t = np.array([np.cos(I) * np.sin(D), np.cos(I) * np.cos(D), -np.sin(I)])   # x', y', up
    _, M = core.induced_magnetization(m3.CHI, m3.F, m3.INC, d_local)
    Mx, Mz = M * t[0], M * t[2]                                                   # y' component: no 2D charge
    faces = [  # (sigma, start (x, z), end (x, z))
        (+Mz, (0.0, -m3.Z1), (Lx, -m3.Z1)),     # top, normal +z
        (-Mz, (0.0, -m3.Z2), (Lx, -m3.Z2)),     # bottom, normal -z
        (-Mx, (0.0, -m3.Z2), (0.0, -m3.Z1)),    # fault face, normal -x'
        (+Mx, (Lx, -m3.Z2), (Lx, -m3.Z1)),      # far face, normal +x'
    ]
    out = np.zeros_like(x)
    for k, xo in enumerate(x):
        bx = bz = 0.0
        for sigma, (xa, za), (xb, zb) in faces:
            length = np.hypot(xb - xa, zb - za)
            px = lambda s: xa + (xb - xa) * s / length
            pz = lambda s: za + (zb - za) * s / length
            r2 = lambda s: (xo - px(s)) ** 2 + (z - pz(s)) ** 2
            brk = [min(max((xo - xa) / (xb - xa) * length, 0), length)] if xb != xa else None
            ix = quad(lambda s: (xo - px(s)) / r2(s), 0, length, points=brk, limit=400, epsabs=0, epsrel=1e-12)[0]
            iz = quad(lambda s: (z - pz(s)) / r2(s), 0, length, points=brk, limit=400, epsabs=0, epsrel=1e-12)[0]
            bx += sigma * ix; bz += sigma * iz
        out[k] = MU0 / (2 * np.pi) * (bx * t[0] + bz * t[2]) * 1e9
    return out


rows = []
print(f"{'strike':<7}{'peak |nT|':>10}{'max error, 500 km':>19}{'max error, 5,000 km':>21}{'ratio':>7}")
for name, az in m3.STRIKES.items():
    errs = {}
    for Lb in [500_000.0, 5_000_000.0]:
        ref = field_2d(az, Lb)
        d_local = m3.DEC - az
        mvec, _ = core.induced_magnetization(m3.CHI, m3.F, m3.INC, d_local)
        mag = tuple(np.atleast_1d(c) for c in mvec)
        prism = np.array([[0.0, Lb, -Lb, Lb, -m3.Z2, -m3.Z1]])
        h = core.total_field_anomaly((x, np.zeros_like(x), np.full_like(x, z)), prism, mag, m3.INC, d_local)
        errs[Lb] = np.abs(h - ref).max()
        peak = np.abs(ref).max()
    rows.append({"strike": name, "peak_abs_nT": float(peak), "max_err_500km_nT": float(errs[500_000.0]),
                 "max_err_5000km_nT": float(errs[5_000_000.0])})
    print(f"{name:<7}{peak:>10.2f}{errs[500_000.0]:>14.4f} nT ({100 * errs[500_000.0] / peak:.2f}%)"
          f"{errs[5_000_000.0]:>12.4f} nT ({100 * errs[5_000_000.0] / peak:.3f}%){errs[500_000.0] / errs[5_000_000.0]:>7.1f}")
json.dump(rows, open(f"{VALIDATION}/m3_verification.json", "w"), indent=1)

# Theory: the end-face error falls as 1 / length, so ten times the length must cut it about ten times.
checks.finish([checks.between(f"M3 {r['strike']}, error at 500 km over error at 5,000 km",
                              r["max_err_500km_nT"] / r["max_err_5000km_nT"], 9.0, 11.0) for r in rows])
