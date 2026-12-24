"""Exact-case validation of the SPI routine in src/camde/baselines.py, before it is used on any CAMDE model.

SPI theory is two-dimensional (Thurston & Smith 1997). Each test body is a 2D source built as a
very long prism, so the answer is known in closed form:
  contact             k_max = 1/z_top + 1/z_bottom   (Salem et al. 2014, eq. 5; bottom 5,000 km down)
  thin sheet          k_max = 2/z_top                (Salem & Smith 2005; width 20 m)
  horizontal cylinder k_max = 3/z_centre             (Smith et al. 1998; 20 m x 20 m section)
Every body is tested at the Itakpe field (I = -10.44 deg) and at the pole (I = 90 deg), striking
north-south and east-west. The theory says the depth must not change with inclination or strike.
Sensor at 0 m, depth to top (or centre) 1,000 m. Bodies extend 5,000 km, because a finite body's
far edges contaminate the near edge (see the convergence test at the end, which shows this error
falling as 1/size for the weakest case: a north-south contact at the Itakpe inclination).
"""
import json

import matplotlib.pyplot as plt
import numpy as np

from camde import baselines, checks, core
from camde.itakpe.paths import DATA, VALIDATION

truth = json.load(open(f"{DATA}/m1_truth.json"))
F, I_SITE, D_SITE = truth["field"]["total_nT"], truth["field"]["inclination_deg"], truth["field"]["declination_deg"]
Z, ZB, L, W, CHI = 1000.0, 5_000_000.0, 5_000_000.0, 20.0, 0.05

# Bodies striking north-south (profile runs east). [west, east, south, north, bottom, top], z up.
BODIES_NS = {
    "contact": ([0, L, -L, L, -ZB, -Z], 1, 1 / Z + 1 / ZB),
    "thin sheet": ([-W / 2, W / 2, -L, L, -ZB, -Z], 2, 2 / Z),
    "horizontal cylinder": ([-W / 2, W / 2, -L, L, -Z - W / 2, -Z + W / 2], 3, 3 / Z),
}


def rotate_ew(p):
    """Same body striking east-west: swap the easting and northing extents."""
    return [p[2], p[3], p[0], p[1], p[4], p[5]]


s = np.arange(-5000.0, 5000.0 + 1, 2.0)        # profile, 2 m sampling, through the source edge
rows, profiles = [], {}
print(f"{'body':<20} {'strike':<6} {'incl':>7} {'expected':>10} {'recovered':>10} {'error':>9} {'peak at':>8}")
for name, (p_ns, nmodel, kexp) in BODIES_NS.items():
    for strike in ["N-S", "E-W"]:
        prism = np.array([p_ns if strike == "N-S" else rotate_ew(p_ns)], dtype=float)
        for inc, dec in [(I_SITE, D_SITE), (90.0, 0.0)]:
            mvec, _ = core.induced_magnetization(CHI, F, inc, dec)
            mag = tuple(np.atleast_1d(c) for c in mvec)
            fwd = lambda x, y, z: core.total_field_anomaly((x, y, z), prism, mag, inc, dec)
            e, n = (s, np.zeros_like(s)) if strike == "N-S" else (np.zeros_like(s), s)
            k = baselines.local_wavenumber_exact(fwd, e, n, np.zeros_like(s))
            i = np.argmax(k)
            depth, dexp = nmodel / k[i], nmodel / kexp
            err = 100 * (depth - dexp) / dexp
            rows.append({"body": name, "strike": strike, "inclination_deg": round(inc, 2),
                         "expected_depth_m": round(dexp, 2), "recovered_depth_m": round(depth, 2),
                         "error_pct": round(err, 3), "peak_offset_m": float(s[i])})
            profiles[(name, strike, round(inc, 2))] = k
            print(f"{name:<20} {strike:<6} {inc:>7.2f} {dexp:>9.1f}m {depth:>9.1f}m {err:>+8.3f}% {s[i]:>7.0f}m")

worst = max(abs(r["error_pct"]) for r in rows)
print(f"\nWorst error over all 12 cases: {worst:.3f}%. Worst peak offset: {max(abs(r['peak_offset_m']) for r in rows):.0f} m")
# Convergence: north-south contact at the Itakpe inclination, body size L all round.
mvec, _ = core.induced_magnetization(CHI, F, I_SITE, D_SITE)
mag = tuple(np.atleast_1d(c) for c in mvec)
conv = []
print("\nConvergence, N-S contact at the Itakpe inclination (error should fall as 1/size):")
for Lkm in [50, 200, 500, 2000, 5000]:
    Ls = Lkm * 1000.0
    prism = np.array([[0, Ls, -Ls, Ls, -Ls, -Z]])
    fwd = lambda x, y, z: core.total_field_anomaly((x, y, z), prism, mag, I_SITE, D_SITE)
    k = baselines.local_wavenumber_exact(fwd, s, np.zeros_like(s), np.zeros_like(s))
    dexp = 1 / (1 / Z + 1 / Ls)
    conv.append({"body_size_km": Lkm, "error_pct": round(100 * (1 / k.max() - dexp) / dexp, 3)})
    print(f"  size {Lkm:>5} km: error {conv[-1]['error_pct']:+.3f}%")
json.dump({"cases": rows, "convergence_ns_contact_itakpe": conv}, open(f"{VALIDATION}/spi_validation.json", "w"), indent=1)

# Figure: local wavenumber profiles at the Itakpe inclination, both strikes, against theory.
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(14, 5), gridspec_kw={"width_ratios": [1.4, 1]})
colors = {"contact": "#2E7D32", "thin sheet": "#1F3864", "horizontal cylinder": "#C55A11"}
for name, (_, nmodel, _) in BODIES_NS.items():
    theory = nmodel * Z / (s ** 2 + Z ** 2)
    ax.plot(s / 1000, theory * 1000, color=colors[name], lw=6, alpha=0.25)
    for strike, ls in [("N-S", "-"), ("E-W", "--")]:
        ax.plot(s / 1000, profiles[(name, strike, round(I_SITE, 2))] * 1000, ls, color=colors[name], lw=1.4,
                label=f"{name}, strike {strike}")
ax.set_xlabel("Distance across strike (km)"); ax.set_ylabel("Local wavenumber (1/km)")
ax.set_title(f"SPI validation at I = {I_SITE:.2f} deg: computed (lines) on 2D theory (pale bands)\n"
             f"Peak k = (N+1)/depth, depth 1 km. Worst depth error, 12 cases: {worst:.2f}%")
ax.legend(fontsize=8); ax.grid(alpha=0.25)
sizes = np.array([c["body_size_km"] for c in conv]); errs = np.abs([c["error_pct"] for c in conv])
ax2.loglog(sizes, errs, "o-", color="#2E7D32", lw=1.8, label="N-S contact, I = -10.44 deg")
ax2.loglog(sizes, errs[0] * sizes[0] / sizes, ":", color="grey", label="slope -1 (error falls as 1/size)")
ax2.set_xlabel("Test body size (km)"); ax2.set_ylabel("|Depth error| (%)")
ax2.set_title("The one hard case converges: the error is the test body's\nfar edges, not the SPI routine")
ax2.legend(fontsize=8); ax2.grid(alpha=0.25, which="both")
fig.tight_layout(); fig.savefig(f"{VALIDATION}/spi_validation.png", dpi=150)

checks.finish([checks.at_most(f"SPI {r['body']}, {r['strike']}, I = {r['inclination_deg']} deg, depth error",
                              abs(r["error_pct"]), checks.DEPTH_PCT, "%") for r in rows])
