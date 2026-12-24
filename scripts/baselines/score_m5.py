"""Euler and SPI on CAMDE-Itakpe M5 (thin magnetite band beside a thick block, same depth to top 1,000 m).

Rules fixed before the first run (frozen rules; nothing new is chosen):
  pipelines   control (exact field, exact derivatives, exact local wavenumber) and realistic (survey lines,
              block median, minimum curvature)
  Euler       standard, SI 0 to 3, 2.5 km windows, 50% overlap, frozen acceptance
  SPI         frozen solution rule; per-body estimate = fitted depth of the strongest accepted crest in zone
  zones       rule v2: within 1,000 m (the true depth to top) of a body's outline and nearer its centre (by the
              nearer outline until 23 Dec 2026: no point changed hands)
  truth       depth to top 1,000 m for both bodies. Correct index: band SI 1 (SPI thin sheet), block edges
              SI 0 (SPI contact)
  reported    per body and method: count, estimate, error; spurious solutions outside both zones; for each
              single Euler SI, the error on each body (the cost of one index for the whole map)
"""
import json

import matplotlib.pyplot as plt
import numpy as np
import verde as vd

from camde import baselines, gridding, scoring
from camde.itakpe import m5, sources
from camde.itakpe.paths import BASELINES, DATA

H, TOP, SPACING, HW, INNER = m5.H, m5.Z_TOP, 125.0, 14_000.0, 11_000.0
SIS = [0, 1, 2, 3]
e, n = vd.grid_coordinates((-HW, HW, -HW, HW), spacing=SPACING)
u = np.full_like(e, H)
d = np.load(f"{DATA}/m5_survey.npz")
CORRECT = {"band": ("Euler SI 1", "SPI thin sheet"), "block": ("Euler SI 0", "SPI contact")}
BODIES = sources.m5_bodies()


def score(fields, k):
    inside = lambda x, y: (np.abs(x) <= INNER) & (np.abs(y) <= INNER)
    out = {}
    for si in SIS:
        s = baselines.windowed_euler(fields, e, n, u, si, 20, 10, SPACING, INNER)
        s = s[inside(s[:, 0], s[:, 1])]
        z = scoring.zones(s[:, 0], s[:, 1], BODIES)
        for body in ["band", "block"]:
            out[(body, f"Euler SI {si}")] = {"n": int(z[body].sum()),
                                            "estimate_m": scoring.euler_estimate(s, z[body])}
        out[("spurious", f"Euler SI {si}")] = int((~(z["band"] | z["block"])).sum())
    # SPI mask = scoring area only: analytic-signal cutoff (>= 0.02 x its maximum) removed post hoc, decision 17 Dec 2026
    sp = baselines.spi_solutions(k, e, n, mask=inside(e, n))
    for model, s in sp.items():
        s = s[inside(s[:, 0], s[:, 1])]                   # a fitted crest can lie up to two node steps from its node
        z = scoring.zones(s[:, 0], s[:, 1], BODIES)
        for body in ["band", "block"]:
            best = scoring.spi_estimate(s, z[body], H)
            out[(body, f"SPI {model}")] = {"n": best["in_zone"], "estimate_m": best["estimate_m"],
                                          "median_m": best["median_in_zone_m"]}
        out[("spurious", f"SPI {model}")] = int((~(z["band"] | z["block"])).sum())
    return out


fwd = m5.forward()
pipes = {"control": (baselines.exact_derivatives(fwd, e, n, u), baselines.local_wavenumber_exact(fwd, e, n, u))}
fr = gridding.realistic_fields(gridding.grid_survey(d["easting_m"], d["northing_m"], d["tfa_band"] + d["tfa_block"], e, n))
pipes["realistic"] = (fr, baselines.local_wavenumber_grid(fr, SPACING))
res = {p: score(*v) for p, v in pipes.items()}

METHODS = [f"Euler SI {si}" for si in SIS] + [f"SPI {m}" for m in baselines.SPI_MODELS]
fmt = lambda r: "MISSED" if r["estimate_m"] is None else f"{r['estimate_m']:,.0f} m ({100 * (r['estimate_m'] - TOP) / TOP:+.0f}%, {r['n']})"
for pipe in ["realistic", "control"]:
    print(f"\n{pipe.upper()}: estimate (error, in-zone count). Truth 1,000 m. * = correct index for that body")
    print(f"{'method':<26}{'band (thin sheet)':>28}{'block (thick)':>28}{'spurious':>10}")
    for m in METHODS:
        cells = "".join((fmt(res[pipe][(b, m)]) + (" *" if m in CORRECT[b] else "  ")).rjust(28) for b in ["band", "block"])
        print(f"{m:<26}{cells}{res[pipe][('spurious', m)]:>10}")

print("\nOne structural index for the whole map (realistic): error on each body, and the worse of the two")
for si in SIS:
    eb, ek = res["realistic"][("band", f"Euler SI {si}")]["estimate_m"], res["realistic"][("block", f"Euler SI {si}")]["estimate_m"]
    errs = [None if v is None else 100 * (v - TOP) / TOP for v in (eb, ek)]
    worst = max(abs(v) for v in errs if v is not None) if any(v is not None for v in errs) else None
    print(f"  SI {si}: band {('MISSED' if errs[0] is None else f'{errs[0]:+.0f}%'):>8}, block "
          f"{('MISSED' if errs[1] is None else f'{errs[1]:+.0f}%'):>8}, worse {('n/a' if worst is None else f'{worst:.0f}%'):>5}")

aad = []
print("\nAgreement vs accuracy, realistic (matched source assumptions):")
for body in ["band", "block"]:
    for si, model in [(0, "contact"), (1, "thin sheet")]:
        a_, b_ = res["realistic"][(body, f"Euler SI {si}")]["estimate_m"], res["realistic"][(body, f"SPI {model}")]["estimate_m"]
        if a_ is None or b_ is None:
            continue
        right = f"Euler SI {si}" in CORRECT[body]
        aad.append({"body": body, "euler_si": si, "spi_model": model, "correct_assumption": right,
                    "euler_m": a_, "spi_m": b_, "difference_m": b_ - a_})
        print(f"  {body:<6} SI {si} / {model:<10} ({'correct' if right else 'wrong  '} assumption): "
              f"{a_:6.0f} vs {b_:6.0f} m, differ {b_ - a_:+5.0f}, errors {a_ - TOP:+5.0f} / {b_ - TOP:+5.0f}")

json.dump({"rules": __doc__, "gradient_cutoff": 0.0,
           "gradient_cutoff_note": "removed post hoc on 17 Dec 2026; results under the former 2% "
                                   "cutoff in cases/itakpe/archive/frozen_cutoff_2pct/",
           "results": {p: {f"{a}|{b}": v for (a, b), v in res[p].items()} for p in res}, "euler_vs_spi": aad},
          open(f"{BASELINES}/m5_scores.json", "w"), indent=1)

fig, ax = plt.subplots(figsize=(11, 5.5))
xs = np.arange(len(METHODS))
for body, c, off in [("band", "#1F3864", -0.12), ("block", "#C55A11", 0.12)]:
    for pipe, fc, mk, dx, sz in [("realistic", c, "o", 0.0, 70), ("control", "white", "D", 0.07, 35)]:
        y = [np.nan if res[pipe][(body, m)]["estimate_m"] is None else res[pipe][(body, m)]["estimate_m"] for m in METHODS]
        ax.scatter(xs + off + dx, y, s=sz, marker=mk, color=c, facecolor=fc, lw=1.5, zorder=3, label=f"{body}, {pipe}")
    for j, m in enumerate(METHODS):
        if m in CORRECT[body]:
            ax.scatter(j + off, 120, marker="v", color=c, s=50)
ax.axhline(TOP, color="black", lw=1.4); ax.text(len(METHODS) - 0.5, TOP, " true top\n 1,000 m", va="center", fontsize=8)
ax.set_xticks(xs); ax.set_xticklabels(METHODS, rotation=25, ha="right"); ax.invert_yaxis()
ax.set_ylabel("Estimated depth below ground (m)"); ax.grid(alpha=0.25, axis="y")
ax.set_title("M5: thin magnetite band and thick block, both 1,000 m deep\n(triangles at top mark the correct index for each body)")
ax.legend(fontsize=8, ncol=2)
fig.tight_layout(); fig.savefig(f"{BASELINES}/m5_scores.png", dpi=140)
