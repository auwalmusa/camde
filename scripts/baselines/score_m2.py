"""Euler and SPI on CAMDE-Itakpe M2, two neighbouring bodies, under the rules in force (docs/protocol.md).

  surveys       A alone, B alone, and A and B together, at five separations (d/z = 2, 3, 4, 6, 10): same positions,
                same grid, same processing
  pipelines     control (exact field, exact derivatives) and realistic (survey lines, block median, minimum curvature:
                src/camde/gridding.py), exactly as for M1
  Euler         total-field anomaly; structural index (SI) 1, 2 and 3; 2.5 km window moved by half a window
  SPI           total-field anomaly; contact, thin sheet and horizontal cylinder
  scoring       camde.scoring (rule v2, post hoc), body by body: Euler, the median of the solutions in the body's zone;
                SPI, the strongest accepted crest in it; none in the zone, the body is missed. Solutions more than 11 km
                from the centre are left out. Solutions in no body's zone are counted as spurious
  interference  depth with both bodies minus depth of the same body alone. "Toward the other" means that it moves A
                (the shallower) deeper or B (the deeper) shallower: the failure expected before the first run, a depth
                between the two that belongs to neither

Until 23 Dec 2026 M2 was scored by two scripts that also carried earlier rules. Their results are kept in
cases/itakpe/archive/earlier_scoring_rules/.

Run: python scripts/baselines/score_m2.py
"""
import json

import matplotlib.pyplot as plt
import numpy as np
import verde as vd

from camde import baselines, core, gridding, scoring
from camde.itakpe import m2, sources
from camde.itakpe.paths import BASELINES, DATA

truth = json.load(open(f"{DATA}/m2_truth.json"))
inc, dec = truth["field"]["inclination_deg"], truth["field"]["declination_deg"]
H = truth["sensor_height_above_ground_m"]
TOP = {name: s.true_top_m for name, s in sources.m2_pair(m2.RATIOS[0]).items()}
SPACING, HALF_WIDTH, AREA, WINDOW, STEP, SIS = 125.0, 14_000.0, 11_000.0, 20, 10, [1, 2, 3]
METHODS = [f"Euler SI {si}" for si in SIS] + [f"SPI {model}" for model in baselines.SPI_MODELS]
PIPELINES = ["control", "realistic"]

e, n = vd.grid_coordinates((-HALF_WIDTH, HALF_WIDTH, -HALF_WIDTH, HALF_WIDTH), spacing=SPACING)
u = np.full_like(e, H)
survey = np.load(f"{DATA}/m2_survey.npz")


def inside(x, y):
    return (np.abs(x) <= AREA) & (np.abs(y) <= AREA)


def control(prisms):
    mag = tuple(np.repeat(c, len(prisms)) for c in m2.MAG)
    fwd = lambda x, y, z: core.total_field_anomaly((x, y, z), np.array(prisms), mag, inc, dec)
    return baselines.exact_derivatives(fwd, e, n, u), baselines.local_wavenumber_exact(fwd, e, n, u)


def realistic(values):
    f = gridding.realistic_fields(gridding.grid_survey(survey["easting_m"], survey["northing_m"], values, e, n))
    return f, baselines.local_wavenumber_grid(f, SPACING)


def score(fields, k, pair, present):
    """{method: {body: its depth below ground and number of solutions, "counts": see counts()}} for the bodies present."""
    out = {}
    for si in SIS:
        s = baselines.windowed_euler(fields, e, n, u, si, WINDOW, STEP, SPACING, AREA)
        s = s[inside(s[:, 0], s[:, 1])]
        z = scoring.zones(s[:, 0], s[:, 1], pair)
        out[f"Euler SI {si}"] = {body: {"in_zone": int(z[body].sum()), "estimate_m": scoring.euler_estimate(s, z[body])}
                                 for body in present}
        out[f"Euler SI {si}"]["counts"] = counts(s[:, 2], z, present)
    for model, s in baselines.spi_solutions(k, e, n, mask=inside(e, n)).items():
        s = s[inside(s[:, 0], s[:, 1])]                   # a fitted crest can lie up to two node steps from its node
        z = scoring.zones(s[:, 0], s[:, 1], pair)
        out[f"SPI {model}"] = {body: scoring.spi_estimate(s, z[body], H) for body in present}
        out[f"SPI {model}"]["counts"] = counts(s[:, 2] - H, z, present)
    return out


def counts(depth, zones, present):
    """How many solutions were accepted, and how many of them lie in no body's zone (spurious), at what median depth."""
    stray = depth[~np.any([zones[body] for body in present], axis=0)]
    return {"accepted": len(depth), "spurious": len(stray),
            "spurious_median_m": float(np.median(stray)) if len(stray) else None}


res = {}
for r in m2.RATIOS:
    prism_a, prism_b, _ = m2.configuration(r)
    pair, a, b = sources.m2_pair(r), survey[f"tfa_A_r{r}"], survey[f"tfa_B_r{r}"]
    for variant, prisms, values, present in [("A alone", [prism_a], a, "A"), ("B alone", [prism_b], b, "B"),
                                             ("together", [prism_a, prism_b], a + b, "AB")]:
        res[(r, variant, "control")] = score(*control(prisms), pair, present)
        res[(r, variant, "realistic")] = score(*realistic(values), pair, present)

rows = []
for pipe in PIPELINES:
    for body in "AB":
        for method in METHODS:
            for r in m2.RATIOS:
                both, alone = (res[(r, v, pipe)][method][body] for v in ("together", f"{body} alone"))
                depth, reference = both["estimate_m"], alone["estimate_m"]
                shift = None if depth is None or reference is None else depth - reference
                rows.append({"pipeline": pipe, "source": body, "method": method, "d_over_z": r,
                             "together_m": depth, "alone_m": reference,
                             "missed_together": depth is None, "missed_alone": reference is None,
                             "error_together_m": None if depth is None else depth - TOP[body],
                             "interference_m": shift,
                             "toward_other": None if shift is None else shift > 0 if body == "A" else shift < 0,
                             "together_detail": both, "alone_detail": alone})
row = {(q["pipeline"], q["source"], q["method"], q["d_over_z"]): q for q in rows}
totals = {f"{pipe}|{variant}|{method}|r{r}": res[(r, variant, pipe)][method]["counts"]
          for pipe in PIPELINES for variant in ("A alone", "B alone", "together") for method in METHODS for r in m2.RATIOS}


# ---- Summary: which way interference moves a depth, and how far --------------------------------------------------
def interference(chosen):
    out = {}
    for name, ratios in [("d/z up to 4", (2, 3, 4)), ("d/z = 10", (10,)), ("all d/z", m2.RATIOS)]:
        found = [q for q in chosen if q["d_over_z"] in ratios and q["interference_m"] is not None]
        out[name] = {"median_abs_interference_m": float(np.median([abs(q["interference_m"]) for q in found])),
                     **{f"{body}_{key}": value for body in "AB" for mine in [[q for q in found if q["source"] == body]]
                        for key, value in (("toward_other", sum(q["toward_other"] for q in mine)), ("of", len(mine)))}}
    return out


summary = {"both pipelines": interference(rows),
           "realistic": interference([q for q in rows if q["pipeline"] == "realistic"]),
           "missed": [f"{q['pipeline']} {q['source']} {q['method']} d/z={q['d_over_z']} ({which})" for q in rows
                      for which in ("together", "alone") if q[f"missed_{which}"]]}

# ---- The two methods under the same source model (SPI n = SI + 1), realistic pipeline, both bodies present -------
pairs = []
for body in "AB":
    for si, model in [(1, "thin sheet"), (2, "horizontal cylinder")]:
        for r in m2.RATIOS:
            x, y = (row[("realistic", body, m, r)]["together_m"] for m in (f"Euler SI {si}", f"SPI {model}"))
            pairs.append({"source": body, "euler_si": si, "spi_model": model, "d_over_z": r, "euler_m": x, "spi_m": y,
                          "difference_m": None if x is None or y is None else y - x,
                          "euler_error_m": None if x is None else x - TOP[body],
                          "spi_error_m": None if y is None else y - TOP[body]})

json.dump({"model": "M2", "case": "CAMDE-Itakpe", "rules": __doc__,
           "depth_frame": "every depth is below ground unless the key says below_sensor", "true_top_m": TOP,
           "rows": rows, "solution_counts": totals, "interference_summary": summary, "euler_vs_spi": pairs},
          open(f"{BASELINES}/m2_scores.json", "w"), indent=1)


# ---- Tables ------------------------------------------------------------------------------------------------------
def metres(value, form=",.0f"):
    return "missed" if value is None else f"{value:{form}}"


heads = "".join(f"{f'd/z = {r}':>18}" for r in m2.RATIOS)
print(f"M2. True tops: A {TOP['A']:,.0f} m, B {TOP['B']:,.0f} m. Every depth is below ground, in metres.")
for pipe in reversed(PIPELINES):
    print(f"\n{pipe.capitalize()} pipeline, both bodies present: depth (interference)\n{'body':<6}{'method':<26}{heads}")
    for body in "AB":
        for method in METHODS:
            cells = [row[(pipe, body, method, r)] for r in m2.RATIOS]
            print(f"{body:<6}{method:<26}" + "".join(
                (metres(q["together_m"]) + ("" if q["interference_m"] is None else f" ({q['interference_m']:+,.0f})")
                 ).rjust(18) for q in cells))
    print("Solutions in neither zone: count (median depth)")
    for method in METHODS:
        cells = [totals[f"{pipe}|together|{method}|r{r}"] for r in m2.RATIOS]
        print(f"{'':<6}{method:<26}" + "".join(
            (f"{q['spurious']}" + (f" ({q['spurious_median_m']:,.0f})" if q["spurious"] else "")).rjust(18) for q in cells))
print("\nInterference: median size, and how often it moves a body toward the other one")
for name in ("both pipelines", "realistic"):
    for ratios, q in summary[name].items():
        print(f"  {name:<16}{ratios:<13}{q['median_abs_interference_m']:>5.0f} m   "
              f"A {q['A_toward_other']} of {q['A_of']}, B {q['B_toward_other']} of {q['B_of']}")
print("\nMissed: " + "; ".join(summary["missed"]))
print(f"\nSame source model, realistic pipeline, both bodies present\n{'body':<6}{'source model':<28}{'d/z':>4}"
      f"{'Euler':>9}{'SPI':>9}{'SPI minus Euler':>17}{'Euler error':>13}{'SPI error':>11}")
for q in pairs:
    print(f"{q['source']:<6}{'SI {}, {}'.format(q['euler_si'], q['spi_model']):<28}{q['d_over_z']:>4}"
          f"{metres(q['euler_m']):>9}{metres(q['spi_m']):>9}{metres(q['difference_m'], '+,.0f'):>17}"
          f"{metres(q['euler_error_m'], '+,.0f'):>13}{metres(q['spi_error_m'], '+,.0f'):>11}")

# ---- Figure ------------------------------------------------------------------------------------------------------
colours = {"Euler SI 1": "#1F3864", "Euler SI 2": "#C55A11", "SPI thin sheet": "#2E7D32",
           "SPI horizontal cylinder": "#7B3F9E", "Euler SI 3": "#9E9E9E", "SPI contact": "#00897B"}
shown = list(colours)[:4]


def series(body, method, key, scale=1.0):
    values = [row[("realistic", body, method, r)][key] for r in m2.RATIOS]
    return [np.nan if v is None else scale * v for v in values]


fig, axes = plt.subplots(1, 3, figsize=(17, 5.6))
for ax, body, other in zip(axes, "AB", "BA"):
    for method in shown:
        ax.plot(m2.RATIOS, series(body, method, "together_m"), "o-", color=colours[method], lw=1.8,
                label=f"{method}, both bodies")
        ax.plot(m2.RATIOS, series(body, method, "alone_m"), "o--", color=colours[method], lw=1, ms=3, alpha=0.7,
                label=f"{method}, alone")
    ax.axhline(TOP[body], color="black", lw=1.4); ax.axhline(TOP[other], color="grey", lw=1, ls=":")
    ax.text(10.6, TOP[body], f"true top {body}", va="bottom", fontsize=8)
    ax.text(10.6, TOP[other], f"true top {other}\n(other body)", va="bottom" if body == "A" else "top", fontsize=8,
            color="grey")
    ax.invert_yaxis(); ax.set_ylabel("Estimated depth below ground (m)")
    ax.set_title(f"Body {body} (true top {TOP[body]:,.0f} m)\nsolid: both bodies; dashed: alone; gap: missed")
ax = axes[2]
for method, colour in colours.items():
    for body, marker in [("A", "o"), ("B", "s")]:
        ax.plot(m2.RATIOS, series(body, method, "interference_m", 100 / TOP[body]), marker + "-", lw=1, ms=4,
                color=colour, alpha=0.85, label=method if body == "A" else None)
ax.axhline(0, color="black", lw=1); ax.set_ylabel("Interference (% of the true top)")
ax.set_title("Interference: both bodies minus alone\ncircles: A (positive: deeper, toward B); squares: B")
ax.legend(fontsize=7)
for ax in axes:
    ax.set_xscale("log"); ax.set_xticks(m2.RATIOS, m2.RATIOS); ax.minorticks_off(); ax.grid(alpha=0.25)
    ax.set_xlabel("Separation divided by A's depth, d/z (log scale)")
for ax in axes[:2]:
    ax.set_xlim(1.8, 16)
fig.suptitle("CAMDE-Itakpe M2, realistic pipeline, scoring rule v2 (post hoc)")
fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=4, fontsize=8, bbox_to_anchor=(0.34, 0.0))
fig.tight_layout(rect=[0, 0.09, 1, 1]); fig.savefig(f"{BASELINES}/m2_scores.png", dpi=150)
