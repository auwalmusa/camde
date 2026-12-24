"""Does the camde command give a method the same scores as CAMDE's own scripts?

An outside user has only the survey CSV files and a method. This check does what that user would do: it writes the
fifteen surveys with "camde survey", runs both baseline methods on them (realistic pipeline, frozen settings), saves
each method's solutions as CSV files, scores them with "camde score", and compares the result with the stored scores.
Euler depths are saved below ground and SPI depths below the sensor, so both depth columns are tested.

Limits, set on 23 Dec 2026 before the first run (the stored M2 Euler scores were then rounded to 0.1 m):
  a body's depth    within 1 m of the stored score; missed or found must agree
  M4                median error, median size of error and share within 15%: within 0.1 percentage points

The first run failed on 3 of the 84 M4 figures, by up to 2 percentage points: the survey files then gave positions to
1 mm, and that was enough to add one accepted SPI solution to 35. The files now carry every digit. The limits did not
change.
"""
import json
import tempfile
from pathlib import Path

import numpy as np
import verde as vd

from camde import baselines, checks, core, gridding, submissions
from camde.itakpe import surveys
from camde.itakpe.paths import BASELINES, VALIDATION

H, SPACING, WINDOW, STEP = core.SURVEY["terrain_clearance_m"], 125.0, 20, 10
MAX_DEPTH_M, MAX_POINTS = 1.0, 0.1


def solve(path, half_width, inner, indices):
    """{method: (depth column, solutions)} of both baseline methods on one survey file."""
    d = np.loadtxt(path, delimiter=",", skiprows=1)
    e, n = vd.grid_coordinates((-half_width, half_width, -half_width, half_width), spacing=SPACING)
    f = gridding.realistic_fields(gridding.grid_survey(d[:, 2], d[:, 3], d[:, 5], e, n))
    out = {f"Euler SI {si}": (submissions.GROUND, baselines.windowed_euler(f, e, n, np.full_like(e, H), si, WINDOW, STEP,
                                                                         SPACING, inner)) for si in indices}
    region = (np.abs(e) <= inner) & (np.abs(n) <= inner)
    for model, s in baselines.spi_solutions(baselines.local_wavenumber_grid(f, SPACING), e, n, mask=region).items():
        out[f"SPI {model}"] = submissions.SENSOR, s[:, [0, 1, 2, 4]]                     # 4: the crest's strength
    return out


def stored_scores():
    """{(survey, method): {body: depth or None}}, and for M4 {(survey, method): the stored errors}."""
    load = lambda name: json.load(open(f"{BASELINES}/{name}.json"))
    out, m1 = {}, load("m1_scores")
    for si in (1, 2, 3):
        out[("M1", f"Euler SI {si}")] = {"prism": m1["euler"][f"realistic|SI{si}|2.5km"]["estimate_m"]}
    for model in baselines.SPI_MODELS:
        out[("M1", f"SPI {model}")] = {"prism": m1["spi"]["realistic TMI"][model]["estimate_m"]}
    for r in load("m2_scores")["rows"]:
        if r["pipeline"] == "realistic":
            out.setdefault((f"M2_r{r['d_over_z']}", r["method"]), {})[r["source"]] = r["together_m"]
    for key, methods in load("m3_scores")["results"].items():
        strike, pipeline = key.split("|")
        if pipeline == "realistic":
            out.update({(f"M3_{strike}", method): {"step": r["estimate_m"]} for method, r in methods.items()})
    for key, methods in load("m4_scores")["results"].items():
        dip, pipeline = key.split("|")
        if pipeline == "realistic":
            out.update({(f"M4_dip{float(dip):.0f}", method): r for method, r in methods.items()})
    for key, r in load("m5_scores")["results"]["realistic"].items():
        body, method = key.split("|")
        if body != "spurious":
            out.setdefault(("M5", method), {})[body] = r["estimate_m"]
    return out


stored, rows = stored_scores(), []
with tempfile.TemporaryDirectory() as tmp:
    for name in surveys.SURVEYS:
        half_width, inner = (10_000, 7_500) if name == "M1" else (14_000, 11_000)
        indices = (1, 2, 3) if name[:2] in ("M1", "M2") else (0, 1, 2, 3)
        found = solve(surveys.write(name, f"{tmp}/surveys"), half_width, inner, indices)
        for method, (depth_column, s) in found.items():
            folder = Path(tmp, method)
            folder.mkdir(exist_ok=True)
            header = ["easting_m", "northing_m", depth_column] + ["strength"] * (s.shape[1] == 4)
            np.savetxt(folder / f"{name}.csv", s, delimiter=",", header=",".join(header), comments="",
                       fmt=["%.6f"] * 3 + ["%.9e"] * (s.shape[1] == 4))
        print(f"{name}: {len(found)} methods run", flush=True)
    results = {method: submissions.score_folder(Path(tmp, method))["surveys"] for method in {m for _, m in stored}}

for (survey, method), old in stored.items():
    new = results[method][survey]
    if "surface" in new:
        for key in ("median_rel_err", "median_abs_rel_err", "within_15pct"):
            a, b = old[key], new["surface"][key]
            rows.append({"survey": survey, "method": method, "what": key, "stored": a, "command": b,
                         "same_missed": (a is None) == (b is None),
                         "difference_pct": None if None in (a, b) else 100 * abs(a - b)})
    else:
        for body, a in old.items():
            b = new["bodies"][body]["estimate_m"]
            rows.append({"survey": survey, "method": method, "what": body, "stored_m": a, "command_m": b,
                         "same_missed": (a is None) == (b is None), "difference_m": None if None in (a, b) else abs(a - b)})

depths = [r["difference_m"] for r in rows if r.get("difference_m") is not None]
points = [r["difference_pct"] for r in rows if r.get("difference_pct") is not None]
disagree = [r for r in rows if not r["same_missed"]]
missed = sum(r.get("stored_m", 0.0) is None for r in rows)
print(f"\n{len(rows)} scores compared: {len(depths)} depths (largest difference {max(depths):.4f} m), {len(points)} M4 "
      f"errors (largest difference {max(points):.4f} percentage points), {missed} missed in the stored scores")
for r in disagree:
    print(f"  missed or found differs: {r}")
json.dump({"limits": {"depth_m": MAX_DEPTH_M, "m4_percentage_points": MAX_POINTS}, "scores_compared": len(rows),
           "largest_depth_difference_m": max(depths), "largest_m4_difference_pct": max(points),
           "missed_or_found_differs": len(disagree), "rows": rows},
          open(f"{VALIDATION}/score_command_validation.json", "w"), indent=1)
checks.finish([checks.at_most(f"camde score against {len(depths)} stored depths", max(depths), MAX_DEPTH_M, "m"),
               checks.at_most(f"camde score against {len(points)} stored M4 errors", max(points), MAX_POINTS,
                              "percentage points"),
               checks.at_most("missed or found differs", len(disagree), 0, "scores")])
