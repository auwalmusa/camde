"""Score the depths of any method, from any software, against the truth.

A submission is a folder with one CSV file per survey, named after the survey (M1.csv, M3_N-S.csv). Each row is one
solution. The columns, in any order (others are ignored):

  easting_m, northing_m      position
  depth_below_ground_m       or depth_below_sensor_m: the name says what the depth is measured from. The two differ
                             by 80 m, so exactly one must be there and the scorer never guesses
  strength                   optional, for a method that ranks its solutions; larger is stronger

Every solution counts as it is, including one above the ground: leaving it out would flatter the method.

The marking rule is camde.scoring (docs/protocol.md, section 5).
"""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

import camde
from camde import core, scoring
from camde.itakpe.surveys import SURVEYS

GROUND, SENSOR = "depth_below_ground_m", "depth_below_sensor_m"
MEDIAN = "median of the solutions in the body's zone"
STRONGEST = "strongest solution in the body's zone"


def read_solutions(path):
    """{easting, northing, depth (below ground), strength or None} from a CSV file. ValueError says what is wrong."""
    with open(path, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        header = [(name or "").strip() for name in reader.fieldnames or []]
        reader.fieldnames = header
        depths = [name for name in (GROUND, SENSOR) if name in header]
        missing = [name for name in ("easting_m", "northing_m") if name not in header]
        if missing:
            raise ValueError(f"no column named {' or '.join(missing)}. The first line reads: {', '.join(header)}")
        if len(depths) != 1:
            raise ValueError(f"needs exactly one depth column, {GROUND} or {SENSOR}, to say what the depth is measured "
                             f"from. The first line reads: {', '.join(header)}")
        names = ["easting_m", "northing_m", depths[0]] + ["strength"] * ("strength" in header)
        rows = []
        for row in reader:
            try:
                values = [float(row[name]) for name in names]
            except (TypeError, ValueError):
                values = [np.nan]
            if not np.isfinite(values).all():
                raise ValueError(f"line {reader.line_num}: every value must be a number "
                                 f"({', '.join(f'{name} = {row[name]}' for name in names)})")
            rows.append(values)
    table = np.array(rows, dtype=float).reshape(-1, len(names))
    depth = table[:, 2] - (core.SURVEY["terrain_clearance_m"] if depths[0] == SENSOR else 0.0)
    if len(depth) and np.median(depth) < 0:
        raise ValueError("most depths are above the ground. Depths must be positive downwards; these look like elevations")
    return {"easting": table[:, 0], "northing": table[:, 1], "depth": depth, "depth_column": depths[0],
            "strength": table[:, 3] if "strength" in names else None}


def score_survey(name, solutions):
    """Score the solutions of one survey. Every depth in the result is below ground."""
    survey = SURVEYS[name]
    x, y, depth, strength = (solutions[key] for key in ("easting", "northing", "depth", "strength"))
    inside = (np.abs(x) <= survey.area_m) & (np.abs(y) <= survey.area_m)
    x, y, depth = x[inside], y[inside], depth[inside]
    out = {"solutions": len(depth), "outside_scoring_area": int((~inside).sum()), "above_ground": int((depth < 0).sum())}
    if survey.surface:
        truth = survey.surface(x, y)
        out["surface"] = scoring.relative_errors(depth, truth)
        if survey.centre_depth_m and len(depth):
            out["surface"]["share_over_deep_half"] = float(np.mean(truth > survey.centre_depth_m))
        return out
    bodies = survey.bodies()
    zones = scoring.zones(x, y, bodies)
    out["estimate_rule"] = MEDIAN if strength is None else STRONGEST
    out["bodies"] = {}
    for body, source in bodies.items():
        top = source.true_top_m
        estimate = scoring.body_depth(depth, zones[body], None if strength is None else strength[inside])
        missed = estimate is None
        out["bodies"][body] = {
            "true_top_m": top, "missed": missed, "estimate_m": estimate, "error_m": None if missed else estimate - top,
            "error_pct": None if missed else 100 * (estimate - top) / top,
            "within_15pct": bool(not missed and abs(estimate - top) <= scoring.TOLERANCE * top),
            "solutions_in_zone": int(zones[body].sum())}
    stray = ~np.logical_or.reduce(list(zones.values()))
    out["spurious"] = int(stray.sum())
    out["spurious_median_m"] = float(np.median(depth[stray])) if stray.any() else None
    return out


def score_folder(folder):
    """Score every survey file in a folder. Returns the result as one dictionary; ValueError lists every problem."""
    folder = Path(folder)
    if not folder.is_dir():
        raise ValueError(f"{folder} is not a folder. Give the folder that holds your files, for example M1.csv")
    names = {name.lower(): name for name in SURVEYS}
    files = sorted(path for path in folder.iterdir() if path.suffix.lower() == ".csv")
    problems, used, results = [], {}, {}
    if not files:
        raise ValueError(f"{folder} holds no CSV file. Name each file after its survey, for example M1.csv")
    for path in files:
        name = names.get(path.stem.lower())
        if name is None:
            problems.append(f"{path.name}: not the name of a survey. The surveys are {', '.join(SURVEYS)}")
            continue
        if name in used:
            problems.append(f"{path.name}: the same survey as {used[name]}. Keep one of them")
            continue
        used[name] = path.name
        try:
            solutions = read_solutions(path)
        except ValueError as problem:
            problems.append(f"{path.name}: {problem}")
            continue
        results[name] = {"file": path.name, "file_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                         "depth_column": solutions["depth_column"], **score_survey(name, solutions)}
    if problems:
        raise ValueError("\n".join(problems))
    return {"case": "CAMDE-Itakpe", "camde_version": camde.__version__,
            "status": "provisional; the surveys are noise-free",
            "scoring_rule": "v2 (post hoc), docs/protocol.md section 5", "depth_frame": "every depth is below ground",
            "tolerance_pct": 100 * scoring.TOLERANCE,
            "surveys": {name: results[name] for name in SURVEYS if name in results},
            "not_submitted": [name for name in SURVEYS if name not in results]}


def report(result):
    """The result as text for the screen."""
    def metres(value):
        return "missed" if value is None else f"{value:,.0f} m"

    surveys = result["surveys"]
    lines = [f"{result['case']}: {len(surveys)} of {len(SURVEYS)} surveys scored. Depths are below ground.",
             f"A depth passes when it is within {result['tolerance_pct']:.0f}% of the true top."]
    bodies = {name: s for name, s in surveys.items() if "bodies" in s}
    if bodies:
        lines += ["", f"{'survey':<10}{'body':<8}{'true top':>10}{'your depth':>12}{'error':>9}{'':>8}{'solutions':>11}"]
        for name, s in bodies.items():
            for body, b in s["bodies"].items():
                error = "" if b["missed"] else f"{b['error_pct']:+.0f}%"
                lines.append(f"{name:<10}{body:<8}{metres(b['true_top_m']):>10}{metres(b['estimate_m']):>12}{error:>9}"
                             f"{'pass' if b['within_15pct'] else '':>8}{b['solutions_in_zone']:>11}")
        for rule in (MEDIAN, STRONGEST):
            used = [name for name, s in bodies.items() if s["estimate_rule"] == rule]
            if used:
                lines += ["", f"Your depth is the {rule}: {', '.join(used)}."]
    surfaces = {name: s for name, s in surveys.items() if "surface" in s}
    if surfaces:
        lines += ["", "M4 is a continuous surface: each solution is compared with the surface below it.",
                  f"{'survey':<10}{'solutions':>10}{'median error':>14}{'median size of error':>22}{'within 15%':>12}"
                  f"{'over deeper half':>18}"]
        for name, s in surfaces.items():
            f = s["surface"]
            cells = ("missed".rjust(14) if not f["n"] else f"{100 * f['median_rel_err']:>+13.0f}%"
                     f"{100 * f['median_abs_rel_err']:>21.0f}%{100 * f['within_15pct']:>11.0f}%"
                     + (f"{100 * f['share_over_deep_half']:>17.0f}%" if "share_over_deep_half" in f else "flat".rjust(18)))
            lines.append(f"{name:<10}{f['n']:>10}{cells}")
    notes = [("Solutions that belong to no body", "spurious"),
             ("Solutions above the ground, counted as they are", "above_ground"),
             ("Solutions near the edge of the map, left out", "outside_scoring_area")]
    counts = [(text, ", ".join(f"{name} {s[key]}" for name, s in surveys.items() if s.get(key))) for text, key in notes]
    if any(found for _, found in counts):
        lines += ["", *(f"{text}: {found}." for text, found in counts if found)]
    if result["not_submitted"]:
        lines += ["", f"Not submitted: {', '.join(result['not_submitted'])}."]
    return "\n".join(lines)


def save(result, folder):
    path = Path(folder, "scores.json")
    path.write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
    return path
