"""Sensitivity of the M1 to M5 results to three processing settings that have no published source for their
exact value: the gradient cutoff, the Euler window overlap (step) and the
grid cell. A sensitivity study only: the frozen rules (docs/protocol.md) do not change, no existing script or output is
changed and no model is regenerated. Every number this script writes is provisional until independently checked.

PRE-REGISTERED FLAGS (written into this header before any configuration was run; not to be changed afterwards)
  A configuration is flagged when, for any source, compared with the frozen configuration on the same model, pipeline,
  input, case, method and source:
    (a) its per-source estimate moves by more than 5% of that source's true top;
    (b) it changes between MISSED and found;
    (c) its accepted-solution count changes by more than 50%.
  How each criterion is read (fixed together with the thresholds, before any run):
    estimate  the per-source estimate of the model's own scorer, depth below ground (m). M4 has no discrete source:
              its "source" is the basement at one dip, its estimate is the median relative error of every solution
              against the local true top (scripts/baselines/score_m4.py), and (a) is a change of that median by more than 5 percentage
              points of the local true top.
    count     the accepted solutions credited to the source (in its rule v2 zone (post hoc); M4: every solution within
              11 km of the origin). A count that rises from zero counts as a change of more than 50%.
    (a) is tested only where both estimates exist; a change between MISSED and found is (b). Thresholds are strict
    (more than 5%, more than 50%).

FACTORS (one at a time; every other setting at its frozen value)
  1 gradient cutoff  f = 0, 0.01, 0.02 (frozen), 0.05: Euler's min_gradient_fraction (a window is solved only if its
                     largest gradient is at least f times the map maximum) and the SPI region mask (analytic signal
                     at least f times its maximum). Euler and SPI, control and realistic pipelines.
  2 window step      Euler window 20 cells (2.5 km); step 20 cells (no overlap), 10 (frozen, 50%), 5 (75%), 1 (95%).
                     Euler only: SPI does not use the window, so it is not re-run. Control and realistic pipelines.
  3 grid cell        realistic pipeline only: 500/3 m (one third of the 500 m line spacing, labelled 167 m), 125 m
                     (frozen, one quarter), 100 m (one fifth). The block median is taken at the cell, as grid_survey
                     does. The Euler window keeps its 2.5 km size: 15, 20, 25 cells, step = window // 2 as in
                     scripts/baselines/score_m1.py (7, 10, 12 cells; overlap 53.3%, 50%, 52%). The SPI rule stays in node steps exactly
                     as frozen (5 x 5 crest window, 5-node fit, |h0| at most two node steps), so its |h0| limit in
                     metres scales with the cell: 333 m along a grid axis and 471 m diagonally at 167 m, 250 m and
                     354 m at 125 m, 200 m and 283 m at 100 m. Gridding alpha stays 1e-2 (frozen). The control pipeline
                     is not re-run for this factor (its fields do not pass through survey gridding; M4's control grid
                     exists only at 125 m).

BASE CONFIGURATION CHANGED 17 DEC 2026 (logged decision, after the cutoff removal)
  The pre-registration set the base ("frozen") configuration to the frozen rules, and the frozen rules changed on
  17 Dec 2026 when the gradient cutoff was removed (post hoc). The base is therefore now the rules in force:
  gradient cutoff f = 0. Every factor level above is unchanged: f = 0.02, the former base, is kept as a factor level
  (configuration gradient_cutoff_0.02), so the effect of the cutoff is still measured, and f = 0 is the base itself.
  The pre-registered flags are unchanged. The 16 Dec 2026 run under the former base is kept in
  cases/itakpe/archive/frozen_cutoff_2pct/sensitivity_6d.json and cases/itakpe/archive/frozen_cutoff_2pct/sensitivity_6d.log.

CRITERION (b) AND ROUNDING (added 23 Dec 2026, after the first run on a second computer; post hoc)
  M3 is exactly two-dimensional, so on exact data (control pipeline) rounding decides whether some Euler windows are
  accepted. With the one-cell window step, N-S strike, criterion (b) is tripped by one solution at 1,139 m below ground on
  one computer, and by two others, at 1,704 m and 3,719 m below ground, on another (true top 1,000 m). For that
  configuration and pipeline, criterion (b) therefore supports no conclusion. The realistic pipeline agrees.

CORRECTIONS (23 Dec 2026)
  The first sentence above was written before the sources were checked. The grid cell does have published guidance: one
  quarter to one fifth of the line spacing (Foss 2025, p. 46), one third to one fifth (Tawey et al. 2020, p. 15).
  largest_abs_delta_m was the change in metres of the record with the largest change in percent. It is now the largest
  change in metres, and largest_delta_m_at names its record. Solutions whose own position lies outside the scoring area
  are now left out, as the protocol says. Before, SPI tested only their grid node, and the counts of spurious Euler
  solutions on M1 and M2 kept them.

WHAT IS SCORED (each model exactly as its frozen scorer does; re-implemented here by calling the baselines functions,
because the scorers hard-code the settings and run on import)
  M1  scripts/baselines/score_m1.py (rule v2, post hoc; frozen SPI rule): one source, true top 1,200 m below ground. Euler SI 1 to 3
      at the 2.5 km window on control TMI and realistic TMI; SPI contact, thin sheet, horizontal cylinder on the four
      inputs of scripts/baselines/score_m1.py (control TMI, control ideal RTP, realistic TMI, realistic FFT RTP). Grid +/-10 km, window
      centres and SPI region within 7.5 km.
  M2  scripts/baselines/score_m2.py (rule v2, post hoc; frozen SPI rule): sources A (true top 1,200 m)
      and B (2,400 m), d/z = 2, 3, 4, 6, 10, variants A alone, B alone, together. Euler SI 1 to 3; SPI three models.
  M3  scripts/baselines/score_m3.py: fault step, true top 1,000 m, four strikes. Euler SI 0 to 3; SPI three models.
  M4  scripts/baselines/score_m4.py: dipping random-block basement, dips 0, 2, 4, 6 degrees, every solution scored against the local
      true top. Euler SI 0 to 3; SPI three models. Control = exact field on the 125 m grid, grid derivatives.
  M5  scripts/baselines/score_m5.py: thin band and thick block, both true top 1,000 m. Euler SI 0 to 3; SPI three models.

REPRODUCTION GATE (hard): with all three settings at their frozen values, every per-source estimate must match the
stored outputs (cases/itakpe/baselines/m1_scores.json, m2_scores.json, m3_scores.json, m4_scores.json,
m5_scores.json) to within 0.5 m and MISSED status must match exactly. M4 stores relative errors: its tolerance is
0.5 m divided by the deepest local true top in its scoring area. Counts are compared too and reported. A model that
fails the gate is not run further.

Depths: every depth is below ground (sensor clearance 80 m) unless a key says below_sensor.
Writes (new files only): cases/itakpe/analyses/sensitivity_window_cell.json, cases/itakpe/analyses/sensitivity_window_cell.log.
Run: python3 scripts/analyses/sensitivity_window_cell.py --fresh M1 M3 M5 ; python3 scripts/analyses/sensitivity_window_cell.py M4 ; python3 scripts/analyses/sensitivity_window_cell.py M2
     (split so each part fits a 10 minute limit on two cores; with no model named, all five run in one go). Each part
     merges its models into the JSON, appends to the log and ends the log with a summary line over every model run.
"""
# Header note, kept as a comment because the docstring above is stored in the output JSON (key "rules").
# FACTORS run one at a time from the base, so every configuration that does not set the gradient cutoff itself
# inherits the base value, f = 0. Since the base changed on 17 Dec 2026, the window-step configurations (20, 5 and
# 1 cells) and the grid-cell configurations (167 m and 100 m) run at f = 0, whereas in the 16 Dec 2026 run (archived)
# they ran at the former base, f = 0.02. Only the gradient-cutoff levels set f themselves (0.01, 0.02 and 0.05).
import argparse
import datetime as dt
import hashlib
import json
import multiprocessing as mp
import os
import platform
import sys
import time
import warnings
from functools import lru_cache

import numpy as np

from camde.itakpe.paths import ANALYSES, BASELINES, DATA

warnings.filterwarnings("ignore", category=FutureWarning)

OUT_JSON = f"{ANALYSES}/sensitivity_window_cell.json"
LOG = f"{ANALYSES}/sensitivity_window_cell.log"
MODELS = ["M1", "M2", "M3", "M4", "M5"]

# ---- Pre-registered thresholds (see the header) ------------------------------------------------------------------
FLAG_A_PCT_OF_TRUE_TOP = 5.0          # (a) estimate moves by more than 5% of the true top
FLAG_C_RELATIVE_COUNT_CHANGE = 0.5    # (c) accepted-solution count changes by more than 50%
GATE_TOL_M = 0.5                      # reproduction gate on per-source estimates

# ---- Configurations ------------------------------------------------------------------------------------------------
WINDOW_M = 2500.0
FROZEN = {"gradient_fraction": 0.0, "window_cells": 20, "step_cells": 10, "cell_m": 125.0}   # rules in force since 17 Dec 2026
CUTOFF_2PCT = 0.02                    # the former frozen cutoff, now a factor level; also the gradient-reference diagnostic
CELL_167 = 500.0 / 3.0


def make_config(cid, factor, **kw):
    c = dict(FROZEN)
    c.update(kw)
    if "cell_m" in kw:
        c["window_cells"] = int(round(WINDOW_M / c["cell_m"]))
        c["step_cells"] = c["window_cells"] // 2
    c.update({"id": cid, "factor": factor, "window_m": c["window_cells"] * c["cell_m"],
              "overlap_pct": 100.0 * (c["window_cells"] - c["step_cells"]) / c["window_cells"],
              "pipelines": ["realistic"] if factor == "grid_cell" else ["control", "realistic"],
              "spi_run": factor != "window_step",
              "spi_h0_limit_along_axis_m": 2 * c["cell_m"],
              "spi_h0_limit_diagonal_m": 2 * np.sqrt(2) * c["cell_m"]})
    return c


CONFIGS = [make_config("frozen", "frozen"),
           make_config("gradient_cutoff_0.01", "gradient_cutoff", gradient_fraction=0.01),
           make_config("gradient_cutoff_0.02", "gradient_cutoff", gradient_fraction=CUTOFF_2PCT),
           make_config("gradient_cutoff_0.05", "gradient_cutoff", gradient_fraction=0.05),
           make_config("window_step_20_cells", "window_step", step_cells=20),
           make_config("window_step_5_cells", "window_step", step_cells=5),
           make_config("window_step_1_cell", "window_step", step_cells=1),
           make_config("grid_cell_167_m", "grid_cell", cell_m=CELL_167),
           make_config("grid_cell_100_m", "grid_cell", cell_m=100.0)]
CONFIG = {c["id"]: c for c in CONFIGS}
FACTORS = ["gradient_cutoff", "window_step", "grid_cell"]
GRAD_STEP_IDS = [c["id"] for c in CONFIGS if c["factor"] in ("gradient_cutoff", "window_step")]


# =====================================================================================================================
# Shared pieces (workers import these lazily)
# =====================================================================================================================
def mods():
    from camde import baselines, core, gridding, scoring
    from camde.itakpe import m2, m3, m4, m5, sources
    import harmonica, verde, xrft                                         # noqa: E401
    return dict(baselines=baselines, core=core, gridding=gridding, m2=m2, m3=m3, m4=m4, m5=m5,
                scoring=scoring, sources=sources, hm=harmonica, vd=verde, xrft=xrft)


def grid(region, cell, H):
    vd = mods()["vd"]
    e, n = vd.grid_coordinates(region, spacing=cell)
    return {"e": e, "n": n, "u": np.full_like(e, H), "cell": cell}


def inside(solutions, inner):
    """The solutions whose own position lies inside the scoring area, as every scorer takes them."""
    return solutions[(np.abs(solutions[:, 0]) <= inner) & (np.abs(solutions[:, 1]) <= inner)]


def euler(fields, g, si, cfg, inner):
    """baselines.windowed_euler with the configuration's window, step, cell and gradient cutoff; frozen acceptance."""
    return inside(mods()["baselines"].windowed_euler(fields, g["e"], g["n"], g["u"], si, cfg["window_cells"],
                                                     cfg["step_cells"], cfg["cell_m"], inner, 0.15,
                                                     cfg["gradient_fraction"]), inner)


def spi(fields, k, g, cfg, inner):
    """baselines.spi_solutions inside |e|, |n| <= inner and analytic signal >= f x its maximum (base f = 0, no cutoff)."""
    e, n = g["e"], g["n"]
    a = np.sqrt(fields["de"] ** 2 + fields["dn"] ** 2 + fields["du"] ** 2)
    region = (np.abs(e) <= inner) & (np.abs(n) <= inner) & (a >= cfg["gradient_fraction"] * a.max())
    sols = mods()["baselines"].spi_solutions(k, e, n, mask=region)
    return {m: inside(s, inner) for m, s in sols.items()}


def record(source, inp, method, true_top, est, in_zone, on_map, spurious, **extra):
    missed = est is None
    return {"source": source, "input": inp, "method": method, "true_top_m": true_top,
            "estimate_m": None if missed else float(est),
            "error_m": None if missed else float(est) - true_top,
            "error_pct_of_true_top": None if missed else 100.0 * (float(est) - true_top) / true_top,
            "missed": missed, "accepted_in_zone": int(in_zone), "accepted_on_map": int(on_map),
            "spurious": None if spurious is None else int(spurious), **extra}


def spi_records(sols, zones, H, inp, tops, sources):
    """Frozen SPI rule per source: strongest accepted crest in the zone (camde.scoring.spi_estimate)."""
    out = []
    est = mods()["scoring"].spi_estimate
    for model, s in sols.items():
        zs = zones(s[:, 0], s[:, 1])
        in_any = np.zeros(len(s), dtype=bool)
        for src in sources:
            in_any |= zs[src]
        for src in sources:
            d = est(s, zs[src], H)
            out.append(record(src, inp, f"SPI {model}", tops[src], d["estimate_m"], d["in_zone"], len(s),
                              int((~in_any).sum())))
    return out


# =====================================================================================================================
# M1 (scripts/baselines/score_m1.py, frozen 2.5 km window)
# =====================================================================================================================
@lru_cache(None)
def m1_setup():
    t = json.load(open(f"{DATA}/m1_truth.json"))
    return {"TOP": t["depth_to_top_below_ground_m"], "F": t["field"]["total_nT"], "inc": t["field"]["inclination_deg"],
            "dec": t["field"]["declination_deg"], "prism": np.array([t["prism_wesnbt_m"]]), "CHI": t["susceptibility_SI"],
            "H": mods()["core"].SURVEY["terrain_clearance_m"], "INNER": 7_500.0,
            "REGION": (-10_000, 10_000, -10_000, 10_000)}


@lru_cache(None)
def m1_survey():
    return np.loadtxt(f"{DATA}/m1_survey.csv", delimiter=",", skiprows=1)


def m1_cases():
    return ["single prism"]


def m1_fields(case, pipeline, cell):
    M, S = mods(), m1_setup()
    b, core = M["baselines"], M["core"]
    g = grid(S["REGION"], cell, S["H"])
    e, n, u = g["e"], g["n"], g["u"]

    def forward(i, d):
        mvec, _ = core.induced_magnetization(S["CHI"], S["F"], i, d)
        mag = tuple(np.atleast_1d(c) for c in mvec)
        return lambda x, y, z: core.total_field_anomaly((x, y, z), S["prism"], mag, i, d)

    if pipeline == "control":
        ft, fr = forward(S["inc"], S["dec"]), forward(90.0, 0.0)
        inputs = {"TMI": (b.exact_derivatives(ft, e, n, u, 1.0), b.local_wavenumber_exact(ft, e, n, u)),
                  "ideal RTP": (b.exact_derivatives(fr, e, n, u), b.local_wavenumber_exact(fr, e, n, u))}
    else:
        dat = m1_survey()
        gr = M["gridding"].grid_survey(dat[:, 2], dat[:, 3], dat[:, 5], e, n)
        real = M["gridding"].realistic_fields(gr)
        pad = {"easting": gr.easting.size // 3, "northing": gr.northing.size // 3}
        rtp = M["xrft"].unpad(M["hm"].reduction_to_pole(M["xrft"].pad(gr, pad), S["inc"], S["dec"]), pad)
        rtp = rtp.assign_coords(easting=gr.easting, northing=gr.northing)
        f_rtp = M["gridding"].realistic_fields(rtp)
        inputs = {"TMI": (real, b.local_wavenumber_grid(real, cell)),
                  "FFT RTP": (f_rtp, b.local_wavenumber_grid(f_rtp, cell))}
    return g, inputs


def m1_score(case, pipeline, g, inputs, cfg):
    M, S = mods(), m1_setup()
    TOP, body, scoring = S["TOP"], M["sources"].m1(), M["scoring"]
    zones = lambda x, y: scoring.zones(x, y, body)
    recs = []
    fields, _ = inputs["TMI"]
    for si in [1, 2, 3]:
        s = euler(fields, g, si, cfg, S["INNER"])
        z = zones(s[:, 0], s[:, 1])["prism"]
        recs.append(record("prism", "TMI", f"Euler SI {si}", TOP, scoring.euler_estimate(s, z),
                           z.sum(), len(s), (~z).sum()))
    if cfg["spi_run"]:
        for inp, (f, k) in inputs.items():
            recs += spi_records(spi(f, k, g, cfg, S["INNER"]), zones, S["H"], inp, {"prism": TOP}, ["prism"])
    return recs


# =====================================================================================================================
# M2 (scripts/baselines/score_m2.py)
# =====================================================================================================================
@lru_cache(None)
def m2_setup():
    t = json.load(open(f"{DATA}/m2_truth.json"))
    return {"inc": t["field"]["inclination_deg"], "dec": t["field"]["declination_deg"],
            "H": t["sensor_height_above_ground_m"], "INNER": 11_000.0,
            "REGION": (-14_000.0, 14_000.0, -14_000.0, 14_000.0)}


@lru_cache(None)
def m2_survey():
    d = np.load(f"{DATA}/m2_survey.npz")
    return {k: d[k] for k in d.files if k.startswith("tfa_") or k in ("easting_m", "northing_m")}


VARIANTS = ["A alone", "B alone", "together"]


def m2_cases():
    return [f"d/z={r}|{v}" for r in mods()["m2"].RATIOS for v in VARIANTS]


def m2_parse(case):
    r, v = case.split("|")
    return int(r.split("=")[1]), v


def m2_fields(case, pipeline, cell):
    M, S = mods(), m2_setup()
    b, m2 = M["baselines"], M["m2"]
    r, variant = m2_parse(case)
    pa, pb, _ = m2.configuration(r)
    g = grid(S["REGION"], cell, S["H"])
    if pipeline == "control":
        prisms = {"A alone": [pa], "B alone": [pb], "together": [pa, pb]}[variant]
        mag = tuple(np.repeat(c, len(prisms)) for c in m2.MAG)
        fwd = lambda x, y, z: M["core"].total_field_anomaly((x, y, z), np.array(prisms), mag, S["inc"], S["dec"])
        f, k = b.exact_derivatives(fwd, g["e"], g["n"], g["u"]), b.local_wavenumber_exact(fwd, g["e"], g["n"], g["u"])
    else:
        d = m2_survey()
        ta, tb = d[f"tfa_A_r{r}"], d[f"tfa_B_r{r}"]
        vals = {"A alone": ta, "B alone": tb, "together": ta + tb}[variant]
        f = M["gridding"].realistic_fields(M["gridding"].grid_survey(d["easting_m"], d["northing_m"], vals,
                                                                     g["e"], g["n"]))
        k = b.local_wavenumber_grid(f, cell)
    return g, {"TMI": (f, k)}


def m2_score(case, pipeline, g, inputs, cfg):
    M, S = mods(), m2_setup()
    r, variant = m2_parse(case)
    pair, scoring = M["sources"].m2_pair(r), M["scoring"]
    TOP = {name: s.true_top_m for name, s in pair.items()}
    present = {"A alone": ["A"], "B alone": ["B"], "together": ["A", "B"]}[variant]
    zones = lambda x, y: scoring.zones(x, y, pair)
    fields, k = inputs["TMI"]
    recs = []
    for si in [1, 2, 3]:
        sol = euler(fields, g, si, cfg, S["INNER"])
        zs = zones(sol[:, 0], sol[:, 1])
        in_any = np.zeros(len(sol), dtype=bool)
        for s in present:
            in_any |= zs[s]
        for s in present:
            z = zs[s]
            recs.append(record(s, "TMI", f"Euler SI {si}", TOP[s], scoring.euler_estimate(sol, z),
                               z.sum(), len(sol), (~in_any).sum()))
    if cfg["spi_run"]:
        recs += spi_records(spi(fields, k, g, cfg, S["INNER"]), zones, S["H"], "TMI", TOP, present)
    return recs


# =====================================================================================================================
# M3 (scripts/baselines/score_m3.py)
# =====================================================================================================================
def m3_cases():
    return list(mods()["m3"].STRIKES)


@lru_cache(None)
def m3_survey():
    d = np.load(f"{DATA}/m3_survey.npz")
    return {k: d[k] for k in d.files if k.startswith("tfa_") or k in ("easting_m", "northing_m")}


def m3_fields(case, pipeline, cell):
    M = mods()
    b, m3 = M["baselines"], M["m3"]
    g = grid((-14_000.0, 14_000.0, -14_000.0, 14_000.0), cell, m3.H)
    if pipeline == "control":
        fwd = m3.forward(m3.STRIKES[case])
        f, k = b.exact_derivatives(fwd, g["e"], g["n"], g["u"]), b.local_wavenumber_exact(fwd, g["e"], g["n"], g["u"])
    else:
        d = m3_survey()
        f = M["gridding"].realistic_fields(M["gridding"].grid_survey(d["easting_m"], d["northing_m"], d[f"tfa_{case}"],
                                                                     g["e"], g["n"]))
        k = b.local_wavenumber_grid(f, cell)
    return g, {"TMI": (f, k)}


def m3_score(case, pipeline, g, inputs, cfg):
    m3, scoring = mods()["m3"], mods()["scoring"]
    az, Z1, H, INNER = m3.STRIKES[case], m3.Z1, m3.H, 11_000.0
    step = mods()["sources"].m3_step(az)
    zones = lambda x, y: scoring.zones(x, y, step)
    fields, k = inputs["TMI"]
    recs = []
    for si in [0, 1, 2, 3]:
        s = euler(fields, g, si, cfg, INNER)
        z = zones(s[:, 0], s[:, 1])["step"]
        recs.append(record("step", "TMI", f"Euler SI {si}", Z1, scoring.euler_estimate(s, z),
                           z.sum(), len(s), (~z).sum()))
    if cfg["spi_run"]:
        recs += spi_records(spi(fields, k, g, cfg, INNER), zones, H, "TMI", {"step": Z1}, ["step"])
    return recs


# =====================================================================================================================
# M4 (scripts/baselines/score_m4.py)
# =====================================================================================================================
def m4_cases():
    return [f"dip={dip}" for dip in mods()["m4"].DIPS]


@lru_cache(None)
def m4_data():
    g, d = np.load(f"{DATA}/m4_grids.npz"), np.load(f"{DATA}/m4_survey.npz")
    return ({k: g[k] for k in g.files}, {k: d[k] for k in d.files if k.startswith("tfa_") or k in ("easting_m", "northing_m")})


def m4_fields(case, pipeline, cell):
    M = mods()
    b, m4 = M["baselines"], M["m4"]
    gg, d = m4_data()
    dip = float(case.split("=")[1])
    key = f"tfa_dip{int(dip)}"
    if cell == FROZEN["cell_m"]:
        e, n = gg["easting_m"], gg["northing_m"]                         # scripts/baselines/score_m4.py: the stored 125 m grid
        g = {"e": e, "n": n, "u": np.full_like(e, m4.H), "cell": cell}
    else:
        g = grid((gg["easting_m"].min(), gg["easting_m"].max(), gg["northing_m"].min(), gg["northing_m"].max()),
                 cell, m4.H)
    if pipeline == "control":
        import xarray as xr
        e, n = g["e"], g["n"]
        f = M["gridding"].realistic_fields(xr.DataArray(gg[key], coords={"northing": n[:, 0], "easting": e[0, :]},
                                                        dims=("northing", "easting")))
    else:
        f = M["gridding"].realistic_fields(M["gridding"].grid_survey(d["easting_m"], d["northing_m"], d[key],
                                                                     g["e"], g["n"]))
    return g, {"TMI": (f, b.local_wavenumber_grid(f, cell))}


def m4_record(method, s, dip):
    m4 = mods()["m4"]
    if len(s) == 0:
        return {"source": "basement", "input": "TMI", "method": method,
                "true_top_m": "local (m4.true_top at each solution)", "estimate_m": None, "error_m": None,
                "error_pct_of_true_top": None, "missed": True, "accepted_in_zone": 0, "accepted_on_map": 0,
                "spurious": None, "median_rel_err": None, "median_abs_rel_err": None, "within_15pct": None,
                "share_over_deep_half": None, "deepest_truth_m": None, "median_local_true_top_m": None}
    t = m4.true_top(s[:, 0], s[:, 1], dip)
    errors = mods()["scoring"].relative_errors(s[:, 2], t)
    return {"source": "basement", "input": "TMI", "method": method,
            "true_top_m": "local (m4.true_top at each solution)",
            "estimate_m": float(np.median(s[:, 2])), "error_m": float(np.median(s[:, 2] - t)),
            "error_pct_of_true_top": 100.0 * errors["median_rel_err"], "missed": False,
            "accepted_in_zone": int(len(s)), "accepted_on_map": int(len(s)), "spurious": None,
            "median_rel_err": errors["median_rel_err"], "median_abs_rel_err": errors["median_abs_rel_err"],
            "within_15pct": errors["within_15pct"], "share_over_deep_half": float(np.mean(t > m4.Z_CENTRE)),
            "deepest_truth_m": float(t.max()), "median_local_true_top_m": float(np.median(t))}


def m4_score(case, pipeline, g, inputs, cfg):
    m4, INNER = mods()["m4"], 11_000.0
    dip = float(case.split("=")[1])
    fields, k = inputs["TMI"]
    recs = []
    for si in [0, 1, 2, 3]:
        s = euler(fields, g, si, cfg, INNER)
        recs.append(m4_record(f"Euler SI {si}", s, dip))
    if cfg["spi_run"]:
        for model, s in spi(fields, k, g, cfg, INNER).items():
            s = np.column_stack([s[:, 0], s[:, 1], s[:, 2] - m4.H]) if len(s) else np.zeros((0, 3))
            recs.append(m4_record(f"SPI {model}", s, dip))
    return recs


# =====================================================================================================================
# M5 (scripts/baselines/score_m5.py)
# =====================================================================================================================
def m5_cases():
    return ["band and block"]


@lru_cache(None)
def m5_survey():
    d = np.load(f"{DATA}/m5_survey.npz")
    return {k: d[k] for k in d.files if k.startswith("tfa_") or k in ("easting_m", "northing_m")}


def m5_fields(case, pipeline, cell):
    M = mods()
    b, m5 = M["baselines"], M["m5"]
    g = grid((-14_000.0, 14_000.0, -14_000.0, 14_000.0), cell, m5.H)
    if pipeline == "control":
        fwd = m5.forward()
        f, k = b.exact_derivatives(fwd, g["e"], g["n"], g["u"]), b.local_wavenumber_exact(fwd, g["e"], g["n"], g["u"])
    else:
        d = m5_survey()
        f = M["gridding"].realistic_fields(M["gridding"].grid_survey(d["easting_m"], d["northing_m"],
                                                                     d["tfa_band"] + d["tfa_block"], g["e"], g["n"]))
        k = b.local_wavenumber_grid(f, cell)
    return g, {"TMI": (f, k)}


def m5_score(case, pipeline, g, inputs, cfg):
    m5, scoring, INNER = mods()["m5"], mods()["scoring"], 11_000.0
    TOP, H = m5.Z_TOP, m5.H
    bodies = mods()["sources"].m5_bodies()
    zones = lambda x, y: scoring.zones(x, y, bodies)
    fields, k = inputs["TMI"]
    recs = []
    for si in [0, 1, 2, 3]:
        s = euler(fields, g, si, cfg, INNER)
        zs = zones(s[:, 0], s[:, 1])
        spur = (~(zs["band"] | zs["block"])).sum()
        for body in ["band", "block"]:
            z = zs[body]
            recs.append(record(body, "TMI", f"Euler SI {si}", TOP, scoring.euler_estimate(s, z),
                               z.sum(), len(s), spur))
    if cfg["spi_run"]:
        recs += spi_records(spi(fields, k, g, cfg, INNER), zones, H, "TMI", {"band": TOP, "block": TOP},
                            ["band", "block"])
    return recs


MODEL_FUNCS = {"M1": (m1_cases, m1_fields, m1_score), "M2": (m2_cases, m2_fields, m2_score),
               "M3": (m3_cases, m3_fields, m3_score), "M4": (m4_cases, m4_fields, m4_score),
               "M5": (m5_cases, m5_fields, m5_score)}


# =====================================================================================================================
# Worker task: one model, case, pipeline and cell; fields computed once, then every configuration listed
# =====================================================================================================================
def run_task(task):
    warnings.filterwarnings("ignore", category=FutureWarning)
    model, case, pipeline, cell, config_ids = task
    _, fields_fn, score_fn = MODEL_FUNCS[model]
    t0 = time.time()
    g, inputs = fields_fn(case, pipeline, cell)
    t_fields = time.time() - t0
    diag = {}
    if cell == FROZEN["cell_m"] and "frozen" in config_ids:
        inner = 7_500.0 if model == "M1" else 11_000.0
        e, n = g["e"], g["n"]
        ny, nx = e.shape
        edge = np.zeros(e.shape, dtype=bool)
        edge[:5, :] = edge[-5:, :] = edge[:, :5] = edge[:, -5:] = True
        for inp, (f, _) in inputs.items():
            G = np.sqrt(f["de"] ** 2 + f["dn"] ** 2 + f["du"] ** 2)
            j, i = np.unravel_index(int(np.argmax(G)), G.shape)
            ins = (np.abs(e) <= inner) & (np.abs(n) <= inner)
            diag[inp] = {"map_max_gradient_nT_per_m": float(G.max()), "at_easting_m": float(e[j, i]),
                         "at_northing_m": float(n[j, i]), "within_5_cells_of_grid_edge": bool(edge[j, i]),
                         "max_within_inner_square_nT_per_m": float(G[ins].max()), "inner_square_half_width_m": inner,
                         "inner_max_over_map_max": float(G[ins].max() / G.max()),
                         "cutoff_2pct_over_inner_max": float(CUTOFF_2PCT * G.max() / G[ins].max())}
    recs, t_cfg = [], {}
    for cid in config_ids:
        t = time.time()
        for r_ in score_fn(case, pipeline, g, inputs, CONFIG[cid]):
            r_.update({"model": model, "case": case, "pipeline": pipeline, "configuration": cid})
            recs.append(r_)
        t_cfg[cid] = time.time() - t
    return {"model": model, "case": case, "pipeline": pipeline, "cell_m": cell, "configurations": config_ids,
            "fields_s": t_fields, "score_s": t_cfg, "records": recs, "gradient_reference": diag}


# =====================================================================================================================
# Reproduction gate: frozen records against the stored outputs
# =====================================================================================================================
def _cmp(rid, stored_est, stored_missed, rec, key, counts=None):
    d = None if stored_est is None or rec["estimate_m"] is None else abs(rec["estimate_m"] - stored_est)
    est_ok = (stored_est is None) == (rec["estimate_m"] is None) and (d is None or d <= GATE_TOL_M)
    row = {"record": rid, "stored_file_key": key, "stored_estimate_m": stored_est, "recomputed_estimate_m": rec["estimate_m"],
           "abs_difference_m": d, "estimate_within_0.5_m": bool(est_ok), "stored_missed": bool(stored_missed),
           "recomputed_missed": rec["missed"], "missed_match": bool(stored_missed) == rec["missed"]}
    if counts:
        row["counts"] = {c: {"stored": s_, "recomputed": r_, "match": s_ == r_} for c, (s_, r_) in counts.items()}
    return row


def rid_of(r):
    return f"{r['model']}|{r['pipeline']}|{r['input']}|{r['case']}|{r['source']}|{r['method']}"


def gate_m1(recs):
    st, rows = json.load(open(f"{BASELINES}/m1_scores.json")), []
    for r in recs:
        if r["method"].startswith("Euler"):
            k = f"{r['pipeline']}|SI{r['method'][-1]}|2.5km"
            v, key = st["euler"][k], f"euler['{k}']"
        else:
            name = {"TMI": f"{r['pipeline']} TMI", "ideal RTP": "control ideal RTP", "FFT RTP": "realistic FFT RTP"}[r["input"]]
            model = r["method"][4:]
            v, key = st["spi"][name][model], f"spi['{name}']['{model}']"
        rows.append(_cmp(rid_of(r), v["estimate_m"], v["missed"], r,
                         f"cases/itakpe/baselines/m1_scores.json {key}.estimate_m", _counts(v, v, r)))
    return rows


def _counts(source, total, r):
    """Stored and recomputed numbers of solutions: in the source's zone, on the whole map, and in no source's zone."""
    return {"in_zone": (source["in_zone"], r["accepted_in_zone"]), "accepted": (total["accepted"], r["accepted_on_map"]),
            "spurious": (total["spurious"], r["spurious"])}


def gate_m2(recs):
    st, rows = json.load(open(f"{BASELINES}/m2_scores.json")), []
    stored = {(q["pipeline"], q["source"], q["method"], q["d_over_z"]): q for q in st["rows"]}
    for r in recs:
        rr, variant = m2_parse(r["case"])
        which = "together" if variant == "together" else "alone"
        q = stored[(r["pipeline"], r["source"], r["method"], rr)]
        total = st["solution_counts"][f"{r['pipeline']}|{variant}|{r['method']}|r{rr}"]
        rows.append(_cmp(rid_of(r), q[f"{which}_m"], q[f"missed_{which}"], r,
                         f"cases/itakpe/baselines/m2_scores.json rows[pipeline={r['pipeline']}, source={r['source']}, "
                         f"method={r['method']}, d_over_z={rr}].{which}_m", _counts(q[f"{which}_detail"], total, r)))
    return rows


def gate_m3(recs):
    st, rows = json.load(open(f"{BASELINES}/m3_scores.json")), []
    for r in recs:
        k = f"{r['case']}|{r['pipeline']}"
        v = st["results"][k][r["method"]]
        rows.append(_cmp(rid_of(r), v["estimate_m"], v["estimate_m"] is None, r,
                         f"cases/itakpe/baselines/m3_scores.json results['{k}']['{r['method']}'].estimate_m",
                         {"in_zone": (v["in_zone"], r["accepted_in_zone"]), "spurious": (v["spurious"], r["spurious"])}))
    return rows


def m4_gate_tolerance():
    """0.5 m over the deepest local true top in M4's scoring area (|e|, |n| <= 11 km, any dip), as a relative error."""
    M = mods()
    m4 = M["m4"]
    e, n = M["vd"].grid_coordinates((-11_000, 11_000, -11_000, 11_000), spacing=125.0)
    deepest = max(float(m4.true_top(e, n, dip).max()) for dip in m4.DIPS)
    return GATE_TOL_M / deepest, deepest


def gate_m4(recs):
    st, rows = json.load(open(f"{BASELINES}/m4_scores.json")), []
    tol, deepest = m4_gate_tolerance()
    for r in recs:
        dip = float(r["case"].split("=")[1])
        k = f"{dip}|{r['pipeline']}"
        v = st["results"][k][r["method"]]
        s_mre, r_mre = v["median_rel_err"], r["median_rel_err"]
        d = None if s_mre is None or r_mre is None else abs(s_mre - r_mre)
        ok = (s_mre is None) == (r_mre is None) and (d is None or d <= tol)
        rows.append({"record": rid_of(r), "stored_file_key": f"cases/itakpe/baselines/m4_scores.json results['{k}']['{r['method']}'].median_rel_err",
                     "stored_median_rel_err": s_mre, "recomputed_median_rel_err": r_mre,
                     "abs_difference_rel": d, "abs_difference_m_equivalent_at_deepest_true_top": None if d is None else d * deepest,
                     "estimate_within_0.5_m": bool(ok), "stored_missed": v["n"] == 0, "recomputed_missed": r["missed"],
                     "missed_match": (v["n"] == 0) == r["missed"],
                     "counts": {"n": {"stored": v["n"], "recomputed": r["accepted_in_zone"], "match": v["n"] == r["accepted_in_zone"]},
                                **{f: {"stored": v[f], "recomputed": r[f],
                                       "match": (v[f] is None and r[f] is None) or (v[f] is not None and r[f] is not None
                                                                                   and abs(v[f] - r[f]) <= 1e-9)}
                                   for f in ["median_abs_rel_err", "within_15pct"]}}})
    return rows


def gate_m5(recs):
    st, rows = json.load(open(f"{BASELINES}/m5_scores.json")), []
    for r in recs:
        res = st["results"][r["pipeline"]]
        v = res[f"{r['source']}|{r['method']}"]
        rows.append(_cmp(rid_of(r), v["estimate_m"], v["estimate_m"] is None, r,
                         f"cases/itakpe/baselines/m5_scores.json results['{r['pipeline']}']['{r['source']}|{r['method']}'].estimate_m",
                         {"in_zone": (v["n"], r["accepted_in_zone"]),
                          "spurious": (res[f"spurious|{r['method']}"], r["spurious"])}))
    return rows


GATES = {"M1": gate_m1, "M2": gate_m2, "M3": gate_m3, "M4": gate_m4, "M5": gate_m5}
STORED = {"M1": [f"{BASELINES}/m1_scores.json"], "M2": [f"{BASELINES}/m2_scores.json"], "M3": [f"{BASELINES}/m3_scores.json"], "M4": [f"{BASELINES}/m4_scores.json"], "M5": [f"{BASELINES}/m5_scores.json"]}
INPUTS = {"M1": [f"{DATA}/m1_truth.json", f"{DATA}/m1_survey.csv"], "M2": [f"{DATA}/m2_truth.json", f"{DATA}/m2_survey.npz"],
          "M3": [f"{DATA}/m3_truth.json", f"{DATA}/m3_survey.npz"],
          "M4": [f"{DATA}/m4_truth.json", f"{DATA}/m4_survey.npz", f"{DATA}/m4_grids.npz"],
          "M5": [f"{DATA}/m5_truth.json", f"{DATA}/m5_survey.npz"]}
SCORER = {"M1": "scripts/baselines/score_m1.py, 2.5 km window", "M2": "scripts/baselines/score_m2.py",
          "M3": "scripts/baselines/score_m3.py", "M4": "scripts/baselines/score_m4.py", "M5": "scripts/baselines/score_m5.py"}


def summarise_gate(rows):
    est_ok = sum(r["estimate_within_0.5_m"] for r in rows)
    mis_ok = sum(r["missed_match"] for r in rows)
    diffs = [r.get("abs_difference_m") if "abs_difference_m" in r else r.get("abs_difference_m_equivalent_at_deepest_true_top")
             for r in rows]
    diffs = [d for d in diffs if d is not None]
    cnt = [c["match"] for r in rows for c in (r.get("counts") or {}).values()]
    return {"passed": est_ok == len(rows) and mis_ok == len(rows), "records_compared": len(rows),
            "estimates_within_0.5_m": est_ok, "missed_status_matching": mis_ok,
            "largest_abs_difference_m": max(diffs) if diffs else None,
            "counts_compared": len(cnt), "counts_matching": sum(cnt)}


# =====================================================================================================================
# Changes from the frozen configuration and the pre-registered flags
# =====================================================================================================================
def key_of(r):
    return (r["model"], r["pipeline"], r["input"], r["case"], r["source"], r["method"])


def apply_changes(recs):
    frozen = {key_of(r): r for r in recs if r["configuration"] == "frozen"}
    for r in recs:
        f = frozen[key_of(r)]
        both = r["estimate_m"] is not None and f["estimate_m"] is not None
        if r["model"] == "M4":
            dpct = r["error_pct_of_true_top"] - f["error_pct_of_true_top"] if both else None
        else:
            dpct = 100.0 * (r["estimate_m"] - f["estimate_m"]) / r["true_top_m"] if both else None
        n0, n1 = f["accepted_in_zone"], r["accepted_in_zone"]
        rel = (n1 - n0) / n0 if n0 > 0 else None
        flags = []
        if dpct is not None and abs(dpct) > FLAG_A_PCT_OF_TRUE_TOP:
            flags.append("a")
        if r["missed"] != f["missed"]:
            flags.append("b")
        if (n0 > 0 and abs(rel) > FLAG_C_RELATIVE_COUNT_CHANGE) or (n0 == 0 and n1 > 0):
            flags.append("c")
        r["change_from_frozen"] = {
            "delta_estimate_m": r["estimate_m"] - f["estimate_m"] if both else None,
            "delta_error_m": r["error_m"] - f["error_m"] if both else None,
            "delta_pct_of_true_top": dpct,
            "status": None if r["missed"] == f["missed"] else ("found -> MISSED" if r["missed"] else "MISSED -> found"),
            "accepted_in_zone_frozen": n0, "accepted_in_zone_change": n1 - n0,
            "accepted_in_zone_relative_change": rel, "count_rises_from_zero": n0 == 0 and n1 > 0,
            "spurious_change": None if r["spurious"] is None or f["spurious"] is None else r["spurious"] - f["spurious"]}
        r["flags"] = flags if r["configuration"] != "frozen" else []


def main_effects(recs):
    out = {}
    for factor in FACTORS:
        out[factor] = {}
        for model in MODELS:
            rs = [r for r in recs if r["model"] == model and CONFIG[r["configuration"]]["factor"] == factor]
            if not rs:
                continue
            ent = {}
            for pipe in ["all", "control", "realistic"]:
                q = [r for r in rs if pipe == "all" or r["pipeline"] == pipe]
                if not q:
                    continue
                dq = [r for r in q if r["change_from_frozen"]["delta_pct_of_true_top"] is not None]
                big = max(dq, key=lambda r: abs(r["change_from_frozen"]["delta_pct_of_true_top"])) if dq else None
                bigm = max(dq, key=lambda r: abs(r["change_from_frozen"]["delta_error_m"])) if dq else None
                cq = [r for r in q if r["change_from_frozen"]["accepted_in_zone_relative_change"] is not None]
                bigc = max(cq, key=lambda r: abs(r["change_from_frozen"]["accepted_in_zone_relative_change"])) if cq else None
                ent[pipe] = {
                    "records_compared": len(q), "records_with_both_estimates": len(dq),
                    "largest_abs_delta_pct_of_true_top": None if big is None else abs(big["change_from_frozen"]["delta_pct_of_true_top"]),
                    "largest_abs_delta_m": None if bigm is None else abs(bigm["change_from_frozen"]["delta_error_m"]),
                    "largest_delta_m_at": None if bigm is None else {"configuration": bigm["configuration"],
                                                                     "record": rid_of(bigm)},
                    "largest_at": None if big is None else {"configuration": big["configuration"], "record": rid_of(big),
                                                             "delta_m": big["change_from_frozen"]["delta_error_m"],
                                                             "delta_pct_of_true_top": big["change_from_frozen"]["delta_pct_of_true_top"],
                                                             "accepted_in_zone_frozen": big["change_from_frozen"]["accepted_in_zone_frozen"],
                                                             "accepted_in_zone": big["accepted_in_zone"]},
                    "median_abs_delta_pct_of_true_top": float(np.median([abs(r["change_from_frozen"]["delta_pct_of_true_top"])
                                                                          for r in dq])) if dq else None,
                    "status_changes": sum(r["change_from_frozen"]["status"] is not None for r in q),
                    "largest_abs_relative_count_change": None if bigc is None else abs(bigc["change_from_frozen"]["accepted_in_zone_relative_change"]),
                    "counts_rising_from_zero": sum(r["change_from_frozen"]["count_rises_from_zero"] for r in q),
                    "largest_abs_spurious_change": max((abs(r["change_from_frozen"]["spurious_change"]) for r in q
                                                        if r["change_from_frozen"]["spurious_change"] is not None), default=None),
                    "records_with_spurious_change": sum(bool(r["change_from_frozen"]["spurious_change"]) for r in q),
                    "records_flagged": {c: sum(c in r["flags"] for r in q) for c in "abc"}}
            ent["note"] = ("M4: delta_m is the change of the median error (m) and delta_pct_of_true_top the change of the "
                           "median relative error, in percentage points of the local true top") if model == "M4" else \
                ("delta_m is the change of the per-source estimate (m, depth below ground); delta_pct_of_true_top is "
                 "that change as % of the source's true top")
            out[factor][model] = ent
    return out


def flag_list(recs):
    flags = []
    for c in CONFIGS[1:]:
        rs = [r for r in recs if r["configuration"] == c["id"]]
        if not rs:
            continue
        tripped = sorted({f for r in rs for f in r["flags"]})
        by_model = {m: {k: sum(k in r["flags"] for r in rs if r["model"] == m) for k in "abc"}
                    for m in MODELS if any(r["model"] == m for r in rs)}
        if tripped:
            flags.append({"configuration": c["id"], "factor": c["factor"], "criteria_tripped": tripped,
                          "records_compared": len(rs), "records_tripping": {k: sum(k in r["flags"] for r in rs) for k in "abc"},
                          "by_model": by_model,
                          "models_tripping": {k: [m for m in by_model if by_model[m][k]] for k in "abc"}})
    return flags


# =====================================================================================================================
# Bookkeeping
# =====================================================================================================================
class Tee:
    def __init__(self, path, mode):
        self.f, self.out = open(path, mode), sys.stdout

    def write(self, s):
        self.out.write(s); self.f.write(s)

    def flush(self):
        self.out.flush(); self.f.flush()


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def versions():
    import harmonica, scipy, verde, xrft                                  # noqa: E401
    return {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
            "harmonica": harmonica.__version__, "verde": verde.__version__, "xrft": xrft.__version__}


def fmt(v, nd=0, unit=" m"):
    return "MISSED" if v is None else f"{v:,.{nd}f}{unit}"


def run_models(models, workers):
    ctx = mp.get_context("spawn")
    results = {}
    with ctx.Pool(workers) as pool:
        # ---- Phase 1: frozen configuration, every model, then the reproduction gate ----
        tasks = [(m, c, p, FROZEN["cell_m"], ["frozen"]) for m in models for c in MODEL_FUNCS[m][0]() for p in
                 ["realistic", "control"]]
        t0 = time.time()
        # imap, not imap_unordered: results come back in task order, so the records are written in the same order on
        # every run (the 16 Dec run used imap_unordered, which wrote them in worker completion order)
        out1 = list(pool.imap(run_task, tasks))
        wall1 = time.time() - t0
        for m in models:
            recs = [r for o in out1 if o["model"] == m for r in o["records"]]
            rows = GATES[m](recs)
            s = summarise_gate(rows)
            gref = {f"{o['pipeline']}|{inp}|{o['case']}": v for o in out1 if o["model"] == m
                    for inp, v in o["gradient_reference"].items()}
            results[m] = {"frozen_records": recs, "gate_rows": rows, "gate": s, "gradient_reference": gref,
                          "phase1_task_s": sum(o["fields_s"] + sum(o["score_s"].values()) for o in out1 if o["model"] == m)}
            worst = "n/a" if s["largest_abs_difference_m"] is None else f"{s['largest_abs_difference_m']:.3e} m"
            print(f"{m} reproduction gate: {'PASSED' if s['passed'] else 'FAILED'}. {s['estimates_within_0.5_m']} of "
                  f"{s['records_compared']} per-source estimates within 0.5 m, MISSED status matching "
                  f"{s['missed_status_matching']} of {s['records_compared']}; largest |difference| {worst}; "
                  f"counts matching {s['counts_matching']} of {s['counts_compared']}", flush=True)
        print(f"Phase 1 (frozen) wall clock {wall1:.0f} s for {', '.join(models)}", flush=True)
        # ---- Phase 2: the other configurations, only for models that passed ----
        go = [m for m in models if results[m]["gate"]["passed"]]
        tasks = []
        for m in go:
            for c in MODEL_FUNCS[m][0]():
                for p in ["realistic", "control"]:
                    tasks.append((m, c, p, FROZEN["cell_m"], GRAD_STEP_IDS))
                for cid in ["grid_cell_167_m", "grid_cell_100_m"]:
                    tasks.append((m, c, "realistic", CONFIG[cid]["cell_m"], [cid]))
        tasks.sort(key=lambda t: (t[0] != "M2", t[2] != "realistic"))
        t0 = time.time()
        out2 = list(pool.imap(run_task, tasks)) if tasks else []
        wall2 = time.time() - t0
        print(f"Phase 2 (other configurations) wall clock {wall2:.0f} s for {', '.join(go) or 'none'}", flush=True)
    for m in models:
        o2 = [o for o in out2 if o["model"] == m]
        results[m]["records"] = results[m]["frozen_records"] + [r for o in o2 for r in o["records"]]
        rt = {"frozen_phase1_fields_and_scoring_s": results[m]["phase1_task_s"],
              "fields_125_m_phase2_shared_by_gradient_cutoff_and_window_step_s":
                  sum(o["fields_s"] for o in o2 if o["cell_m"] == FROZEN["cell_m"])}
        for factor in FACTORS:
            ids = [c["id"] for c in CONFIGS if c["factor"] == factor]
            sc = sum(o["score_s"].get(cid, 0.0) for o in o2 for cid in ids)
            fl = sum(o["fields_s"] for o in o2 if factor == "grid_cell" and o["configurations"][0] in ids)
            rt[factor] = {"scoring_s": sc, "own_fields_s": fl, "total_s": sc + fl,
                          "per_configuration_s": {cid: sum(o["score_s"].get(cid, 0.0) for o in o2)
                                                  + sum(o["fields_s"] for o in o2 if o["configurations"] == [cid]) for cid in ids}}
        results[m]["runtime_s"] = rt
    return results, wall1 + wall2


def print_model(m, sec):
    recs = sec["records"]
    print(f"\n{'=' * 118}\n{m}: per-source estimate (depth below ground) by configuration. "
          f"{'M4: median error, % of local true top' if m == 'M4' else 'Cells: estimate (in-zone count) [flags]'}")
    keys = sorted({key_of(r) for r in recs}, key=lambda k: (k[1], k[2], k[3], k[4], k[5]))
    by = {(key_of(r), r["configuration"]): r for r in recs}
    cids = [c["id"] for c in CONFIGS]
    short = {"frozen": "frozen", "gradient_cutoff_0.01": "f=0.01", "gradient_cutoff_0.02": "f=0.02",
             "gradient_cutoff_0.05": "f=0.05", "window_step_20_cells": "step 20", "window_step_5_cells": "step 5",
             "window_step_1_cell": "step 1", "grid_cell_167_m": "167 m", "grid_cell_100_m": "100 m"}
    print(f"{'pipeline':<10}{'input':<10}{'case':<18}{'source':<9}{'method':<25}" + "".join(f"{short[c]:>17}" for c in cids))
    for k in keys:
        cells = ""
        for c in cids:
            r = by.get((k, c))
            if r is None:
                cells += "-".rjust(17)
                continue
            if m == "M4":
                v = "none" if r["missed"] else f"{r['error_pct_of_true_top']:+.1f}% ({r['accepted_in_zone']})"
            else:
                v = "MISSED" if r["missed"] else f"{r['estimate_m']:.0f} ({r['accepted_in_zone']})"
            if r["flags"]:
                v += "[" + "".join(r["flags"]) + "]"
            cells += v.rjust(17)
        print(f"{k[1]:<10}{k[2]:<10}{k[3]:<18}{k[4]:<9}{k[5]:<25}" + cells)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("models", nargs="*", default=[])
    ap.add_argument("--fresh", action="store_true", help="start a new JSON and log (implied when no model is named)")
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    models = a.models or MODELS
    fresh = a.fresh or not a.models
    sys.stdout = Tee(LOG, "w" if fresh else "a")
    T = time.time()
    now = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")
    print(f"scripts/analyses/sensitivity_window_cell.py, part run {now}: models {', '.join(models)}; {'fresh' if fresh else 'merged into'} "
          f"{OUT_JSON}; {a.workers} worker processes; versions {versions()}")
    print("Frozen rules unchanged. One factor at a time. Pre-registered flags: (a) estimate moves by more than 5% of the "
          "true top; (b) MISSED <-> found; (c) accepted count changes by more than 50%. Provisional until "
          "independently checked.\n", flush=True)
    results, wall = run_models(models, a.workers)

    old = {} if fresh else (json.load(open(OUT_JSON)) if os.path.exists(OUT_JSON) else {})
    model_sections = old.get("models", {})
    for m in models:
        sec = results[m]
        recs = sec["records"]
        if sec["gate"]["passed"]:
            apply_changes(recs)
        model_sections[m] = {
            "scorer_reproduced": SCORER[m], "case": "CAMDE-Itakpe",
            "reproduction_gate": {**sec["gate"], "tolerance": ("0.5 m on every per-source estimate; MISSED status exact"
                                                               if m != "M4" else
                                                               "median relative error within 0.5 m / deepest local true "
                                                               "top in the scoring area; MISSED (no solution) exact"),
                                  "rows": sec["gate_rows"]},
            "sensitivity_run": sec["gate"]["passed"],
            "records": recs if sec["gate"]["passed"] else sec["frozen_records"],
            "runtime_s": sec["runtime_s"],
            "gradient_reference_diagnostic": {
                "what": "the reference of the gradient cutoff (Euler: map maximum of |grad T|; SPI: map maximum of the "
                        "analytic signal, the same quantity) at the frozen 125 m cell, per pipeline, input and case: its "
                        "value, where it sits, whether it is within 5 cells of the grid edge, and the largest value "
                        "inside the square where solutions are kept. Descriptive only; added after the first run.",
                "values": sec["gradient_reference"]},
            "run_utc": now,
            "provenance": {"inputs_sha256": {p: sha256(p) for p in INPUTS[m] + STORED[m]}}}
        if m == "M4":
            tol, deepest = m4_gate_tolerance()
            model_sections[m]["reproduction_gate"]["m4_relative_tolerance"] = tol
            model_sections[m]["reproduction_gate"]["m4_deepest_local_true_top_m"] = deepest
        if sec["gate"]["passed"]:
            print_model(m, {"records": recs})
            gr = sec["gradient_reference"]
            at_edge = sum(v["within_5_cells_of_grid_edge"] for v in gr.values())
            print(f"{m} gradient-cutoff reference (frozen 125 m cell): map maximum within 5 cells of the grid edge in "
                  f"{at_edge} of {len(gr)} field sets; inner-square maximum / map maximum from "
                  f"{min(v['inner_max_over_map_max'] for v in gr.values()):.3f} to "
                  f"{max(v['inner_max_over_map_max'] for v in gr.values()):.3f}; the 2% cutoff (factor level) is "
                  f"{100 * min(v['cutoff_2pct_over_inner_max'] for v in gr.values()):.1f}% to "
                  f"{100 * max(v['cutoff_2pct_over_inner_max'] for v in gr.values()):.1f}% of the inner-square maximum")
        else:
            print(f"\n{m}: reproduction gate FAILED; sensitivity not run for {m}.")

    all_recs = [r for m in MODELS if m in model_sections and model_sections[m]["sensitivity_run"]
                for r in model_sections[m]["records"]]
    effects = main_effects(all_recs)
    flags = flag_list(all_recs)
    flagged = [{"configuration": r["configuration"], "record": rid_of(r), "criteria": r["flags"],
                **{k: r["change_from_frozen"][k] for k in ["delta_error_m", "delta_pct_of_true_top", "status",
                                                           "accepted_in_zone_frozen", "accepted_in_zone_change"]},
                "estimate_m": r["estimate_m"], "missed": r["missed"], "accepted_in_zone": r["accepted_in_zone"]}
               for r in all_recs if r["flags"]]
    rt_factor = {f: sum(model_sections[m]["runtime_s"][f]["total_s"] for m in model_sections
                        if f in model_sections[m]["runtime_s"]) for f in FACTORS}

    # ---- Print main effects and flags ----
    print(f"\n{'=' * 118}\nMAIN EFFECTS per factor (all models run so far). Largest |change| of a per-source estimate from "
          f"the frozen configuration, m and % of the true top (M4: median error, percentage points of the local true top). "
          "The largest in m and the largest in % can be different records; 'largest at' names the largest in %.")
    print(f"{'factor':<17}{'model':<6}{'pipeline':<11}{'largest |delta|':>17}{'% of top':>10}{'median |%|':>11}"
          f"{'status chg':>11}{'(a)':>6}{'(b)':>6}{'(c)':>6}{'max|d spur|':>12}   largest at")
    for factor in FACTORS:
        for m in MODELS:
            if m not in effects[factor]:
                continue
            for pipe in ["control", "realistic"]:
                e_ = effects[factor][m].get(pipe)
                if not e_:
                    continue
                at = e_["largest_at"]
                print(f"{factor:<17}{m:<6}{pipe:<11}{'n/a' if e_['largest_abs_delta_m'] is None else format(e_['largest_abs_delta_m'], ',.0f') + ' m':>17}"
                      f"{'' if e_['largest_abs_delta_pct_of_true_top'] is None else format(e_['largest_abs_delta_pct_of_true_top'], '.1f') + '%':>10}"
                      f"{'' if e_['median_abs_delta_pct_of_true_top'] is None else format(e_['median_abs_delta_pct_of_true_top'], '.1f') + '%':>11}"
                      f"{e_['status_changes']:>11}{e_['records_flagged']['a']:>6}{e_['records_flagged']['b']:>6}"
                      f"{e_['records_flagged']['c']:>6}{'n/a' if e_['largest_abs_spurious_change'] is None else e_['largest_abs_spurious_change']:>12}   "
                      + ("" if at is None else f"{at['configuration']}: {at['record']} "
                                               f"(in-zone count {at['accepted_in_zone_frozen']} -> {at['accepted_in_zone']})"))
    print("\nFLAGS (pre-registered criteria; records tripping each):")
    for f in flags:
        print(f"  {f['configuration']:<22} tripped {','.join(f['criteria_tripped']):<6} of {f['records_compared']} records: "
              f"(a) {f['records_tripping']['a']}, (b) {f['records_tripping']['b']}, (c) {f['records_tripping']['c']}; "
              f"models (a) {f['models_tripping']['a']}, (b) {f['models_tripping']['b']}, (c) {f['models_tripping']['c']}")
    unflagged = [c["id"] for c in CONFIGS[1:] if c["id"] not in {f["configuration"] for f in flags}
                 and any(r["configuration"] == c["id"] for r in all_recs)]
    print(f"  not flagged: {', '.join(unflagged) or 'none'}")
    print("\nRuntime per factor (summed task seconds over the models run so far; workers in parallel): " +
          "; ".join(f"{f} {rt_factor[f]:.0f} s" for f in FACTORS))

    out = {"title": "Sensitivity of M1 to M5 to the gradient cutoff, window step and grid cell",
           "case": "CAMDE-Itakpe", "status": "provisional: every number here is provisional until independently checked",
           "frozen_rules_unchanged": "The frozen Euler, SPI and gridding rules in docs/protocol.md are not changed. This is a "
                                     "sensitivity study; the frozen configuration is the reference.",
           "depth_frame": "every depth is below ground (sensor clearance 80 m) unless a key says below_sensor",
           "rules": __doc__,
           "pre_registered_flags": {"a": "per-source estimate moves by more than 5% of that source's true top (M4: median "
                                         "relative error moves by more than 5 percentage points of the local true top)",
                                    "b": "changes between MISSED and found",
                                    "c": "accepted-solution count (in the source's zone; M4: within 11 km) changes by "
                                         "more than 50%; a count rising from zero counts",
                                    "threshold_a_pct_of_true_top": FLAG_A_PCT_OF_TRUE_TOP,
                                    "threshold_c_relative_count_change": FLAG_C_RELATIVE_COUNT_CHANGE},
           "configurations": {c["id"]: c for c in CONFIGS},
           "not_re_run": {"window_step": "SPI (does not use the Euler window)",
                          "grid_cell": "control pipeline (fields do not pass through survey gridding; M4's control grid "
                                       "exists only at 125 m)"},
           "not_run_configurations": [],
           "record_keys": {"estimate_m": "per-source estimate, depth below ground (m); M4: median depth of all solutions",
                           "error_m": "estimate - true top (m); M4: median of (depth - local true top)",
                           "error_pct_of_true_top": "100 x error / true top; M4: 100 x median relative error",
                           "accepted_in_zone": "accepted solutions credited to the source (rule v2 zone, post hoc; M4: "
                                               "all within 11 km); the count of flag (c)",
                           "accepted_on_map": "accepted solutions of that method on the whole map (M3 to M5: within 11 km)",
                           "spurious": "accepted solutions outside every source's zone (M4: not defined)",
                           "change_from_frozen": "this configuration minus the frozen one, same model, pipeline, input, "
                                                 "case, source and method",
                           "flags": "pre-registered criteria tripped by this record"},
           "models": model_sections, "main_effects": effects, "flags": flags, "flagged_records": flagged,
           "runtime_per_factor_s": rt_factor,
           "provenance": {"script": "scripts/analyses/sensitivity_window_cell.py", "versions": versions(),
                          "code_sha256": {p: sha256(p) for p in ["scripts/analyses/sensitivity_window_cell.py", "src/camde/baselines.py", "src/camde/gridding.py",
                                                                 "src/camde/core.py", "src/camde/itakpe/m2.py", "src/camde/itakpe/m3.py", "src/camde/itakpe/m4.py", "src/camde/itakpe/m5.py",
                                                                 "src/camde/scoring.py", "src/camde/itakpe/sources.py"]}}}
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=1)
    print(f"wrote {OUT_JSON}")
    run = [m for m in MODELS if m in model_sections]
    passed = [m for m in run if model_sections[m]["reproduction_gate"]["passed"]]
    worst = {m: model_sections[m]["reproduction_gate"]["largest_abs_difference_m"] for m in run}
    print(f"SUMMARY: models in {OUT_JSON}: {', '.join(run)}; reproduction gate passed {len(passed)} of {len(run)} "
          f"({', '.join(passed) or 'none'}; largest |difference| " +
          ", ".join(f"{m} {'n/a' if worst[m] is None else format(worst[m], '.2e')} m" for m in run) + "); "
          f"{len({r['configuration'] for r in all_recs}) - 1} non-frozen configurations run, {len(flags)} of them flagged; "
          f"records tripping (a) {sum('a' in r['flags'] for r in all_recs)}, (b) {sum('b' in r['flags'] for r in all_recs)}, "
          f"(c) {sum('c' in r['flags'] for r in all_recs)}; this part {time.time() - T:.0f} s wall clock; "
          f"provisional until independently checked")
    sys.stdout.flush()


if __name__ == "__main__":
    main()
