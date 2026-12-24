"""Validate minimum-curvature gridding against ground truth, and compare it with the cubic gridding it replaces.

The exact field is known everywhere, so gridding error is measured directly: grid the survey samples,
then compare the grid and its derivatives with the exact field and exact derivatives at every node.
Tests: M1, and M2 at d/z = 2 (the most crowded case).

The curvature weight alpha is chosen BLIND, by 5-fold spatial cross-validation on the block medians alone
(held-out blocks of 500 m, one line spacing, so each held-out area is about the size of the gap the gridder
really has to fill), as Verde does for its gridders (spatial blocks: Roberts et al. 2017, Ecography 40(8)
913-929). Truth is consulted only afterwards, to check the blind choice.
The bilinear-versus-bicubic operator comparison is kept in cases/itakpe/archive/gridding_operator_comparison_log.txt.
"""
import json
import time

import numpy as np
import verde as vd

from camde import baselines, checks, core, gridding
from camde.itakpe import m2
from camde.itakpe.paths import DATA, VALIDATION

t1 = json.load(open(f"{DATA}/m1_truth.json"))
inc, dec, F = t1["field"]["inclination_deg"], t1["field"]["declination_deg"], t1["field"]["total_nT"]
mvec, _ = core.induced_magnetization(t1["susceptibility_SI"], F, inc, dec)
MAG = tuple(np.atleast_1d(c) for c in mvec)
SPACING = 125.0
ALPHAS = [1.0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-6]   # tested; the choice is blind (cross-validation)


def case(name, prisms, x, y, values, hw, inner):
    e, n = vd.grid_coordinates((-hw, hw, -hw, hw), spacing=SPACING)
    u = np.full_like(e, core.SURVEY["terrain_clearance_m"])
    mag = tuple(np.repeat(c, len(prisms)) for c in MAG)
    fwd = lambda a, b, c: core.total_field_anomaly((a, b, c), np.array(prisms), mag, inc, dec)
    exact = baselines.exact_derivatives(fwd, e, n, u)
    win = (np.abs(e) <= inner) & (np.abs(n) <= inner)
    peak = np.abs(exact["field"][win]).max()
    out = {}
    print(f"\n{name}: exact anomaly peak {peak:.2f} nT; errors inside the {inner / 1000:.1f} km window")
    print(f"{'method':<30}{'field max':>11}{'field rms':>11}{'d/dz max':>12}{'d/dz rms':>12}{'seconds':>9}")
    # Blind choice of alpha: spatial cross-validation on the block medians
    (bx, by), bv = vd.BlockReduce(np.median, spacing=SPACING).filter((x, y), values)
    folds = list(vd.BlockKFold(spacing=500.0, n_splits=5, shuffle=True, random_state=0).split(np.column_stack([bx, by])))
    cv, se = {}, {}
    for a in ALPHAS:
        per_fold = []
        for tr, te in folds:
            z = gridding.minimum_curvature(bx[tr], by[tr], bv[tr], e, n, a)
            P, keep = gridding._bicubic(bx[te], by[te], e[0, 0], n[0, 0], SPACING, *e.shape)
            per_fold.append(np.sqrt(np.mean((P @ z.ravel() - bv[te][keep]) ** 2)))
        cv[a], se[a] = float(np.mean(per_fold)), float(np.std(per_fold, ddof=1) / np.sqrt(len(per_fold)))
    best = min(cv, key=cv.get)
    # One-standard-error rule (Hastie, Tibshirani & Friedman 2009, Elements of Statistical Learning, sec. 7.10):
    # the smoothest alpha whose CV error is within one standard error of the minimum.
    chosen = max(a for a in ALPHAS if cv[a] <= cv[best] + se[best])
    print("  CV RMSE +/- SE (nT): " + ", ".join(f"1e{int(np.log10(a))}: {cv[a]:.4f}+/-{se[a]:.4f}" for a in ALPHAS))
    print(f"  CV minimum at a = 1e{int(np.log10(best))}; one-standard-error rule chooses a = 1e{int(np.log10(chosen))}")
    out["cv_rmse_nT"] = {str(a): [cv[a], se[a]] for a in ALPHAS}
    out["alpha_cv_minimum"] = best; out["alpha_chosen_one_se_rule"] = chosen
    runs = [("cubic (old)", "cubic", None, None)]
    runs += [(f"min curv, a=1e{int(np.log10(a))}" + (" (1-SE choice)" if a == chosen else ""), "mincurv", a, "bicubic")
             for a in ALPHAS]
    for label, method, alpha, op in runs:
        t0 = time.time()
        g = (gridding.grid_survey(x, y, values, e, n, method, alpha, op) if alpha
             else gridding.grid_survey(x, y, values, e, n, method))
        f = gridding.realistic_fields(g)
        dt = time.time() - t0
        ef = np.abs(f["field"] - exact["field"])[win]
        ez = np.abs(f["du"] - exact["du"])[win]
        out[label] = {"field_max_nT": float(ef.max()), "field_rms_nT": float(np.sqrt((ef ** 2).mean())),
                      "dz_max_nT_per_m": float(ez.max()), "dz_rms_nT_per_m": float(np.sqrt((ez ** 2).mean()))}
        print(f"{label:<30}{ef.max():>11.3f}{np.sqrt((ef ** 2).mean()):>11.4f}{ez.max():>12.5f}"
              f"{np.sqrt((ez ** 2).mean()):>12.6f}{dt:>9.1f}")
    return out


d1 = np.loadtxt(f"{DATA}/m1_survey.csv", delimiter=",", skiprows=1)
res = {"M1": case("M1", [t1["prism_wesnbt_m"]], d1[:, 2], d1[:, 3], d1[:, 5], 10_000, 7_500)}
d2 = np.load(f"{DATA}/m2_survey.npz")
pa, pb, _ = m2.configuration(2)
res["M2 d/z=2"] = case("M2, d/z = 2", [pa, pb], d2["easting_m"], d2["northing_m"],
                       d2["tfa_A_r2"] + d2["tfa_B_r2"], 14_000, 11_000)
json.dump(res, open(f"{VALIDATION}/gridding_validation.json", "w"), indent=1)

criteria = []
for name, r in res.items():
    chosen = r["alpha_chosen_one_se_rule"]
    criteria.append((f"{name}, blind choice of alpha is the frozen one", chosen == gridding.ALPHA,
                     f"chosen {chosen:g}, frozen {gridding.ALPHA:g}"))
    new = next(v for k, v in r.items() if k.startswith(f"min curv, a=1e{int(np.log10(gridding.ALPHA))}"))
    for key, old in r["cubic (old)"].items():
        criteria.append((f"{name}, {key} lower than cubic gridding", new[key] < old, f"{new[key]:.3g} against {old:.3g}"))
checks.finish(criteria)
