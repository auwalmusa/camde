"""Baseline depth-estimation methods for CAMDE, shared by every model and every validation test.

Euler deconvolution follows Thompson (1982, doi:10.1190/1.1441278) and its 3D grid form in
Reid et al. (1990, doi:10.1190/1.1442774). The least-squares solver is CAMDE's own (euler_system);
scripts/validation/validate_euler_si0.py checks it against Harmonica's EulerDeconvolution. The window is a square of
grid cells, and a solution is rejected when its depth uncertainty exceeds 15% of its depth: both as in the standard
Euler of Oasis montaj, where 15% is the default (Seequent help, E3DECON GX). A solution outside its window is also
rejected, a traditional test (FitzGerald et al. 2004, p. 463, doi:10.1016/j.cageo.2004.03.006).
"""
import harmonica as hm
import numpy as np


def exact_derivatives(forward, e, n, u, h=1.0):
    """Field and its three derivatives by central differences of the forward model itself."""
    return {
        "field": forward(e, n, u),
        "de": (forward(e + h, n, u) - forward(e - h, n, u)) / (2 * h),
        "dn": (forward(e, n + h, u) - forward(e, n - h, u)) / (2 * h),
        "du": (forward(e, n, u + h) - forward(e, n, u - h)) / (2 * h),
    }


def euler_system(e, n, u, de, dn, du, field=None, si=0):
    """Euler's homogeneity equation in linear least-squares form, one window.
    SI > 0 (Thompson 1982; Reid et al. 1990):  x0 Tx + y0 Ty + z0 Tz + N B = x Tx + y Ty + z Tz + N T
    SI = 0, contact (Reid et al. 1990): the base level drops out and an offset A is introduced:
                                               x0 Tx + y0 Ty + z0 Tz + A   = x Tx + y Ty + z Tz
    Returns the solution vector and its covariance s^2 (G^T G)^-1, s^2 = SSR / (m - 4)."""
    e, n, u, de, dn, du = (np.ravel(a) for a in (e, n, u, de, dn, du))
    G = np.column_stack([de, dn, du, np.full_like(de, float(si) if si else 1.0)])
    b = e * de + n * dn + u * du + (si * np.ravel(field) if si else 0.0)
    p, _, rank, _ = np.linalg.lstsq(G, b, rcond=None)
    r = b - G @ p
    s2 = float(r @ r) / max(len(b) - 4, 1)
    return p, s2 * np.linalg.pinv(G.T @ G), rank


def euler_si0(e, n, u, de, dn, du):
    """Euler for a contact, SI = 0 with the offset A of Reid et al. (1990). Harmonica 0.7.0 has no SI 0."""
    p, cov, rank = euler_system(e, n, u, de, dn, du, si=0)
    return p[0], p[1], p[2], (np.sqrt(abs(cov[2, 2])) if rank == 4 else np.inf)


# Gradient cutoff removed post hoc on 17 Dec 2026: min_gradient_fraction defaults to 0.0, so no
# window is skipped for low gradient. It was 0.02 (skip a window whose largest gradient is under 2% of the map maximum);
# pass min_gradient_fraction=0.02 to reproduce that (those results: cases/itakpe/archive/frozen_cutoff_2pct/).
def windowed_euler(fields, e, n, u, si, window, step, spacing, inner,
                   max_rel_depth_sd=0.15, min_gradient_fraction=0.0):
    """Moving-window Euler deconvolution. Returns accepted (easting, northing, depth below ground)."""
    sols = []
    gmax = np.hypot(np.hypot(fields["de"], fields["dn"]), fields["du"]).max()
    ny, nx = e.shape
    half = window * spacing / 2
    for i in range(0, ny - window + 1, step):
        for j in range(0, nx - window + 1, step):
            s = (slice(i, i + window), slice(j, j + window))
            ce, cn = e[s].mean(), n[s].mean()
            if abs(ce) > inner or abs(cn) > inner:
                continue
            grad = np.hypot(np.hypot(fields["de"][s], fields["dn"][s]), fields["du"][s])
            if grad.max() < min_gradient_fraction * gmax:
                continue
            # Our solver for every SI: identical to Harmonica's EulerDeconvolution where Harmonica works
            # (scripts/validation/validate_euler_si0.py: to 3e-8 m), and an exactly singular window (rank < 4, which
            # makes Harmonica raise an error) gives no solution instead of an arbitrary one.
            p, cov, rank = euler_system(e[s], n[s], u[s], fields["de"][s], fields["dn"][s], fields["du"][s],
                                        fields["field"][s], si)
            if rank < 4:
                continue
            x0, y0, z0 = p[:3]
            sd = np.sqrt(abs(cov[2, 2]))
            depth = -z0
            if (z0 < u[s].min() and depth > 0 and sd / depth < max_rel_depth_sd
                    and abs(x0 - ce) <= half and abs(y0 - cn) <= half):
                sols.append((x0, y0, depth))
    return np.array(sols).reshape(-1, 3)


# ---- Source Parameter Imaging (SPI), local-wavenumber method -----------------------------------
# Thurston & Smith (1997, doi:10.1190/1.1444190): depth from the peak of the local wavenumber.
# Peak relation k_max = (N + 1) / h, N = Euler structural index (Salem & Smith 2005,
# doi:10.1111/j.1365-2478.2005.00435.x; restated as eq. 2 in Salem et al. 2014, Interpretation 2(4),
# SJ1-SJ8, doi:10.1190/INT-2013-0196.1).
# So: contact h = 1/k, thin sheet h = 2/k, horizontal cylinder (to centre) h = 3/k
# (the three iSPI models, Smith et al. 1998, doi:10.1046/j.1365-2478.1998.00084.x).
# Grid form: local wavenumber = total horizontal derivative of the tilt angle
# (tilt: Miller & Singh 1994, doi:10.1016/0926-9851(94)90022-1; equivalence to the local wavenumber:
# Verduzco et al. 2004, doi:10.1190/1.1651454), computed by the chain rule from second derivatives.
SPI_MODELS = {"contact": 1, "thin sheet": 2, "horizontal cylinder": 3}


def tilt(fields):
    """Tilt angle arctan(Tz / |grad_h T|), in [-pi/2, pi/2], so it never wraps."""
    return np.arctan2(fields["du"], np.hypot(fields["de"], fields["dn"]))


def local_wavenumber(d1, d2, delta, eps=1e-30):
    """|grad_h tilt| from first derivatives d1 (de, dn, du) and second derivatives d2
    (ee, en, nn, ue, un), by the chain rule rather than by differencing the tilt itself.
    The tilt folds where the horizontal gradient is zero, so differencing it there gives spurious
    drops; the chain-rule form is smooth through the fold and in 2D reduces exactly to the
    Thurston & Smith (1997) expression |Tx*Tzx - Tz*Txx| / (Tx^2 + Tz^2)."""
    tx, ty, tz = d1["de"], d1["dn"], d1["du"]
    h0 = np.hypot(tx, ty)
    h = np.maximum(h0, eps)
    hx = (tx * d2["ee"] + ty * d2["en"]) / h
    hy = (tx * d2["en"] + ty * d2["nn"]) / h
    den = h ** 2 + tz ** 2
    k = np.hypot((h * d2["ue"] - tz * hx) / den, (h * d2["un"] - tz * hy) / den)
    # Near a point where the horizontal gradient vanishes (directly over a symmetric source, e.g. a dike
    # after RTP), its direction is set by noise and the expression above becomes unstable. There we use the
    # limit |grad H| / |Tz| with |grad H| the largest absolute eigenvalue of the horizontal Hessian (in 2D
    # exactly the Thurston & Smith value |Txx / Tz|), wherever the gradient is smaller than the curvature
    # would produce over the distance delta (5 m on exact data, half a grid cell on grids).
    mean, rad = (d2["ee"] + d2["nn"]) / 2, np.hypot((d2["ee"] - d2["nn"]) / 2, d2["en"])
    sigma = np.maximum(np.abs(mean + rad), np.abs(mean - rad))
    near = h0 <= sigma * delta
    return np.where(near, sigma / np.maximum(np.abs(tz), eps), k)


def local_wavenumber_exact(forward, e, n, u, h_inner=1.0, h_outer=5.0):
    """Local wavenumber with every derivative taken from the forward model itself."""
    d = lambda x, y: exact_derivatives(forward, x, y, u, h_inner)
    c, xp, xm, yp, ym = d(e, n), d(e + h_outer, n), d(e - h_outer, n), d(e, n + h_outer), d(e, n - h_outer)
    dx = lambda k: (xp[k] - xm[k]) / (2 * h_outer)
    dy = lambda k: (yp[k] - ym[k]) / (2 * h_outer)
    d2 = {"ee": dx("de"), "nn": dy("dn"), "en": (dy("de") + dx("dn")) / 2, "ue": dx("du"), "un": dy("du")}
    return local_wavenumber(c, d2, delta=h_outer)


def local_wavenumber_grid(fields, spacing):
    """Local wavenumber from gridded first derivatives; second derivatives by central differences."""
    g = lambda k: np.gradient(fields[k], spacing)          # returns (d/dn, d/de)
    (de_n, de_e), (dn_n, dn_e), (du_n, du_e) = g("de"), g("dn"), g("du")
    d2 = {"ee": de_e, "nn": dn_n, "en": (de_n + dn_e) / 2, "ue": du_e, "un": du_n}
    return local_wavenumber(fields, d2, delta=spacing / 2)


def blakely_simpson_peaks(g, level=4):
    """Grid maxima after Blakely & Simpson (1986, doi:10.1190/1.1442197): a node is counted as a
    maximum in each of four directions (two axes, two diagonals) where it exceeds both neighbours.
    Returns a boolean mask of nodes that are maxima in at least `level` directions."""
    c = g[1:-1, 1:-1]
    count = np.zeros(c.shape, dtype=int)
    ny, nx = g.shape
    for di, dj in [(0, 1), (1, 0), (1, 1), (1, -1)]:
        fwd = g[1 + di:ny - 1 + di, 1 + dj:nx - 1 + dj]
        bwd = g[1 - di:ny - 1 - di, 1 - dj:nx - 1 - dj]
        count += (c > fwd) & (c > bwd)
    mask = np.zeros(g.shape, dtype=bool)
    mask[1:-1, 1:-1] = count >= level
    return mask


def _fit_crest(h, y, nm):
    """Least squares of y = nm d / ((h - h0)^2 + d^2) with analytic Jacobian. Returns d, h0 and the standard
    error of d relative to d, from the usual covariance s^2 (J^T J)^-1 with s^2 = SSR / (m - 2)."""
    from scipy.optimize import least_squares
    def res(p):
        d, h0 = p
        return nm * d / ((h - h0) ** 2 + d ** 2) - y
    def jac(p):
        d, h0 = p
        D = (h - h0) ** 2 + d ** 2
        return np.column_stack([nm * (D - 2 * d ** 2) / D ** 2, nm * d * 2 * (h - h0) / D ** 2])
    try:
        r = least_squares(res, x0=[nm / y.max(), 0.0], jac=jac, method="lm")
    except ValueError:
        return None
    J = jac(r.x)
    dof = len(y) - 2
    s2 = float(r.fun @ r.fun) / dof
    try:
        cov = s2 * np.linalg.inv(J.T @ J)
    except np.linalg.LinAlgError:
        return None
    d, h0 = r.x
    return d, h0, (np.sqrt(max(cov[0, 0], 0.0)) / d if d > 0 else np.inf)


def spi_solutions(k, e, n, mask=None, models=None, max_rel_se=0.15):
    """SPI depth solutions. Crest, strike and fit follow the USGS LOCDEP procedure (Phillips 1997, USGS
    Open-File Report 97-725; procedure as described by Casto 2001, USGS Open-File Report 01-505):
      crest   a node that is the maximum of its 5 x 5 window
      strike  the narrowest cross-section through the crest is taken as perpendicular to strike
              (Roest et al. 1992); here, the grid direction (2 axes, 2 diagonals) of most negative curvature
      fit     the 5 nodes across strike (node count ours: not found in Casto 2001), least-squares fitted to the 2D curve k = n d / ((h - h0)^2 + d^2),
              free parameters d (depth below the sensor) and h0 (horizontal offset), n fixed by the model
              (contact 1, thin sheet 2, horizontal cylinder 3). Casto (2001, about p. 56) gives the contact curve
              k = d / (h^2 + d^2); the offset h0 and the factor n are ours
      accept  standard error of d at most 15% of d (the threshold Casto 2001 used with LOCDEP, p. 71), d > 0,
              and |h0| at most two node steps (ours: not found in Casto 2001 or the Phillips 1997 report)
    Returns {model: array of (easting, northing, depth below sensor, relative SE, k at crest)}."""
    from scipy.ndimage import maximum_filter
    models = models or SPI_MODELS
    sp = e[0, 1] - e[0, 0]
    ny, nx = k.shape
    crest = (k == maximum_filter(k, size=5, mode="constant", cval=-np.inf))
    crest[:2, :] = crest[-2:, :] = False
    crest[:, :2] = crest[:, -2:] = False
    if mask is not None:
        crest &= mask
    dirs = [(0, 1, 1.0), (1, 0, 1.0), (1, 1, np.sqrt(2)), (1, -1, np.sqrt(2))]
    out = {m: [] for m in models}
    steps = np.arange(-2, 3)
    for j, i in np.argwhere(crest):
        k0 = k[j, i]
        curv = [(k[j + dj, i + di] + k[j - dj, i - di] - 2 * k0) / (f * sp) ** 2 for dj, di, f in dirs]
        dj, di, f = dirs[int(np.argmin(curv))]
        h = steps * f * sp
        y = np.array([k[j + s * dj, i + s * di] for s in steps])
        unit = np.array([di, dj]) / np.hypot(di, dj)
        hk, yk = h / 1000.0, y * 1000.0                      # kilometres and 1/km: well-conditioned
        for model, nm in models.items():
            fit = _fit_crest(hk, yk, nm)
            if fit is None:
                continue
            d, h0, rel = fit
            if d > 0 and rel <= max_rel_se and abs(h0) <= 2 * f * sp / 1000.0:
                out[model].append((e[j, i] + 1000 * h0 * unit[0], n[j, i] + 1000 * h0 * unit[1], 1000 * d, rel, k0))
    return {m: np.array(v).reshape(-1, 5) for m, v in out.items()}
