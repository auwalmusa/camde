"""Survey gridding for CAMDE: minimum curvature, a widely used method, plus the shared realistic pipeline.

Minimum curvature (Briggs 1974, Geophysics 39(1) 39-48, doi:10.1190/1.1440410): the grid minimises the
total squared curvature, the integral of (Laplacian z)^2, while honouring the observations, which need not
sit on grid nodes. Briggs solved the finite-difference equations by iteration, and programs built on his
algorithm are widely used (Smith & Wessel 1990, p. 294, doi:10.1190/1.1442837). A direct solution is not new
either: Sandwell (1987, doi:10.1029/GL014i002p00139) reached the same surface with Green functions. Here the
equations are solved directly as one sparse least-squares problem:

    minimise  || P z - d ||^2  +  alpha * || L z ||^2

  P      Keys (1981) cubic convolution from the 16 grid nodes around each observation (off-node data
         allowed). A bilinear operator was tried first and rejected: it forces the surface to be piecewise
         flat at each datum, so the error grew as alpha fell (that comparison is kept in
         cases/itakpe/archive/gridding_operator_comparison_log.txt).
  L      five-point Laplacian at interior nodes; second difference along the edge at edge nodes
  alpha  curvature weight. alpha -> 0 is Briggs' exact-interpolation limit, but exact fitting turns small
         inconsistencies in block medians (blocks where flight and tie lines cross) into wiggles. alpha is
         therefore chosen blind, by 5-fold spatial cross-validation on the block medians with the
         one-standard-error rule (Hastie, Tibshirani & Friedman 2009, sec. 7.10). On M1 and M2 both choose
         1e-2. The rule was adopted after truth errors had been seen, and this is recorded as such.

Data are block-median reduced to the grid spacing first, as before (median position and median value).
"""
import harmonica as hm
import numpy as np
import scipy.sparse as sp
import verde as vd
import xarray as xr
import xrft
from scipy.sparse.linalg import spsolve

# Chosen blind: spatial cross-validation + one-standard-error rule, M1 and M2 (scripts/validation/validate_gridding.py)
ALPHA = 1e-2


def _laplacian(ny, nx):
    """Rows of the curvature operator on an ny x nx grid, flattened row-major (index = j*nx + i)."""
    idx = np.arange(ny * nx).reshape(ny, nx)
    rows, cols, vals, r = [], [], [], 0
    for j in range(ny):
        for i in range(nx):
            interior_x, interior_y = 0 < i < nx - 1, 0 < j < ny - 1
            if interior_x and interior_y:                          # 5-point Laplacian
                stencil = [(j, i, -4.0), (j, i - 1, 1.0), (j, i + 1, 1.0), (j - 1, i, 1.0), (j + 1, i, 1.0)]
            elif interior_x:                                       # south or north edge: along-edge curvature
                stencil = [(j, i, -2.0), (j, i - 1, 1.0), (j, i + 1, 1.0)]
            elif interior_y:                                       # west or east edge
                stencil = [(j, i, -2.0), (j - 1, i, 1.0), (j + 1, i, 1.0)]
            else:
                continue                                           # corners: no curvature row
            for jj, ii, v in stencil:
                rows.append(r); cols.append(idx[jj, ii]); vals.append(v)
            r += 1
    return sp.csr_matrix((vals, (rows, cols)), shape=(r, ny * nx))


def _bilinear(x, y, x0, y0, spacing, ny, nx):
    """Observation operator: each datum as a bilinear blend of the four surrounding nodes."""
    fx, fy = (x - x0) / spacing, (y - y0) / spacing
    keep = (fx >= 0) & (fx <= nx - 1) & (fy >= 0) & (fy <= ny - 1)
    fx, fy = fx[keep], fy[keep]
    i0 = np.minimum(np.floor(fx).astype(int), nx - 2); j0 = np.minimum(np.floor(fy).astype(int), ny - 2)
    tx, ty = fx - i0, fy - j0
    rows = np.repeat(np.arange(len(fx)), 4)
    cols = np.column_stack([j0 * nx + i0, j0 * nx + i0 + 1, (j0 + 1) * nx + i0, (j0 + 1) * nx + i0 + 1]).ravel()
    vals = np.column_stack([(1 - tx) * (1 - ty), tx * (1 - ty), (1 - tx) * ty, tx * ty]).ravel()
    return sp.csr_matrix((vals, (rows, cols)), shape=(len(fx), ny * nx)), keep


def _keys(t, a=-0.5):
    """Keys (1981) cubic-convolution weights for the 4 nodes at offsets -1, 0, 1, 2 from fraction t."""
    def w(s):
        s = np.abs(s)
        return np.where(s <= 1, (a + 2) * s ** 3 - (a + 3) * s ** 2 + 1,
                        np.where(s < 2, a * s ** 3 - 5 * a * s ** 2 + 8 * a * s - 4 * a, 0.0))
    return np.column_stack([w(1 + t), w(t), w(1 - t), w(2 - t)])


def _bicubic(x, y, x0, y0, spacing, ny, nx):
    """Observation operator: each datum as a Keys cubic-convolution blend of the 16 surrounding nodes
    (Keys 1981, IEEE Trans. ASSP 29(6) 1153-1160). Indices beyond the grid are clamped to the edge."""
    fx, fy = (x - x0) / spacing, (y - y0) / spacing
    keep = (fx >= 0) & (fx <= nx - 1) & (fy >= 0) & (fy <= ny - 1)
    fx, fy = fx[keep], fy[keep]
    i0 = np.minimum(np.floor(fx).astype(int), nx - 2); j0 = np.minimum(np.floor(fy).astype(int), ny - 2)
    wx, wy = _keys(fx - i0), _keys(fy - j0)
    ii = np.clip(i0[:, None] + np.arange(-1, 3)[None, :], 0, nx - 1)
    jj = np.clip(j0[:, None] + np.arange(-1, 3)[None, :], 0, ny - 1)
    cols = (jj[:, :, None] * nx + ii[:, None, :]).reshape(len(fx), 16)
    vals = (wy[:, :, None] * wx[:, None, :]).reshape(len(fx), 16)
    rows = np.repeat(np.arange(len(fx)), 16)
    return sp.csr_matrix((vals.ravel(), (rows, cols.ravel())), shape=(len(fx), ny * nx)), keep


def minimum_curvature(x, y, d, e, n, alpha=ALPHA, operator="bicubic"):
    """Grid scattered data (x, y, d) on the regular grid (e, n) from verde.grid_coordinates."""
    ny, nx = e.shape
    spacing = e[0, 1] - e[0, 0]
    op = _bicubic if operator == "bicubic" else _bilinear
    P, keep = op(np.asarray(x), np.asarray(y), e[0, 0], n[0, 0], spacing, ny, nx)
    L = _laplacian(ny, nx)
    A = (P.T @ P + alpha * (L.T @ L) + 1e-12 * sp.identity(ny * nx)).tocsc()
    return spsolve(A, P.T @ np.asarray(d)[keep]).reshape(ny, nx)


def grid_survey(x, y, values, e, n, method="mincurv", alpha=ALPHA, operator="bicubic"):
    """Block-median reduce survey samples to the grid spacing, then grid. Returns an xarray grid."""
    spacing = e[0, 1] - e[0, 0]
    (bx, by), bv = vd.BlockReduce(np.median, spacing=spacing).filter((x, y), values)
    if method == "cubic":
        g = vd.Cubic().fit((bx, by), bv).grid(coordinates=(e, n), data_names="tfa").tfa.fillna(0.0)
        return g
    z = minimum_curvature(bx, by, bv, e, n, alpha, operator)
    return xr.DataArray(z, coords={"northing": n[:, 0], "easting": e[0, :]}, dims=("northing", "easting"),
                        name="tfa")


def realistic_fields(grid):
    """Derivatives as in every CAMDE realistic pipeline: finite differences across, FFT upward (padded)."""
    pad = {"easting": grid.easting.size // 3, "northing": grid.northing.size // 3}
    return {"field": grid.values, "de": hm.derivative_easting(grid).values,
            "dn": hm.derivative_northing(grid).values,
            "du": xrft.unpad(hm.derivative_upward(xrft.pad(grid, pad)), pad).values}
