"""Geometry of the Gaussian-bump film of input.mx3 / input_fine.mx3 and maps between the 1D profile Θ(s) and the
3D grid.

The bump is z = A exp(-ρ²/(2 r0²)) - l + shift (centred in the box), the film contains the points within
thickness/2 of it along the normal. project() reproduces ext_ProfileHeight/ext_NormalFromHeight of the fork
(closest point on the surface by fixed-point iteration).
"""
import numpy as np

# parameters of input.mx3 (SI)
ELL = 20e-9                 # magnetic length sqrt(A/K)
AMP, R0 = 2 * ELL, 1 * ELL
THICK = 3e-9
BOX = (256e-9, 256e-9, 48e-9)
# grids: cell size -> (N, vertical shift of the surface keeping cell centres off the film faces)
GRIDS = {1e-9: ((256, 256, 48), 0.25e-9), 0.5e-9: ((512, 512, 96), 0.125e-9)}
CELL = 1e-9                 # grid of the seeds
N = GRIDS[CELL][0]


def height(x, y, shift=GRIDS[CELL][1]):
    g = AMP * np.exp(-(x * x + y * y) / (2 * R0 * R0))
    return g - ELL + shift, -g * x / R0**2, -g * y / R0**2


def project(x, y, z, shift=GRIDS[CELL][1], iters=60):
    """Foot point (u, v), signed normal distance d and normal n of points (x, y, z)."""
    u, v = x.copy(), y.copy()
    for _ in range(iters):
        h, hx, hy = height(u, v, shift)
        q = np.sqrt(1 + hx * hx + hy * hy)
        n = np.stack([-hx / q, -hy / q, 1 / q])
        d = (x - u) * n[0] + (y - v) * n[1] + (z - h) * n[2]
        u, v = x - d * n[0], y - d * n[1]
    h, hx, hy = height(u, v, shift)
    q = np.sqrt(1 + hx * hx + hy * hy)
    n = np.stack([-hx / q, -hy / q, 1 / q])
    d = (x - u) * n[0] + (y - v) * n[1] + (z - h) * n[2]
    return u, v, d, n


def cell_centres(n=N, cell=CELL):
    nx, ny, nz = n
    x = (np.arange(nx) - 0.5 * (nx - 1)) * cell
    y = (np.arange(ny) - 0.5 * (ny - 1)) * cell
    z = (np.arange(nz) - 0.5 * (nz - 1)) * cell
    Z, Y, X = np.meshgrid(z, y, x, indexing="ij")   # (nz, ny, nx)
    return X, Y, Z


_FILM = {}


def film(margin=0.0, cell=CELL):
    """Cells with |d| <= thickness/2 + margin and, for them, foot point, its radius, normal and meridian tangent
    e_s. Returns (index tuple, u, v, rho, n, e_s). Computed layer by layer (the fine grid has 25 M cells), cached."""
    key = (margin, cell)
    if key in _FILM:
        return _FILM[key]
    (nx, ny, nz), shift = GRIDS[cell]
    x = (np.arange(nx) - 0.5 * (nx - 1)) * cell
    y = (np.arange(ny) - 0.5 * (ny - 1)) * cell
    Y, X = np.meshgrid(y, x, indexing="ij")         # (ny, nx)
    h, _, _ = height(X, Y, shift)
    parts = []
    for iz in range(nz):
        z = (iz - 0.5 * (nz - 1)) * cell
        iy, ix = np.nonzero(np.abs(z - h) < 6 * THICK)   # quick reject, as in the fork
        if len(ix) == 0:
            continue
        u, v, d, n = project(X[iy, ix], Y[iy, ix], np.full(len(ix), z), shift)
        ins = np.abs(d) <= 0.5 * THICK + margin
        parts.append((np.full(np.count_nonzero(ins), iz), iy[ins], ix[ins], u[ins], v[ins], n[:, ins]))
    iz = np.concatenate([p[0] for p in parts])
    iy = np.concatenate([p[1] for p in parts])
    ix = np.concatenate([p[2] for p in parts])
    u = np.concatenate([p[3] for p in parts])
    v = np.concatenate([p[4] for p in parts])
    n = np.concatenate([p[5] for p in parts], axis=1)
    rho = np.hypot(u, v)
    # meridian tangent (direction of increasing ρ along the surface): e_s = (cosφ, sinφ, z'(ρ))/q
    with np.errstate(invalid="ignore", divide="ignore"):
        c = np.where(rho > 0, u / rho, 1.0)
        s = np.where(rho > 0, v / rho, 0.0)
    zp = -AMP * rho / R0**2 * np.exp(-rho**2 / (2 * R0**2))
    q = np.sqrt(1 + zp * zp)
    es = np.stack([c / q, s / q, zp / q])
    _FILM[key] = ((iz, iy, ix), u, v, rho, n, es)
    return _FILM[key]


def surface_area():
    """Area of the surface over the box (m²)."""
    xx = np.linspace(-BOX[0] / 2, BOX[0] / 2, 2049)
    X, Y = np.meshgrid(xx, xx)
    _, hx, hy = height(X, Y)
    f = np.sqrt(1 + hx**2 + hy**2)
    trap = getattr(np, "trapezoid", None) or np.trapz
    return trap(trap(f, xx), xx)
