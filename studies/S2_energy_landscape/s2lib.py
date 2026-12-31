"""S2 energy landscape: shared helpers (run on the cluster login node, numpy only).

Geometry conventions follow mumax3 and tools/mmfmr: arrays are (nz, ny, nx[, 3]),
cell centres at (i - (N-1)/2) * c, tube shell R(z) - thk <= rho <= R(z).

Skyrmion ansatz (360-degree wall, Romming et al. PRL 114, 177203 (2015)):
    theta(rho) = 2 arctan[ sinh(r/w) / sinh(rho/w) ]
theta is measured from the local background direction (+n), theta(0) = pi (core along -n),
theta(r) = pi/2, so r is the m.n = 0 radius and w the wall width.
m = cos(theta) b + sin(theta) e_psi,   e_psi = cos(gamma) e_rho + sin(gamma) e_alpha,
e_rho the in-surface radial unit vector from the centre, e_alpha = n x e_rho, and gamma the
helicity (Bloch: +-pi/2). Surface coordinates around the centre (z_c, phi_c):
    s = meridian arc length from z_c,  u = R_mid(z) * (phi - phi_c),  rho = sqrt(s^2 + u^2),
with R_mid = R(z) - thk/2 (mid-shell). The ansatz is the same at every depth of the shell
(radial column). Inside rho < rho_in the background b is replaced by the profile normal n;
between rho_in and rho_max b blends smoothly back into the relaxed background m_final.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.expanduser("~/micromagnetism/tools"))
from mmfmr import io as mio  # noqa: E402

THK = 10e-9
C = 1e-9
RUN = os.path.expanduser("~/micromagnetism/run")
GEOMS = {
    "A0": ("20261230-145421_blo_D11_R100_A0_1a974587", "gauss_R100_A0_B100_L100.txt"),
    "Ap5": ("20261231-123228_blo_D11_R100_Ap5_B400_seed12_1a974587", "gauss_R100_A5_B400_L100.txt"),
    "Ap10": ("20261230-204914_blo_D11_R100_Ap10_B400_1a974587", "gauss_R100_A10_B400_L100.txt"),
    "Ap20": ("20261230-145423_blo_D11_R100_Ap20_B400_1a974587", "gauss_R100_A20_B400_L100.txt"),
}


def run_dir(g):
    return os.path.join(RUN, GEOMS[g][0])


def profile_path(g):
    return os.path.join(run_dir(g), GEOMS[g][1])


class Geo:
    """Background state + frame of one geometry, restricted to a sub-box around phi = 0."""

    def __init__(self, g, mfile=None, box_y=80, x_min=None):
        self.g = g
        mfile = mfile or os.path.join(run_dir(g), "input.out", "m_final.ovf")
        m, _, _ = mio.read_ovf(mfile)
        self.m_full = np.array(m, dtype=np.float32)  # (nz, ny, nx, 3)
        nz, ny, nx, _ = self.m_full.shape
        self.n = (nx, ny, nz)
        zp, Rp = mio.read_profile(profile_path(g))
        self.zp, self.Rp = zp, Rp
        x = (np.arange(nx) - 0.5 * (nx - 1)) * C
        y = (np.arange(ny) - 0.5 * (ny - 1)) * C
        z = (np.arange(nz) - 0.5 * (nz - 1)) * C
        Rmin = Rp.min()
        if x_min is None:
            x_min = (Rmin - THK) * np.cos(np.radians(50)) - 2e-9
        ix = np.where(x >= x_min)[0]
        iy = np.where(np.abs(y) <= box_y * 1e-9)[0]
        self.sl = (slice(None), slice(iy[0], iy[-1] + 1), slice(ix[0], ix[-1] + 1))
        Z, Y, X = np.meshgrid(z, y[self.sl[1]], x[self.sl[2]], indexing="ij")
        self.X, self.Y, self.Z = X, Y, Z
        self.mb = self.m_full[self.sl].astype(np.float64)
        self.mask = np.linalg.norm(self.mb, axis=-1) > 0.5
        dR = np.gradient(Rp, zp)
        phi = np.arctan2(Y, X)
        dRz = np.interp(Z, zp, dR)
        nrm = np.sqrt(1 + dRz ** 2)
        n = np.stack([np.cos(phi) / nrm, np.sin(phi) / nrm, -dRz / nrm], axis=-1)
        ephi = np.stack([-np.sin(phi), np.cos(phi), np.zeros_like(phi)], axis=-1)
        es = np.cross(n, ephi)
        self.nv, self.ephi, self.es, self.phi = n, ephi, es, phi
        ds = np.sqrt(1 + dR ** 2)
        self.S = np.concatenate([[0.0], np.cumsum(0.5 * (ds[1:] + ds[:-1]) * np.diff(zp))])
        self.Rz = np.interp(Z, zp, Rp)
        self.mn = np.sum(self.mb * n, axis=-1) * self.mask

    # ------------------------------------------------------------------ analysis
    def centre(self, mn=None):
        mn = self.mn if mn is None else mn
        core = (mn < 0) & self.mask
        w = -mn[core]
        phic = np.angle(np.sum(w * np.exp(1j * self.phi[core])))
        zc = np.sum(w * self.Z[core]) / w.sum()
        return zc, phic, int(core.sum())

    def coords(self, zc, phic):
        s = np.interp(self.Z, self.zp, self.S) - np.interp(zc, self.zp, self.S)
        dphi = np.angle(np.exp(1j * (self.phi - phic)))
        u = (self.Rz - THK / 2) * dphi
        return s, u

    def measure(self, m=None, rfit=45e-9):
        """Centre, helicity, (r, w) fit of theta(rho), axial/azimuthal radii of the relaxed state."""
        m = self.mb if m is None else m
        mn = np.sum(m * self.nv, axis=-1) * self.mask
        zc, phic, ncore = self.centre(mn)
        s, u = self.coords(zc, phic)
        rho = np.hypot(s, u)
        sel = self.mask & (rho < rfit)
        th = np.arccos(np.clip(mn[sel], -1, 1))
        ms, mphi = np.sum(m * self.es, -1)[sel], np.sum(m * self.ephi, -1)[sel]
        psi = np.arctan2(mphi, ms)
        alpha = np.arctan2(u[sel], s[sel])
        wgt = np.sin(th) ** 2
        gamma = np.angle(np.sum(wgt * np.exp(1j * (psi - alpha))))
        # linear twist of the helicity across the shell: gamma(d) = gamma + gslope (d - thk/2)
        dep = (self.Rz - np.hypot(self.X, self.Y))[sel] - THK / 2
        dg = np.angle(np.exp(1j * (psi - alpha - gamma)))
        gslope = np.sum(wgt * dep * dg) / np.sum(wgt * dep ** 2)
        # least-squares fit of theta(rho) on a coarse grid then refinement
        rr = rho[sel]
        from scipy.optimize import least_squares
        fit = least_squares(lambda q: th - theta_ansatz(rr, q[0] * 1e-9, q[1] * 1e-9), [12.0, 6.0],
                            bounds=([0.5, 0.3], [60, 40]))
        r, w = fit.x * 1e-9
        res = np.mean(fit.fun ** 2)
        # radii along the axial (s) and azimuthal (u) directions from m.n = 0 crossings
        def crossing(coord, other):
            band = sel & (np.abs(other) < 1.5e-9)
            c, v = coord[band], mn[band]
            out = []
            for sign in (1, -1):
                k = (sign * c > 0)
                cc, vv = sign * c[k], v[k]
                o = np.argsort(cc)
                cc, vv = cc[o], vv[o]
                # bin by 1 nm and find first positive crossing
                bins = np.arange(0, 40e-9, 1e-9)
                idx = np.digitize(cc, bins)
                prof = np.array([vv[idx == i].mean() if np.any(idx == i) else np.nan for i in range(1, len(bins))])
                cen = 0.5 * (bins[1:] + bins[:-1])
                j = np.where((prof[:-1] < 0) & (prof[1:] >= 0))[0]
                if len(j):
                    j = j[0]
                    out.append(cen[j] + (cen[j + 1] - cen[j]) * (-prof[j]) / (prof[j + 1] - prof[j]))
            return np.mean(out) if out else np.nan
        r_s = crossing(s, u)
        r_u = crossing(u, s)
        return dict(zc=zc, phic=phic, ncore=ncore, gamma=gamma, gslope=gslope, r_fit=r, w_fit=w,
                    rms=np.sqrt(res), r_s=r_s, r_u=r_u, r_area=np.sqrt(ncore * C**3 / THK / np.pi))

    # ------------------------------------------------------------------ ansatz
    def ansatz(self, r, w, gamma, zc, phic, rho_in=45e-9, rho_max=60e-9, eps_ax=1.0, gslope=0.0, clear=None):
        """Full-grid m (float32) with the ansatz skyrmion; eps_ax scales the axial coordinate
        (eps_ax > 1 elongates along z) for optional ellipticity tests; gslope (rad/m) twists the
        helicity linearly across the shell depth d: gamma(d) = gamma + gslope (d - thk/2)."""
        s, u = self.coords(zc, phic)
        s = s / eps_ax
        rho = np.hypot(s, u)
        bl = np.clip((rho_max - rho) / (rho_max - rho_in), 0, 1)
        bl = 0.5 - 0.5 * np.cos(np.pi * bl)  # 1 inside rho_in, 0 outside rho_max
        if clear is not None:  # also erase the relaxed skyrmion at (z0, phi0): background -> n there
            s0, u0 = self.coords(*clear)
            b0 = np.clip((rho_max - np.hypot(s0, u0)) / (rho_max - rho_in), 0, 1)
            bl = np.maximum(bl, 0.5 - 0.5 * np.cos(np.pi * b0))
        b = (1 - bl)[..., None] * self.mb + bl[..., None] * self.nv
        b /= np.maximum(np.linalg.norm(b, axis=-1, keepdims=True), 1e-30)
        th = theta_ansatz(rho, r, w) * (rho < rho_max)
        er = (s[..., None] * self.es + u[..., None] * self.ephi) / np.maximum(rho, 1e-30)[..., None]
        er -= np.sum(er * b, -1, keepdims=True) * b
        er /= np.maximum(np.linalg.norm(er, axis=-1, keepdims=True), 1e-30)
        ea = np.cross(er, b)  # (e_s, e_phi, n) is left-handed here: e_s = n x e_phi
        gam = gamma + gslope * (self.Rz - np.hypot(self.X, self.Y) - THK / 2)
        epsi = np.cos(gam)[..., None] * er + np.sin(gam)[..., None] * ea
        mnew = np.cos(th)[..., None] * b + np.sin(th)[..., None] * epsi
        mnew *= self.mask[..., None]
        out = self.m_full.copy()
        out[self.sl] = mnew.astype(np.float32)
        return out, rho

    def write(self, fname, m):
        mio.write_ovf(fname, m, (C, C, C), title="m")


def theta_ansatz(rho, r, w):
    rho = np.maximum(rho, 1e-13)
    a = np.minimum(rho / w, 300.0)
    return 2 * np.arctan(np.sinh(r / w) / np.sinh(a))
