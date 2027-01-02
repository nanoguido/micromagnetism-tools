"""Schematic figures of the physics notes (no simulation data). Usage: python figures/make_figures.py"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.size": 11})


def precession():
    # macrospin in B along z: analytic damped precession
    a, f = 0.06, 1.0
    t = np.linspace(0, 14, 4000)
    th = 2 * np.arctan(np.tan(np.radians(60) / 2) * np.exp(-a * 2 * np.pi * f * t))
    ph = 2 * np.pi * f * t
    m = np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])
    fig = plt.figure(figsize=(10, 4))
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    ax.plot(*m, color="C0", lw=1.2)
    ax.quiver(0, 0, 0, 0, 0, 1.25, color="k", arrow_length_ratio=0.08)
    ax.text(0, 0, 1.32, r"$\mathbf{B}_{\rm eff}$", ha="center")
    ax.quiver(0, 0, 0, *m[:, 0], color="C3", arrow_length_ratio=0.1)
    ax.text(*(1.1 * m[:, 0]), r"$\mathbf{m}(0)$", color="C3")
    ax.set_xlim(-1, 1); ax.set_ylim(-1, 1); ax.set_zlim(0, 1.3)
    ax.set_box_aspect((1, 1, 0.65)); ax.set_axis_off()
    ax.set_title("precession + damping: m spirals towards the field", fontsize=10)
    ax2 = fig.add_subplot(1, 2, 2)
    ax2.plot(t, m[0], color="C0", label=r"$m_x(t)$")
    ax2.plot(t, np.sin(th), "--", color="gray", label=r"envelope $\propto e^{-\alpha\omega t}$")
    ax2.set_xlabel(r"time (periods $1/f$)"); ax2.set_ylabel(r"$m_x$")
    ax2.legend(frameon=False); ax2.set_title("ringdown of one component", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "precession.png"), dpi=130)


def resonance():
    # damped oscillator: chi = f0^2 / (f0^2 - f^2 - i f dfr); plus its time response
    f0, g = 5.0, 0.35
    f = np.linspace(0, 10, 2000)
    chi = f0**2 / (f0**2 - f**2 - 1j * f * g)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
    t = np.linspace(0, 8, 3000)
    ax[0].plot(t, np.exp(-np.pi * g * t) * np.sin(2 * np.pi * f0 * t), color="C0")
    ax[0].axvline(0.02, color="C3", lw=3, alpha=0.6)
    ax[0].text(0.15, 0.85, "short pulse", color="C3")
    ax[0].set_xlabel("time (ns)"); ax[0].set_ylabel(r"$\delta m(t)$")
    ax[0].set_title("time: a kick, then a ringdown at $f_0$", fontsize=10)
    ax[1].plot(f, chi.imag / chi.imag.max(), color="C3", label=r"$\chi''$ (absorption)")
    ax[1].plot(f, chi.real / chi.imag.max(), color="C0", label=r"$\chi'$ (dispersion)")
    ax[1].axhline(0, color="gray", lw=0.6)
    ax[1].annotate("", xy=(f0 - g / 2, 0.5), xytext=(f0 + g / 2, 0.5),
                   arrowprops=dict(arrowstyle="<->", color="k"))
    ax[1].text(f0 + 0.35, 0.5, r"linewidth $\Delta f \approx 2\alpha f_0$", va="center", fontsize=9)
    ax[1].set_xlabel("frequency (GHz)"); ax[1].set_ylabel(r"$\chi(f)$ (norm.)")
    ax[1].set_title("frequency: a Lorentzian peak at $f_0$", fontsize=10)
    ax[1].legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "resonance.png"), dpi=130)


def skyrmions():
    r = np.linspace(0, 40, 400)
    R, w = 12.0, 4.0
    th = 2 * np.arctan(np.sinh(R / w) / np.sinh(np.maximum(r, 1e-6) / w))
    fig = plt.figure(figsize=(12, 3.9))
    ax = fig.add_subplot(1, 3, 1)
    ax.plot(r, np.cos(th), color="C3", label=r"$m_z = \cos\theta(r)$")
    ax.axhline(0, color="gray", lw=0.6); ax.axvline(R, color="gray", ls=":", lw=1)
    ax.text(R + 0.8, -0.8, "radius: $m_z = 0$", fontsize=9)
    ax.set_xlabel("distance from the centre r (nm)"); ax.set_ylabel(r"$m_z$"); ax.legend(frameon=False)
    ax.set_title("profile: core down, background up", fontsize=10)
    g = np.linspace(-30, 30, 17)
    X, Y = np.meshgrid(g, g)
    rr = np.hypot(X, Y); ph = np.arctan2(Y, X)
    t = 2 * np.arctan(np.sinh(R / w) / np.sinh(np.maximum(rr, 1e-6) / w))
    for k, (name, psi) in enumerate((("Néel: m turns along the radius", 0.0), ("Bloch: m turns around the centre", np.pi / 2))):
        a = fig.add_subplot(1, 3, 2 + k)
        mx, my = np.sin(t) * np.cos(ph + psi), np.sin(t) * np.sin(ph + psi)
        a.imshow(np.cos(t), extent=(-32, 32, -32, 32), origin="lower", cmap="RdBu_r", vmin=-1, vmax=1)
        a.quiver(X, Y, mx, my, color="k", scale=22, width=0.006)
        a.set_title(name, fontsize=10); a.set_xticks([]); a.set_yticks([])
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "skyrmions.png"), dpi=130)


def skyrmion_modes():
    phi = np.linspace(0, 2 * np.pi, 300)
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.6))
    R = 1.0
    for a, (title, fn) in zip(ax, (("breathing (n = 0): the radius pulses", lambda s: (R + 0.25 * s) * np.ones_like(phi)),
                                   ("gyration (n = ±1): the core circles", None),
                                   ("elliptical (n = ±2): the shape deforms", lambda s: R + 0.25 * s * np.cos(2 * phi)))):
        for s, st in ((1, "-"), (-1, "--")):
            if fn is None:
                x0, y0 = 0.25 * s, 0.0
                a.plot(x0 + R * np.cos(phi), y0 + R * np.sin(phi), st, color="C3" if s > 0 else "C0")
            else:
                rr = fn(s)
                a.plot(rr * np.cos(phi), rr * np.sin(phi), st, color="C3" if s > 0 else "C0")
        a.plot(R * np.cos(phi), R * np.sin(phi), color="gray", lw=0.6)
        a.set_aspect("equal"); a.set_xlim(-1.6, 1.6); a.set_ylim(-1.6, 1.6); a.axis("off")
        a.set_title(title, fontsize=10)
    ax[1].annotate("", xy=(0, 0.35), xytext=(0.3, 0), arrowprops=dict(arrowstyle="->", connectionstyle="arc3,rad=0.4"))
    fig.text(0.5, 0.02, "solid / dashed: the wall half a period apart; grey: equilibrium", ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(os.path.join(HERE, "skyrmion_modes.png"), dpi=130)


def curvatures():
    z = np.linspace(-600, 600, 1201)
    R0, B = 110.0, 400.0
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    for A, c, lab in ((20, "C3", "bulge, A = +20 nm"), (0, "k", "cylinder"), (-20, "C0", "neck, A = −20 nm")):
        g = np.exp(-(z / B) ** 2)
        R = R0 + A * g
        d1 = A * g * (-2 * z / B**2); d2 = A * g * (4 * z**2 / B**4 - 2 / B**2)
        kp = 1 / (R * np.sqrt(1 + d1**2)); ks = -d2 / (1 + d1**2) ** 1.5
        ax[0].plot(z, R, color=c, label=lab); ax[0].plot(z, -R, color=c)
        ax[1].plot(z, 1e3 * kp, color=c, label=lab)
        ax[2].plot(z, 1e3 * ks, color=c, label=lab)
    ax[0].set_aspect("equal"); ax[0].set_xlabel("z (nm)"); ax[0].set_ylabel("R(z) (nm)")
    ax[0].set_title(r"$R(z) = R_0 + A\,e^{-(z/B)^2}$", fontsize=10); ax[0].legend(frameon=False, fontsize=8)
    ax[1].set_xlabel("z (nm)"); ax[1].set_ylabel(r"$\kappa_\varphi$ (1/μm)")
    ax[1].set_title(r"azimuthal curvature $\kappa_\varphi \approx 1/R$", fontsize=10)
    ax[2].set_xlabel("z (nm)"); ax[2].set_ylabel(r"$\kappa_s$ (1/μm)")
    ax[2].set_title(r"meridional curvature $\kappa_s \approx -R''$ ($2A/B^2$ at the centre)", fontsize=10)
    ax[2].axhline(0, color="gray", lw=0.6)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "curvatures.png"), dpi=130)


def local_frame():
    fig = plt.figure(figsize=(6.5, 4.2))
    ax = fig.add_subplot(projection="3d")
    zz = np.linspace(-1.5, 1.5, 40); pp = np.linspace(0, 2 * np.pi, 60)
    Z, P = np.meshgrid(zz, pp)
    Rz = 1 + 0.25 * np.exp(-(Z / 0.7) ** 2)
    ax.plot_surface(Rz * np.cos(P), Rz * np.sin(P), Z, color="lightsteelblue", alpha=0.35, linewidth=0)
    z0, p0 = 0.5, 0.3
    R0 = 1 + 0.25 * np.exp(-(z0 / 0.7) ** 2); dR = 0.25 * np.exp(-(z0 / 0.7) ** 2) * (-2 * z0 / 0.49)
    o = np.array([R0 * np.cos(p0), R0 * np.sin(p0), z0])
    es = np.array([dR * np.cos(p0), dR * np.sin(p0), 1]); es /= np.linalg.norm(es)
    ep = np.array([-np.sin(p0), np.cos(p0), 0])
    n = np.cross(ep, es)
    for v, c, l in ((es, "C2", r"$\mathbf{e}_s$"), (ep, "C0", r"$\mathbf{e}_\varphi$"), (n, "C3", r"$\mathbf{n}$")):
        ax.quiver(*o, *(0.8 * v), color=c, arrow_length_ratio=0.15, lw=2)
        ax.text(*(o + 0.95 * v), l, color=c, fontsize=13)
    ax.set_box_aspect((1, 1, 1.2)); ax.set_axis_off(); ax.view_init(15, 95)
    ax.set_title("local frame on the tube: two tangents and the normal", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "local_frame.png"), dpi=130)


def thiele():
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    th = np.linspace(0, 2 * np.pi, 200)
    ax[0].fill(np.cos(th), np.sin(th), color="C0", alpha=0.25)
    ax[0].annotate("", xy=(3.0, 0), xytext=(1.2, 0), arrowprops=dict(arrowstyle="-|>", lw=2, color="k"))
    ax[0].text(1.6, -0.35, "current j", fontsize=10)
    a = np.radians(25)
    ax[0].annotate("", xy=(2.2 * np.cos(a), 2.2 * np.sin(a)), xytext=(0, 0),
                   arrowprops=dict(arrowstyle="-|>", lw=2, color="C3"))
    ax[0].text(1.2, 1.15, r"velocity v", color="C3", fontsize=10)
    ax[0].text(0.55, 0.12, r"$\theta_{\rm SkH}$", fontsize=10)
    ax[0].set_xlim(-1.3, 3.3); ax[0].set_ylim(-1.5, 1.8); ax[0].set_aspect("equal"); ax[0].axis("off")
    ax[0].set_title("skyrmion Hall effect: v is not parallel to the drive", fontsize=10)
    al = np.linspace(0.005, 0.5, 200)
    for D, c in ((1.0, "C0"), (2.0, "C1"), (4.0, "C2")):
        ax[1].plot(al, np.degrees(np.arctan(4 * np.pi / (al * 4 * np.pi * D))), color=c,
                   label=rf"$\mathcal{{D}}/4\pi$ = {D:g}")
    ax[1].set_xlabel(r"damping $\alpha$"); ax[1].set_ylabel(r"$\theta_{\rm SkH}$ (deg)")
    ax[1].set_title(r"Thiele (SOT): $\tan\theta_{\rm SkH} = G/(\alpha\mathcal{D})$", fontsize=10)
    ax[1].legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "thiele.png"), dpi=130)


def magnetoelastic():
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
    z = np.linspace(-1, 1, 200)
    for F, c, lab in ((0, "k", "no force"), (1, "C3", "tension F > 0"), (-1, "C0", "compression F < 0")):
        R = 0.5 - 0.03 * F * np.ones_like(z)
        L = 1 + 0.08 * F
        ax[0].plot(L * z, R, color=c, label=lab); ax[0].plot(L * z, -R, color=c)
    ax[0].annotate("", xy=(1.25, 0), xytext=(1.05, 0), arrowprops=dict(arrowstyle="-|>", color="C3"))
    ax[0].annotate("", xy=(-1.25, 0), xytext=(-1.05, 0), arrowprops=dict(arrowstyle="-|>", color="C3"))
    ax[0].set_aspect("equal"); ax[0].axis("off"); ax[0].legend(frameon=False, fontsize=9, loc="upper center")
    ax[0].set_title("a tube pulled along its axis gets longer and thinner (exaggerated)", fontsize=10)
    eps = np.linspace(-2, 2, 50)
    ax[1].plot(eps, 0.56 * eps, color="C3", label="Pt/Co/Ta tube: 0.56 kJ/m³ per ‰ (chapter 6.4)")
    ax[1].axhline(0, color="gray", lw=0.6); ax[1].axvline(0, color="gray", lw=0.6)
    ax[1].set_xlabel("mean in-plane strain (‰)"); ax[1].set_ylabel(r"$\Delta K_{\rm mel}$ (kJ/m³)")
    ax[1].set_title("strain changes the anisotropy, and with it the modes", fontsize=10)
    ax[1].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "magnetoelastic.png"), dpi=130)


if __name__ == "__main__":
    precession()
    resonance()
    skyrmions()
    skyrmion_modes()
    curvatures()
    local_frame()
    thiele()
    magnetoelastic()
