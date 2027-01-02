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


if __name__ == "__main__":
    precession()
    resonance()
