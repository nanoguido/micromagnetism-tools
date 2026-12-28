"""Figuras (matplotlib) listas para publicación: tamaños de columna, fuentes 8–9 pt."""
from __future__ import annotations

import numpy as np

__all__ = ["style", "save", "plot_spectrum", "plot_unrolled_mode", "plot_harmonics", "plot_mode_summary"]

_STYLE = {
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.linewidth": 0.8,
    "lines.linewidth": 1.2, "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "savefig.dpi": 300, "savefig.bbox": "tight",
    "figure.dpi": 120, "mathtext.fontset": "dejavusans",
}


def style():
    """Contexto de estilo: ``with style(): ...``"""
    import matplotlib.pyplot as plt
    return plt.rc_context(_STYLE)


def _plt():
    import matplotlib
    if matplotlib.get_backend().lower() not in ("agg", "pdf", "svg") and not _has_display():
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def _has_display():
    import os
    import sys
    return sys.platform == "darwin" or bool(os.environ.get("DISPLAY"))


def plot_spectrum(f, y, peaks=(), ylabel=r"Im $\chi$ (arb. u.)", fmax=None, ax=None,
                  label_fmt="{:.2f}", color="C0", fit_curves=True, logy=False):
    """Espectro con picos marcados y etiquetados en GHz."""
    plt = _plt()
    from .spectrum import lorentzian
    with style():
        if ax is None:
            fig, ax = plt.subplots(figsize=(3.4, 2.4))
        else:
            fig = ax.figure
        fg = np.asarray(f) * 1e-9
        ax.plot(fg, y, color=color, lw=1.0)
        yfin = np.asarray(y)[np.isfinite(y)]
        sgn = 1.0
        if yfin.size and abs(np.nanmin(yfin)) > abs(np.nanmax(yfin)):
            sgn = -1.0
        for p in peaks:
            ax.plot(p.f0 * 1e-9, sgn * p.height, "o", ms=3, color="k", zorder=3)
            ax.annotate(label_fmt.format(p.f0 * 1e-9), (p.f0 * 1e-9, sgn * p.height),
                        textcoords="offset points", xytext=(0, 4 if sgn > 0 else -10),
                        ha="center", fontsize=7)
            if fit_curves and p.fit_ok:
                ff = np.linspace(p.f0 - 3 * p.fwhm, p.f0 + 3 * p.fwhm, 200)
                ax.plot(ff * 1e-9, sgn * lorentzian(ff, p.f0, p.fwhm, p.amplitude, p.offset),
                        "--", color="0.4", lw=0.7)
        ax.set_xlabel("Frequency (GHz)")
        ax.set_ylabel(ylabel)
        if fmax:
            ax.set_xlim(0, fmax * 1e-9)
        else:
            ax.set_xlim(0, fg[-1])
        if logy:
            ax.set_yscale("log")
        ax.axhline(0, color="0.7", lw=0.5, zorder=0)
        return fig, ax


def plot_unrolled_mode(z, phi, amp, phase, center=None, title=None, axes=None, unit=1e-9,
                       radius=None, amp_cut=0.05):
    """Mapas desenrollados (z horizontal, φ vertical) de amplitud y fase.

    radius : si se da (m), el eje vertical es la longitud de arco R̄φ en nm (aspecto 1:1,
    el skyrmion se ve sin deformar); si no, φ en grados.
    amp_cut : la fase se oculta donde la amplitud normalizada < amp_cut.
    """
    plt = _plt()
    import matplotlib as mpl
    with style():
        if axes is None:
            fig, axes = plt.subplots(2, 1, figsize=(3.4, 3.6), sharex=True, constrained_layout=True)
        else:
            fig = axes[0].figure
        if radius:
            yv, ylab, aspect = phi * radius / unit, r"arc $\bar R\varphi$ (nm)", "equal"
        else:
            yv, ylab, aspect = np.degrees(phi), r"$\varphi$ (deg)", "auto"
        dy = 0.5 * (yv[1] - yv[0])
        dz = 0.5 * (z[1] - z[0]) / unit if len(z) > 1 else 0.5
        ext = [z[0] / unit - dz, z[-1] / unit + dz, yv[0] - dy, yv[-1] + dy]
        amax = np.nanmax(amp) if np.isfinite(amp).any() else 1
        ph = np.where(np.asarray(amp) >= amp_cut * amax, phase, np.nan)
        cm0 = mpl.colormaps["magma"].copy(); cm0.set_bad("0.85")
        cm1 = mpl.colormaps["twilight"].copy(); cm1.set_bad("0.85")
        im0 = axes[0].imshow(np.asarray(amp).T, origin="lower", aspect=aspect, extent=ext, cmap=cm0,
                             vmin=0, vmax=amax, interpolation="nearest")
        im1 = axes[1].imshow(ph.T, origin="lower", aspect=aspect, extent=ext, cmap=cm1,
                             vmin=-np.pi, vmax=np.pi, interpolation="nearest")
        c0 = fig.colorbar(im0, ax=axes[0], pad=0.02)
        c0.set_label(r"$|\delta m|$ (norm.)")
        c1 = fig.colorbar(im1, ax=axes[1], pad=0.02, ticks=[-np.pi, 0, np.pi])
        c1.ax.set_yticklabels([r"$-\pi$", "0", r"$\pi$"])
        c1.set_label("phase")
        for a in axes:
            a.set_ylabel(ylab)
            if center is not None:
                yc = center.phi * radius / unit if radius else np.degrees(center.phi)
                a.plot(center.z / unit, yc, "+", color="c", ms=6, mew=1)
        axes[1].set_xlabel("z (nm)")
        if title:
            axes[0].set_title(title)
        return fig, axes


def plot_harmonics(res, ax=None, title=None):
    """Barras de |c_n|² normalizados."""
    plt = _plt()
    with style():
        if ax is None:
            fig, ax = plt.subplots(figsize=(2.6, 2.0))
        else:
            fig = ax.figure
        cols = ["C3" if n == res.dominant else "C0" for n in res.ns]
        ax.bar(res.ns, res.weights, color=cols, width=0.7)
        ax.set_xticks(res.ns)
        ax.set_xlabel("azimuthal index $n$")
        ax.set_ylabel(r"$|c_n|^2$ (norm.)")
        ax.set_ylim(0, 1.05)
        ax.set_title(title or res.label, fontsize=8)
        return fig, ax


def plot_mode_summary(f, z, phi, amp, phase, res=None, center=None, radius=None):
    """Figura combinada: amplitud, fase y (si hay) pesos armónicos.

    Con ``radius`` el mapa usa longitud de arco en nm con aspecto 1:1 y el ancho de
    la figura se adapta a la razón largo/perímetro del tubo.
    """
    plt = _plt()
    with style():
        h = 1.35  # alto de cada mapa (pulgadas)
        if radius:
            ratio = (z[-1] - z[0]) / (2 * np.pi * radius)
            w = float(np.clip(h * ratio, 1.4, 5.5))
        else:
            w = 3.6
        wb = 2.4 if res is not None else 0.0
        fig = plt.figure(figsize=(w + 1.0 + wb, 2 * h + 0.8), constrained_layout=True)
        gs = fig.add_gridspec(2, 2 if res is not None else 1,
                              width_ratios=[w + 1.0, wb] if res is not None else None)
        a0 = fig.add_subplot(gs[0, 0])
        a1 = fig.add_subplot(gs[1, 0], sharex=a0)
        plot_unrolled_mode(z, phi, amp, phase, center=center, axes=[a0, a1], radius=radius,
                           title=f"f = {f * 1e-9:.3f} GHz")
        if res is not None:
            plot_harmonics(res, ax=fig.add_subplot(gs[:, 1]))
        return fig


def save(fig, base, exts=("pdf", "png")):
    """Guarda ``base.pdf`` y ``base.png`` (300 dpi, bbox ajustado) y cierra la figura."""
    import matplotlib.pyplot as plt
    for ext in exts:
        fig.savefig(f"{base}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
