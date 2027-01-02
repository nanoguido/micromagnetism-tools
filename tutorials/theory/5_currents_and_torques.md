# 5 · Currents and torques

*Physics notes for the tutorials. Previous: [4 · Curved surfaces](4_curved_surfaces.md).
Next: [6 · Magnetoelasticity](6_magnetoelasticity.md).*

## 5.1 Moving magnetization with electric currents

Electrons carry spin. When a current flows through or next to a magnet, the spins of the electrons and the
magnetization exchange angular momentum. The magnetization feels a **torque** that can push domain walls and
skyrmions, much faster and more locally than a magnetic field. This is the basis of racetrack memories and of
skyrmion devices.

Two mechanisms are built into mumax3, and the fork lets both follow a curved surface.

## 5.2 Spin-transfer torque (current through the magnet)

When a spin-polarized current flows *inside* the magnet, the electron spins follow the local magnetization. Where the
magnetization changes in space, they must turn, and they pass the change of angular momentum to the magnetization. The
**Zhang–Li torque** adds to the LLG equation (chapter 1.4):

```math
\frac{\partial \mathbf{m}}{\partial t}\Big|_{\rm STT}
= -(\mathbf{u}\cdot\nabla)\,\mathbf{m} + \beta\,\mathbf{m}\times(\mathbf{u}\cdot\nabla)\,\mathbf{m},
\qquad
\mathbf{u} = \frac{\mu_B P}{e M_s (1+\beta^2)}\,\mathbf{j} .
```

$`\mathbf{u}`$ is a velocity (m/s), proportional to the current density $`\mathbf{j}`$ and its spin polarization $`P`$;
$`\beta`$ (`xi` in mumax3) is the non-adiabaticity. In mumax3: `J`, `Pol`, `xi`.

## 5.3 Spin–orbit torque (current in a neighbouring heavy metal)

In a Pt/Co bilayer the current flows mostly in the platinum. The **spin Hall effect** deflects electrons with opposite
spins to opposite sides, so a spin current with polarization

```math
\boldsymbol{\sigma} = \mathbf{n} \times \hat{\mathbf{j}}
```

flows into the magnet, perpendicular both to the current and to the interface normal $`\mathbf{n}`$. It acts as a
**damping-like torque**

```math
\frac{\partial \mathbf{m}}{\partial t}\Big|_{\rm SOT} = -\gamma\,a_{\rm DL}\,\mathbf{m}\times(\boldsymbol{\sigma}\times\mathbf{m}),
\qquad
a_{\rm DL} = \frac{\hbar\,\theta_{\rm SH}\,j}{2 e\, d\, M_s} ,
```

where $`\theta_{\rm SH}`$ is the spin Hall angle of the heavy metal and $`d`$ the magnet thickness. This is the
torque that moves Néel skyrmions efficiently.

## 5.4 Skyrmions as particles: the Thiele equation

If the skyrmion moves without deforming, $`\mathbf{m}(\mathbf{r} - \mathbf{v}t)`$, the LLG equation reduces to an
equation for its velocity $`\mathbf{v}`$ alone (Thiele, 1973):

```math
\mathbf{G}\times\mathbf{v} + \alpha\,\mathcal{D}\,\mathbf{v} = \mathbf{F} .
```

* $`\mathbf{G} = 4\pi Q\,\hat{\mathbf{z}}`$ (per unit thickness) is the **gyrovector**. It comes from the topological
  charge (chapter 3.2) and acts like the Lorentz force on a charge in a magnetic field: it deflects the motion sideways.
* $`\mathcal{D} = \int \partial_i\mathbf{m}\cdot\partial_i\mathbf{m}\,dA`$ is the **dissipation** tensor, set by the size
  and shape of the skyrmion.
* $`\mathbf{F}`$ is the driving force from the current (or from a field gradient, or from a curvature gradient).

Because of $`\mathbf{G}`$, a skyrmion does not move along the force: it moves at the **skyrmion Hall angle**
$`\tan\theta_{\rm SkH} = G/(\alpha\mathcal{D})`$. With small damping the angle is large.

![Skyrmion Hall effect](figures/thiele.png)

`mmfmr.current` computes $`\mathbf{G}`$, $`\mathcal{D}`$ and $`\mathbf{F}`$ from a simulated skyrmion profile and
solves the Thiele equation for spin-transfer and spin-orbit torques.

## 5.5 Currents on a curved surface

On a tube, a current that flows "along $`z`$" in the Cartesian sense would cut through the film. A physical current
flows **in the film**, along the surface tangent. The fork provides:
* tangential current fields on curved films: the current follows $`\mathbf{e}_s`$ (along the tube) or
  $`\mathbf{e}_\varphi`$ (around it), also over bulges and necks;
* the spin–orbit polarization built from the local normal, $`\boldsymbol{\sigma} = \mathbf{n}\times\hat{\mathbf{j}}`$, so
  that it turns with the surface.

On a tube, a skyrmion pushed along the axis is deflected *around* the tube by the Hall effect. The skyrmion Hall drift
becomes a helical motion, and bulges and necks act as hills or valleys for it, because the curvature changes its
energy (chapter 4.4). The study `studies/S4_tangent_current` explores this.

## Further reading

* S. Zhang and Z. Li, *Roles of nonequilibrium conduction electrons on the magnetization dynamics of ferromagnets*,
  Phys. Rev. Lett. **93**, 127204 (2004).
* A. Manchon *et al.*, *Current-induced spin-orbit torques in ferromagnetic and antiferromagnetic systems*, Rev. Mod.
  Phys. **91**, 035004 (2019).
* A. A. Thiele, *Steady-state motion of magnetic domains*, Phys. Rev. Lett. **30**, 230 (1973).
* W. Jiang *et al.*, *Direct observation of the skyrmion Hall effect*, Nat. Phys. **13**, 162 (2017).
