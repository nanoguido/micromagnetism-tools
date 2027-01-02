# 3 · Skyrmions and their modes

*Physics notes for the tutorials. Previous: [2 · FMR, Fourier transforms and the susceptibility](2_fmr_fourier_susceptibility.md).
Next: [4 · Curved surfaces](4_curved_surfaces.md).*

## 3.1 What a magnetic skyrmion is

Take a film magnetized "up" ($`m_z = +1`$). A **skyrmion** is a small round region where the magnetization points
"down", surrounded by a wall in which it turns smoothly from down to up. Seen from above it looks like a bubble, a few
to a few hundred nanometres wide.

![Néel and Bloch skyrmions](figures/skyrmions.png)

*Left: the out-of-plane component along a line through the centre. Middle and right: the two kinds of skyrmion
(colour: $`m_z`$; arrows: in-plane component).*

We describe it with the polar angle $`\theta(r)`$ of the magnetization, which goes from $`\pi`$ at the centre to $`0`$
far away, and with the direction in which the in-plane part points:

```math
\mathbf{m} = \big(\sin\theta(r)\cos(\varphi + \psi),\ \sin\theta(r)\sin(\varphi + \psi),\ \cos\theta(r)\big) .
```

Here $`\varphi`$ is the polar angle around the centre and $`\psi`$ the **helicity**:
* $`\psi = 0`$ or $`\pi`$: a **Néel** skyrmion. The magnetization turns along the radius, like the spokes of a wheel.
  Interfacial DMI, from a heavy metal under the magnet (Pt/Co), selects it.
* $`\psi = \pm\pi/2`$: a **Bloch** skyrmion. The magnetization turns around the centre, like a whirl. Bulk DMI, in
  crystals without inversion symmetry (FeGe, MnSi), selects it.

The **radius** is where $`m_z = 0`$. A good approximation to the profile is two walls of width $`w`$ at distance
$`R`$ from the centre, $`\theta(r) = 2\arctan[\sinh(R/w)/\sinh(r/w)]`$.

## 3.2 Topology: why a skyrmion does not simply disappear

The skyrmion wraps the magnetization once around the whole unit sphere. This is counted by the **topological
charge**

```math
Q = \frac{1}{4\pi}\int \mathbf{m}\cdot\left(\frac{\partial\mathbf{m}}{\partial x}\times\frac{\partial\mathbf{m}}{\partial y}\right) dx\,dy = \pm 1 .
```

A continuous deformation cannot change an integer. To remove the skyrmion, the magnetization has to break its
continuity at one point, which costs energy. This is why skyrmions can be long-lived. On a lattice of cells the
protection is not absolute: a skyrmion can still collapse when it shrinks to a few cells.

## 3.3 What keeps a skyrmion alive

Three energies compete (chapter 1.2):
* **exchange** wants to make the wall wider and costs about $`8\pi A d`$ for the whole texture ($`d`$ is the film
  thickness), independent of the size;
* **anisotropy** (with the demagnetizing energy, $`K_{\rm eff}`$) wants a narrow wall and a small skyrmion;
* **DMI** lowers the energy of the wall if it turns with the right sense. It favours a large skyrmion.

In zero field an isolated skyrmion is stable for $`0 < D < D_c = 4\sqrt{A K_{\rm eff}}/\pi`$. Its radius grows with
$`D/D_c`$. Far below $`D_c`$ it is small, close to the collapse limit. Close to $`D_c`$ it grows without bound, and
above $`D_c`$ the magnetization forms spirals. A useful estimate (Wang, Yuan, Wang, Commun. Phys. 2018) is

```math
R_{\rm sk} \approx \pi D\,\sqrt{\frac{A}{16 A K_{\rm eff}^2 - \pi^2 D^2 K_{\rm eff}}} .
```

For $`D \ll D_c`$ this is $`R_{\rm sk} \approx \pi D/(4K_{\rm eff})`$, and it diverges at $`D = D_c`$.

## 3.4 The modes of a skyrmion

A skyrmion is an object with its own internal dynamics. Like a drum, it has eigenmodes (chapter 1.5) in which its wall
moves in a definite pattern. We label them by the **azimuthal number** $`n`$: going once around the skyrmion, the
oscillation has the phase $`e^{in\varphi}`$.

![Skyrmion modes](figures/skyrmion_modes.png)

| mode | $`n`$ | what moves | excited by |
|---|---|---|---|
| breathing | 0 | the radius grows and shrinks | a field along the normal ($`z`$) |
| gyration (clockwise, counterclockwise) | ±1 | the whole skyrmion circles around its position | a field in the plane |
| elliptical, triangular… | ±2, ±3… | the wall deforms | in-plane fields, weakly; become visible when the skyrmion is deformed |

The sign of $`n`$ says whether the pattern turns clockwise or counterclockwise. The two senses of gyration have
very different frequencies, because the topological charge acts like a magnetic field on a charged particle: the
skyrmion prefers one sense of rotation (chapter 5.4).

These modes lie **below the magnon gap** of the film, the frequency of its uniform precession,
$`f_{\rm gap} \approx (\gamma/2\pi)\,2K_{\rm eff}/M_s`$. They cannot radiate spin waves into the film, so they stay
localized on the skyrmion. This is what makes them visible as sharp peaks.

## 3.5 How the tutorials identify a mode

1. **The spectrum** $`\chi''(f)`$ shows the frequencies (chapter 2).
2. **The localization** compares the power of a mode on the skyrmion with its power far from it: a skyrmion mode is
   much stronger on the skyrmion.
3. **The azimuthal decomposition** of the mode map: the amplitude around a circle centred on the skyrmion is split into
   $`e^{in\varphi}`$ components. A breathing mode is mostly $`n = 0`$, a gyration mode mostly $`n = \pm 1`$.

Tutorials [03](../03_flat_skyrmion_modes) and [04](../04_mode_maps) do this for a flat film,
[07](../07_tube_skyrmion_modes) for a skyrmion on a nanotube.

## Further reading

* A. Fert, N. Reyren, V. Cros, *Magnetic skyrmions: advances in physics and potential applications*, Nat. Rev. Mater.
  **2**, 17031 (2017).
* M. Mochizuki, *Spin-wave modes and their intense excitation effects in skyrmion crystals*, Phys. Rev. Lett. **108**,
  017601 (2012).
* X. S. Wang, H. Y. Yuan, X. R. Wang, *A theory on skyrmion size*, Commun. Phys. **1**, 31 (2018).
