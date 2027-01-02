# 1 · Magnetization, energy and the Landau–Lifshitz–Gilbert equation

*Physics notes for the tutorials. Prerequisites: vectors, derivatives, a first course in electromagnetism.*
*Next: [2 · Ferromagnetic resonance, Fourier transforms and the susceptibility](2_fmr_fourier_susceptibility.md).*

## 1.1 The magnetization as a field of small compass needles

A ferromagnet (iron, cobalt, permalloy…) is made of atoms whose magnetic moments tend to point in the same
direction. Micromagnetism does not follow single atoms. It averages them over a small volume and describes the magnet
with a continuous vector field, the **magnetization** $`\mathbf{M}(\mathbf{r}, t)`$ (unit A/m).

Well below the Curie temperature the *length* of $`\mathbf{M}`$ is fixed: it is the saturation magnetization $`M_s`$.
Only its *direction* changes from point to point and in time. We therefore write

```math
\mathbf{M}(\mathbf{r}, t) = M_s\, \mathbf{m}(\mathbf{r}, t), \qquad |\mathbf{m}| = 1 .
```

Think of $`\mathbf{m}`$ as a compass needle at every point of the magnet. mumax3 divides the magnet into small
cells (typically 1–5 nm) and stores one needle $`\mathbf{m}_i`$ per cell. The table of a simulation (`table.txt`)
contains the average of all needles, $`\langle m_x \rangle, \langle m_y \rangle, \langle m_z \rangle`$.

## 1.2 The energy: who wants what

Every configuration $`\mathbf{m}(\mathbf{r})`$ has an energy. The needles arrange themselves to lower it. Each term
of the energy is a "wish" of the material:

| term | energy density | what it wants | mumax3 parameter |
|---|---|---|---|
| exchange | $`A\,\lvert\nabla \mathbf{m}\rvert^2`$ | neighbours parallel (no bending) | `Aex` (J/m) |
| uniaxial anisotropy | $`-K_u\,(\mathbf{m}\cdot\mathbf{u})^2`$ | point along the easy axis $`\mathbf{u}`$ | `Ku1` (J/m³), `AnisU` |
| Zeeman | $`-\mu_0 M_s\,\mathbf{m}\cdot\mathbf{H}_{\rm ext}`$ | point along the applied field | `B_ext` $`= \mu_0 \mathbf{H}_{\rm ext}`$ (T) |
| magnetostatic (demag) | $`-\tfrac{1}{2}\mu_0 M_s\,\mathbf{m}\cdot\mathbf{H}_d`$ | avoid magnetic "charges" at the surfaces | automatic |
| Dzyaloshinskii–Moriya (DMI) | $`D\,[\,m_z \nabla\cdot\mathbf{m} - (\mathbf{m}\cdot\nabla) m_z\,]`$ | a fixed sense of rotation (chirality) | `Dind`, `Dbulk` (J/m²) |

The total energy is the integral of the sum over the volume,
$`E[\mathbf{m}] = \int (e_{\rm ex} + e_{\rm anis} + e_{\rm Z} + e_{\rm d} + e_{\rm DMI})\, dV`$.

Two combinations of these constants appear everywhere in the tutorials:
* the **domain-wall width** $`\Delta_0 = \sqrt{A/K_{\rm eff}}`$, the length over which the magnetization can turn;
* the **critical DMI** $`D_c = 4\sqrt{A K_{\rm eff}}/\pi`$. Above it, the uniform state is no longer the ground
  state and the magnetization winds into spirals. Skyrmions live below it.

In a thin film magnetized perpendicular to its plane, the demagnetizing energy acts like an anisotropy that prefers
the plane: $`K_{\rm eff} = K_u - \tfrac{1}{2}\mu_0 M_s^2`$. A film keeps its magnetization out of plane only if
$`K_{\rm eff} > 0`$.

## 1.3 The effective field

The **effective field** collects all these wishes into one vector at each point. It is minus the derivative of the
energy with respect to the magnetization:

```math
\mathbf{B}_{\rm eff} = -\frac{1}{M_s}\,\frac{\delta E}{\delta \mathbf{m}} .
```

For the Zeeman term alone, $`\mathbf{B}_{\rm eff}`$ is just the applied field. For the anisotropy it is
$`(2K_u/M_s)(\mathbf{m}\cdot\mathbf{u})\,\mathbf{u}`$, a field that pulls $`\mathbf{m}`$ towards the easy axis. For the
exchange it is $`(2A/M_s)\nabla^2\mathbf{m}`$, which pulls each needle towards the average of its neighbours.

The magnetization is in equilibrium when it is parallel to its effective field everywhere. The **torque**
$`\mathbf{m}\times\mathbf{B}_{\rm eff}`$ then vanishes. mumax3 reports its largest value as `MaxTorque` (in tesla).
We stop a relaxation when `MaxTorque` is below $`10^{-4}`$ T.

## 1.4 The Landau–Lifshitz–Gilbert equation: precession plus damping

A magnetic moment is also an angular momentum. A field does not simply rotate it towards the field direction, as it
would an electric dipole. Instead it makes it **precess** around the field, like a spinning top around gravity.
Energy losses (to the lattice, to electrons) slowly bring it towards the field. The Landau–Lifshitz–Gilbert (LLG)
equation, which mumax3 solves in every cell, contains both effects:

```math
\frac{\partial \mathbf{m}}{\partial t}
= \underbrace{-\frac{\gamma}{1+\alpha^2}\,\mathbf{m}\times\mathbf{B}_{\rm eff}}_{\text{precession}}
\;\underbrace{-\;\frac{\gamma\,\alpha}{1+\alpha^2}\,\mathbf{m}\times(\mathbf{m}\times\mathbf{B}_{\rm eff})}_{\text{damping}} .
```

* $`\gamma = 1.7595\times 10^{11}`$ rad/(s T) is the gyromagnetic ratio. In a field of 1 T the magnetization precesses
  at $`\gamma/2\pi \approx 28`$ GHz. This is why magnetic resonances lie in the gigahertz range.
* $`\alpha`$ is the **Gilbert damping**, a dimensionless number. Permalloy has $`\alpha \approx 0.01`$: the
  magnetization turns about a hundred times around the field before it settles.

![Precession and damping](figures/precession.png)

The tutorials use $`\alpha`$ in two different ways:
1. **Relaxation:** a large damping ($`\alpha = 0.5`$–1) brings the magnetization quickly to the nearest energy
   minimum. The dynamics is not physical, but the final state is.
2. **Dynamics:** the real damping of the material ($`\alpha = 0.01`$) for the resonances.

## 1.5 Small oscillations are the eigenmodes of the magnet

Once the magnetization is at rest, a small kick makes it oscillate around its equilibrium
$`\mathbf{m}_0(\mathbf{r})`$. For small amplitudes we write $`\mathbf{m} = \mathbf{m}_0 + \delta\mathbf{m}`$ and keep
only terms linear in $`\delta\mathbf{m}`$. The LLG equation then becomes linear, and its solutions are a set of
**eigenmodes**. Each eigenmode has:
* a frequency $`f_k`$ (the resonance frequency);
* a spatial profile $`\delta\mathbf{m}_k(\mathbf{r})`$ (where the magnet moves, and with which phase);
* a linewidth proportional to $`\alpha f_k`$ (how fast it decays).

Any small motion of the magnet is a superposition of its eigenmodes. This is the object of ferromagnetic resonance,
the topic of the [next chapter](2_fmr_fourier_susceptibility.md).

For a uniformly magnetized ellipsoid the eigenmode is simple: the whole magnetization precesses in phase. Its
frequency is given by **Kittel's formula**,

```math
f = \frac{\gamma}{2\pi}\,\mu_0 \sqrt{\big[H_0 + (N_x - N_z) M_s\big]\big[H_0 + (N_y - N_z) M_s\big]} ,
```

where $`H_0`$ is the static field (applied field plus anisotropy field $`2K_u/\mu_0 M_s`$) along the magnetization
(here the $`z`$ axis), and $`N_x, N_y, N_z`$ are the demagnetizing factors of the ellipsoid
($`N_x + N_y + N_z = 1`$). It is the reference of [tutorial 02](../02_nanopillar_susceptibility).

## Further reading

* A. Aharoni, *Introduction to the Theory of Ferromagnetism* (Oxford, 2000): energy terms and demagnetizing factors.
* D. D. Stancil and A. Prabhakar, *Spin Waves: Theory and Applications* (Springer, 2009): the LLG equation and
  Kittel's formula.
* A. Vansteenkiste *et al.*, *The design and verification of MuMax3*, AIP Adv. **4**, 107133 (2014).
