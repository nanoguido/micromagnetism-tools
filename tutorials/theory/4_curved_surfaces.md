# 4 · Magnetism on curved surfaces

*Physics notes for the tutorials. Previous: [3 · Skyrmions and their modes](3_skyrmions_and_modes.md).
Next: [5 · Currents and torques](5_currents_and_torques.md). The full derivation, for any surface, is in
[tutorial 05](../05_curved_to_flat) (LaTeX and PDF, checked with sympy).*

## 4.1 Why curvature matters

Bend a thin magnetic film into a tube and its magnetization cannot simply stay "up": "up" has no meaning on a tube.
What the material prefers is to point **along the normal** of its surface, the direction perpendicular to the film at
each point, because its anisotropy comes from the interfaces. The natural language is then a frame that moves with the
surface. Written in that frame, the familiar energies of a flat film acquire new terms. **Curvature alone creates an
effective DMI and an effective anisotropy.** This is the physics behind tutorials 05–08 and the paper.

## 4.2 Describing a surface: normal and curvatures

A nanotube with a modulated radius is a **surface of revolution**: at height $`z`$ its radius is $`R(z)`$. In the
tutorials

```math
R(z) = R_0 + A\,e^{-(z/B)^2} ,
```

a **bulge** for $`A > 0`$ and a **neck** for $`A < 0`$. $`B`$ is the axial width of the modulation.

At each point of the surface we attach three unit vectors, the **local frame**:
* $`\mathbf{e}_\varphi`$, tangent and pointing around the tube;
* $`\mathbf{e}_s`$, tangent and pointing along the tube (along the meridian, the line at constant $`\varphi`$);
* $`\mathbf{n} = \mathbf{e}_\varphi \times \mathbf{e}_s`$, the outward **normal**.

![Local frame](figures/local_frame.png)

How fast the normal turns as we move along the surface is measured by the two **principal curvatures** (inverse
radii of curvature). For a surface of revolution they are

```math
\kappa_\varphi = \frac{1}{R\sqrt{1+R'^2}} ,
\qquad
\kappa_s = -\frac{R''}{(1+R'^2)^{3/2}} .
```

* $`\kappa_\varphi`$ is the curvature around the tube, about $`1/R`$: large for thin tubes.
* $`\kappa_s`$ is the curvature along the tube. It is zero for a cylinder. At the centre of the modulation it is
  $`2A/B^2`$: positive on a bulge (curved like the circumference) and negative on a neck (a saddle).

![Curvatures of a bulge and a neck](figures/curvatures.png)

Two combinations appear in the energy: the **mean curvature** $`H = (\kappa_s + \kappa_\varphi)/2`$ and the
**curvature difference** $`\Delta = (\kappa_\varphi - \kappa_s)/2`$. (Their product combination, the Gaussian curvature
$`K = \kappa_s\kappa_\varphi`$, enters at second order through the metric.)

## 4.3 Where the new terms come from

The exchange energy $`A|\nabla\mathbf{m}|^2`$ measures how fast the *Cartesian* components of $`\mathbf{m}`$ change.
Suppose the magnetization points exactly along the normal everywhere on a cylinder, $`\mathbf{m} = \mathbf{n}`$. In the
local frame nothing changes: $`m_n = 1`$ at every point. But the normal itself turns around the tube, so the Cartesian
components change, and the exchange energy is $`A\kappa_\varphi^2 > 0`$. Part of the exchange energy is "hidden" in the
turning of the frame.

Writing the gradient in the local frame makes this explicit: the derivative of the tangential components picks up
terms proportional to the curvatures times $`m_n`$, and vice versa. Expanding $`|\nabla\mathbf{m}|^2`$ gives the
ordinary flat-film exchange plus

* a term **linear in the gradient**, of the DMI form, with strength $`2AH`$. It prefers one sense of rotation of the
  magnetization relative to the normal, exactly like an interfacial DMI;
* an anisotropic DMI of strength $`2A\Delta`$;
* terms without gradients, which act as an **anisotropy** of strength $`A(H^2 + \Delta^2)`$.

The material's own DMI also picks up a curvature correction: an interfacial DMI adds $`2DH\,m_n^2`$, an anisotropy term.

## 4.4 The equivalent flat film

Averaging over the directions in the plane gives a flat film with effective parameters (tutorial 05, section 5):

| skyrmion | effective DMI | effective anisotropy | order in the curvature |
|---|---|---|---|
| Néel (interfacial DMI $`D`$) | $`D_{\rm eff} = D + 2AH`$ | $`K_c = K_{\rm eff} - 2DH - A(H^2 + \Delta^2)`$ | first |
| Bloch (bulk DMI $`D`$) | $`D_{\rm eff} = \sqrt{D^2 + 4A^2H^2}`$ | $`K_c = K_{\rm eff} - A(H^2 + \Delta^2)`$ | second |

The curvature-induced DMI always has the Néel form. For a Néel skyrmion it simply adds to $`D`$, so a small change of
curvature changes the skyrmion **linearly**. For a Bloch skyrmion it is perpendicular to the Bloch rotation and adds
in quadrature: the effect is **quadratic** and much smaller. This is why, in [tutorial 08](../08_cylinder_bulge_neck),
the Néel modes shift strongly between a neck and a bulge and the Bloch modes hardly move.

**Orders of magnitude.** For our Pt/Co/Ta tube ($`A = 1.33`$ pJ/m, $`R = 110`$ nm), $`2AH \approx A/R = 0.012`$ mJ/m²,
about 8 % of the intrinsic $`D = 0.15`$ mJ/m². Small, but the skyrmion radius is sensitive to $`D/D_c`$, so the modes
shift by tens of percent.

**Can curvature alone make a skyrmion?** With $`D = 0`$ the only parameter of a cylinder is the ratio of the wall
width to the radius, $`\Delta_0/R`$. A skyrmion exists only for $`0.6 \lesssim \Delta_0/R \lesssim 0.93`$: the tube must
be about as thin as a domain wall is wide (study `studies/S3_dmi_free_curvature`).

## 4.5 Curved surfaces in mumax3

mumax3 uses a Cartesian grid of cubes. A tube is built from the cells whose centres lie inside the shell, so its
surface is a **staircase**. The fork adds what is needed to work on curved films:
* `ext_NormalFromProfile(file)` computes the normal $`\mathbf{n}`$ in every cell from a profile $`R(z)`$;
* `ext_AnisUAlongNormal = true` puts the anisotropy axis along $`\mathbf{n}`$;
* `ext_DindAlongNormal = true` makes the interfacial DMI act relative to $`\mathbf{n}`$ instead of $`z`$;
* `EdgeSmooth` weights the boundary cells by the fraction of their volume inside the shell, and `OpenBC = true`
  avoids a spurious DMI boundary condition on every step of the staircase.

The exchange is computed in Cartesian components, so the curvature terms of section 4.3 appear automatically: nothing
is added by hand. The **flat twin** of a tube is a flat film with $`D_{\rm eff}(z)`$ and $`K_c(z)`$ set row by row; the
comparison of the two tells how much of the physics the effective model captures.

## Further reading

* Y. Gaididei, V. P. Kravchuk, D. D. Sheka, *Curvature effects in thin magnetic shells*, Phys. Rev. Lett. **112**,
  257203 (2014).
* V. P. Kravchuk *et al.*, *Topologically stable magnetization states on a spherical shell: curvature-stabilized
  skyrmions*, Phys. Rev. B **94**, 144402 (2016).
* R. Streubel *et al.*, *Magnetism in curved geometries*, J. Phys. D **49**, 363001 (2016).
