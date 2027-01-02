# 6 · Magnetoelasticity: stress, strain and magnetism

*Physics notes for the tutorials. Previous: [5 · Currents and torques](5_currents_and_torques.md).
The full derivation for a tube is section 7 of the note of [tutorial 05](../05_curved_to_flat).*

## 6.1 The idea

Stretch a magnet and its magnetic properties change; magnetize it and it changes shape (magnetostriction). The link is
the **magnetoelastic energy**. For a tube it opens a sensor concept: a small force on the ends of the tube changes its
strain, the strain changes the anisotropy, the anisotropy changes the skyrmion, and the skyrmion changes its resonance
frequencies. Reading the FMR frequency measures the force.

![Strain and anisotropy](figures/magnetoelastic.png)

## 6.2 Strain and stress

A small deformation moves every point by a displacement $`\mathbf{u}(\mathbf{r})`$. The **strain** is the symmetric
part of its gradient,

```math
\varepsilon_{ij} = \frac{1}{2}\left(\frac{\partial u_i}{\partial x_j} + \frac{\partial u_j}{\partial x_i}\right) ,
```

a dimensionless tensor: $`\varepsilon_{zz} = 10^{-3}`$ (1 ‰) means stretched by 0.1 % along $`z`$. Forces per unit
area are the **stress** $`\sigma_{ij}`$. In an isotropic elastic material they are related by Hooke's law with two
constants, Young's modulus $`E`$ and Poisson's ratio $`\nu`$. Pulled along one direction, a body gets longer by
$`\sigma/E`$ and thinner in the other two by $`\nu\sigma/E`$.

## 6.3 The magnetoelastic energy

For a cubic or isotropic material the magnetoelastic energy density is

```math
e_{\rm mel} = B_1 \sum_i \varepsilon_{ii}\, m_i^2 + B_2 \sum_{i \ne j} \varepsilon_{ij}\, m_i m_j ,
```

with the magnetoelastic constants $`B_1, B_2`$ (J/m³). For an isotropic material $`B_1 = B_2 = B = -\tfrac{3}{2}\lambda_s
E/(1+\nu)`$, where $`\lambda_s`$ is the saturation magnetostriction. The first term looks like an anisotropy: a strain
along $`x`$ makes $`m_x`$ cheaper or more expensive depending on the sign of $`B_1`$. mumax3 has this term built in
(`B1`, `B2`, and the strain components `exx`, `eyy`, …); the fork fixes the counting of the shear term.

## 6.4 A tube under an axial force

For a thin tube, membrane theory gives the stresses in the wall analytically. A force $`F`$ on the ends produces an
axial stress resultant (force per unit length of circumference)

```math
N_s = \frac{F}{2\pi r\cos\theta}, \qquad N_\varphi = -N_s\,\frac{\kappa_s}{\kappa_\varphi} ,
```

where $`\theta`$ is the slope of the wall. On a cylinder $`N_\varphi = 0`$. On a bulge or a neck the curvature
$`\kappa_s`$ turns part of the axial load into a hoop stress, so **the modulation concentrates the strain**. The film is
in plane stress, so the strain normal to the wall is $`\varepsilon_{nn} = -\tfrac{2\nu}{1-\nu}\,\bar\varepsilon`$, with
$`\bar\varepsilon`$ the mean in-plane strain.

For magnetization close to the normal, the magnetoelastic energy then acts as a change of the normal anisotropy

```math
\Delta K_{\rm mel} = B\,(\bar\varepsilon - \varepsilon_{nn}) = B\,\frac{1+\nu}{1-\nu}\,\bar\varepsilon .
```

It simply adds to $`K_{\rm eff}`$ in the equivalent flat film of chapter 4.4. For the Pt/Co/Ta cylinder of the
tutorials, $`\Delta K_{\rm mel} \approx 0.56`$ kJ/m³ per ‰ of strain, reached with a force of about 1 µN. The
deformation of the geometry itself is negligible: the radius changes by about 30 pm per ‰.

## 6.5 From strain to frequency

A change of $`K_{\rm eff}`$ changes the skyrmion radius (chapter 3.3) and, with it, all its mode frequencies. The
preliminary simulations of the project give shifts of about 0.6 GHz per ‰ for the in-plane mode of a Bloch skyrmion on
a cylinder. Compression and tension shift the modes in opposite directions, so the sign of the force can be read from
the sign of the shift.

## Further reading

* S. Timoshenko and S. Woinowsky-Krieger, *Theory of Plates and Shells* (McGraw-Hill, 1959): membrane theory of shells
  of revolution.
* É. du Trémolet de Lacheisserie, *Magnetostriction: Theory and Applications of Magnetoelasticity* (CRC, 1993).
* F. Vanderveken *et al.*, *Finite difference magnetoelastic simulator*, Open Res. Europe **1**, 35 (2021).
