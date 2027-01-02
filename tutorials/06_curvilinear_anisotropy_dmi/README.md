# 06 · Anisotropy and DMI along the surface normal

> **Physics you need:** [4 · Magnetism on curved surfaces](../theory/4_curved_surfaces.md), sections 4.4 and 4.5.
>
> **You will learn:** to run mumax3 on curved films whose anisotropy and DMI follow the surface normal, and to test the equivalent flat model of tutorial 05.
>
> **Reference:** V. P. Kravchuk *et al.*, Phys. Rev. B **94**, 144402 (2016).
>
> **Cost:** seconds (`hello_normal.mx3`) to ~40 min.

**Goal:** run mumax3 on curved films whose anisotropy axis and interfacial DMI follow the local surface normal, and
check the result against the flat model of tutorial 05.

**Physics.** In a curved film with perpendicular anisotropy, the easy axis is the local normal n(r), not a fixed axis.
For an interfacial DMI, the interface normal is n(r) as well. Plain mumax3 defines the anisotropy axis per region (at
most 256) and the DMI with respect to z, so a curved film can only be approximated by steps. The fork stores one normal
per cell, and the anisotropy and the DMI use it:

```go
ext_NormalFromProfile("R.txt")   // or ext_NormalFromGeom(sigma), or ext_NormalFromFile("n.ovf")
ext_AnisUAlongNormal = true      // E = -Ku1 (m·n)² - Ku2 (m·n)⁴
ext_DindAlongNormal  = true      // E = Dind [ m_n ∇·m - (m·∇) m_n ],  m_n = m·n
```

Tutorial 05 predicts that a Néel skyrmion on a surface of mean curvature $`H`$ behaves like a flat skyrmion with
(chapter 4.4)

```math
D_{\rm eff} = D + 2AH, \qquad K_c = K_{\rm eff} - 2DH - A(H^2 + \Delta^2) .
```

Here we test that prediction on cylinders of three radii.

**Publications:** V. P. Kravchuk *et al.*, Phys. Rev. B **94**, 144402 (2016), for the curvilinear DMI. The material
(Pt/Co/AlOx) is that of J. I. Costilla *et al.*, arXiv:2612.27145 (2026).

## 1. First contact: `hello_normal.mx3` (a few seconds)

```bash
mumax3 hello_normal.mx3
```

The tube is built from two cylinders (`Cylinder(120e-9, inf).Sub(Cylinder(100e-9, inf))`), so no profile file is
needed. `ext_NormalFromGeom(4e-9)` computes the normal of every cell from the shape itself, and
`ext_AnisUAlongNormal = true` makes it the easy axis. The script checks one exact number: with m = n every cell sits on
its easy axis, with $`\mathbf{m} = \hat{\mathbf{x}}`$ only $`\cos^2\varphi`$ of it does, so
$`E_{\rm anis}(\hat{\mathbf{x}})/E_{\rm anis}(\mathbf{n}) = \langle\cos^2\varphi\rangle = 1/2`$. It prints

```
//E_anis(m = x) / E_anis(m = n) = 0.5   (exact: 0.5)
```

and then relaxes from m = x̂. The axis is uniaxial, so each cell falls onto +n or −n: open `hello_normal.out/mn.ovf`
and you see domains with |m·n| ≈ 1 (88 % of the cells above 0.9) separated by walls.

## 2. Three ways to give the normal

| function | when to use it |
|---|---|
| `ext_NormalFromProfile("R.txt")` | surfaces of revolution along z. The normal is analytic, (cos φ, sin φ, −R′)/√(1 + R′²), and exact in every cell even though the mesh is a staircase. Use it together with `ext_ProfileTube("R.txt", d)` |
| `ext_NormalFromGeom(σ)` | any shape built with `SetGeom`. The normal is estimated from the geometry (a smoothed structure tensor). Take σ ≈ half the film thickness. Typical errors: 0.7° on average, 1.6° at most on a tube |
| `ext_NormalFromFile("n.ovf")` | any normal you compute yourself, e.g. with Python, written as an OVF vector file on the same mesh |

`R.txt` has two columns, z and R in metres. `tools/profile.py` writes them, e.g.
`python tools/profile.py gaussian --R0 32 --A 6 --B 30 --zmin -96 --zmax 96 -o bulge.txt` gives
R(z) = 32 + 6 exp(−z²/30²) nm. R is the **outer** radius, and the film occupies R − d ≤ ρ ≤ R.

## 3. Skyrmions on cylinders of three radii (`tube.mx3`, `flat.mx3`)

`tube.mx3` places a Néel skyrmion seed at φ = 0 on a 4 nm Pt/Co/AlOx film (Ms = 1.1 MA/m, A = 16 pJ/m,
K_eff = 0.58 MJ/m³, D = 2.8 mJ/m²) wrapped into a cylinder, periodic along z, and relaxes it. The dipolar interaction
is replaced by its local part (K_eff), so the comparison with the flat model is clean. `flat.mx3` is the flat reference
with the same cells (0.5 nm).

```bash
mumax3 flat.mx3
mumax3 tube.mx3                                   # mid-surface radius 100 nm
# edit profile -> cylinder_R72.txt and SetGridSize(296, 296, 128): radius 70 nm
# edit profile -> cylinder_R52.txt and SetGridSize(216, 216, 128): radius 50 nm
python check.py --flat flat.out --R100 R100.out --R70 R70.out --R50 R50.out -o results
```

(Copy `tube.mx3` to `R100.mx3`, `R70.mx3`, `R50.mx3` so the outputs do not overwrite each other.) On a cylinder
H = 1/(2R) and Δ = −1/(2R). `check.py` measures the skyrmion as the radius of a disk with the same area as its core
(m·n < 0), and solves the radial profile of a flat skyrmion with D_eff and K_c.

Why cylinders and not the Gaussian bulge and neck of the project? The flat model is local: it holds when the curvature
changes little across the skyrmion. With this material the skyrmion is close to its elliptic instability (D/D_c = 0.72),
so it swells quickly with curvature: on a 32 nm tube it is already 20 nm in radius and wraps a third of the
circumference. On a bulge (A = 6 nm, B = 30 nm) it then feels the curvature change and stays smaller than the local
prediction; on the neck it is pushed out of the modulation and disappears. Those are the interesting effects of the
paper, but they are not a test of the formulas.

## 4. The staircase test (`tilt.mx3`)

A flat film tilted by θ with respect to the mesh has the same physics for every θ; only the staircase changes. The
skyrmion size should therefore not depend on θ. Run `tilt.mx3` with `th := 0`, `20` and `45` degrees and pass the runs to
`check.py --tilt 0:tilt0.out --tilt 20:tilt20.out --tilt 45:tilt45.out`. Here the normal comes from
`ext_NormalFromGeom`, so the test checks the geometric normal too.

## Comparison (`check.py`)

| geometry | H (µm⁻¹) | r_sk, mumax3 (nm) | r_sk, flat model (nm) | difference |
|---|---|---|---|---|
| flat | 0 | 5.59 | 5.59 | 0 % |
| cylinder R = 100 nm | 5.0 | 7.30 | 7.43 | −2 % |
| cylinder R = 70 nm | 7.1 | 8.02 | 8.55 | −6 % |
| cylinder R = 50 nm | 10.0 | 9.60 | 10.41 | −8 % |

| tilt | 0° | 20° | 45° |
|---|---|---|---|
| r_sk (nm) | 5.54 | 5.69 | 5.79 |

The skyrmion grows by 30–70 % with curvature, and the flat model follows it within 2–8 %. The staircase alone spreads
the radius by 4 %, so the R = 100 nm point is within it. The difference that remains grows with H, and it has a
clear origin: a cylinder is curved along $`\varphi`$ only ($`\Delta = -H`$ in the convention of tutorial 05), which
gives its two anisotropic terms, $`2A\Delta`$ in the DMI and $`2AH\Delta\,(m_2^2 - m_1^2)`$ in the anisotropy. They make the skyrmion slightly elliptic (axial/azimuthal width
1.16 at R = 50 nm, visible in `skyrmions.png`), and the radial model, which assumes a round skyrmion, leaves them out.
The relaxations take 4–15 minutes each on an RTX 2080 Ti (22 M cells for R = 100 nm).

## What to look at

* **Cell size.** The skyrmion is only ~11 nm across, so the cells must be much smaller: 0.5 nm here. With 1 nm cells
  the staircase test spreads by ±20 %, but at 0.5 nm the spread is a few %. Check this for your own material before
  trusting any curvature effect.
* **Sign of the effect.** With the normal pointing outwards and D > 0, a convex surface (H > 0) increases D_eff and
  lowers K_c, so the skyrmion grows as R shrinks. Putting the heavy metal on the other side (D < 0) reverses the effect.
* **`ext_NormalConfig()`** sets m = n. It must come after the normal has been set.
* **The seed.** `Circle(2*rsk).RotY(pi/2).Intersect(XRange(0, inf))` is a disk of radius rsk through the wall at φ = 0;
  `Uniform(-1, 0, 0)` reverses it there, where n ≈ x̂.
* **Size of the skyrmion vs the tube.** The skyrmion swells as the tube gets thinner; once it wraps a sizeable part of
  the circumference it stops being a local object and the flat model fails. Watch the elongation along z in
  `skyrmions.png`.
* **Changing the mesh** (`SetGridSize`, `SetCellSize`) clears the normal: call `ext_NormalFrom…` again afterwards.

## Try next

* Switch on the dipolar interaction (`EnableDemag = true`, `Ku1 = K_eff + μ0Ms²/2`) and see how far the local model
  remains valid.
* Replace `ext_DindAlongNormal = true` by the standard `Dind` along z: the skyrmion is then only correct at φ = 0 and
  the result depends on where the skyrmion sits.
* Use a Gaussian profile (`tools/profile.py gaussian --R0 32 --A 6 --B 30 ...`) without `SetPBC`, and see where the
  skyrmion goes on a bulge and on a neck.
* Use `Dbulk` instead of `Dind` (a Bloch skyrmion): tutorial 05 predicts a second-order effect, much weaker than for
  Néel.
* Build a spherical cap with `SetGeom(Ellipsoid(...).Sub(Ellipsoid(...)))` and `ext_NormalFromGeom`.

## Expected figures

**`skyrmions.png`**: m·n unrolled around the skyrmion (z horizontal, arc length Rφ vertical) on the three cylinders.

![skyrmions](figures/skyrmions.png)

**`size_vs_curvature.png`**: skyrmion radius relative to the flat film against the mean curvature at its centre (dots:
mumax3, line: flat model), and the staircase test.

![size vs curvature](figures/size_vs_curvature.png)
