# 05 · From a curved shell to an equivalent flat film

> **Physics you need:** [4 · Magnetism on curved surfaces](../theory/4_curved_surfaces.md) (and [6 · Magnetoelasticity](../theory/6_magnetoelasticity.md) for section 7).
>
> **You will learn:** why a film on a curved surface behaves like a flat film with extra DMI and anisotropy, with the full derivation for any surface.
>
> **Reference:** Y. Gaididei, V. P. Kravchuk, D. D. Sheka, Phys. Rev. Lett. **112**, 257203 (2014); V. P. Kravchuk *et al.*, Phys. Rev. B **94**, 144402 (2016).
>
> **Cost:** no GPU: `check.py` runs 26 symbolic checks in ~15 s.

**Goal:** understand, with the full derivation, why a thin film on a curved surface behaves like a flat film with
extra DMI and anisotropy, and get the effective parameters for any surface.

**Physics.** On a curved film the natural magnetization components are taken in a frame that follows the surface:
two tangential components and the normal one, $`m_n`$ = m·n. Written in this frame, the exchange energy produces three
extra terms:
* a **DMI** of strength $`2AH`$, where $`H`$ is the mean curvature;
* an **anisotropic DMI** of strength $`2A\Delta`$, where $`\Delta`$ is the difference of the principal curvatures;
* an **anisotropy** $`A(H^2 + \Delta^2)`$.

The material's own DMI adds further terms: $`2DH\,m_n^2`$ for interfacial DMI and $`-2D\Delta\,m_1 m_2`$ for bulk DMI. At second order
the metric is also curved. Put together, these give a flat model with effective parameters:

| skyrmion | effective DMI | effective anisotropy |
|---|---|---|
| Néel (interfacial DMI) | $`D + 2AH`$ (first order) | $`K_{\rm eff} - 2DH - A(H^2 + \Delta^2)`$ |
| Bloch (bulk DMI) | $`\sqrt{D^2 + 4A^2H^2}`$ (second order) | $`K_{\rm eff} - A(H^2 + \Delta^2)`$ |

This difference in order is why Néel and Bloch skyrmions respond so differently to the same deformation of a tube.

**Publications:**
* Y. Gaididei, V. P. Kravchuk, D. D. Sheka, Phys. Rev. Lett. **112**, 257203 (2014): curvature effects in the
  exchange energy.
* V. P. Kravchuk *et al.*, Phys. Rev. B **94**, 144402 (2016): interfacial DMI on curved shells.

## Run

```bash
python tutorials/05_curved_to_flat/check.py                          # 26 symbolic checks, about 15 s
cd tutorials/05_curved_to_flat && latexmk -pdf derivation.tex        # rebuild the PDF
```

`check.py` needs `sympy` and `matplotlib`. It verifies every boxed formula of the note, prints `PASS`/`FAIL` for each,
and draws `figures/curvatures.png`.

## What is in `derivation.tex` / `derivation.pdf` (11 pages)

1. **Geometry of a general surface** r(u¹, u²):
   * the metric, the outward normal, the second fundamental form b_αβ and the Christoffel symbols;
   * the curvatures H, Δ and K;
   * the orthonormal Darboux frame (e₁, e₂, n), with D_a e_b = ω_a ε_bc e_c − h_ab n and D_a n = h_ab e_b.
2. **Derivative of m in the local frame**, the central formula:
   (D_a m)_c = 𝒟_a m_c + h_ac $`m_n`$ and (D_a m)_n = D_a $`m_n`$ − h_ab m_b.
   The connection ω (from the Christoffel symbols) is intrinsic; the terms with h are extrinsic and produce all of the
   curvature-induced chirality.
3. **Thin-shell reduction**: when the reduction holds and what it drops.
4. **Energy terms** for any surface: exchange, interfacial DMI (with the two possible conventions for $`m_n`$), bulk DMI,
   anisotropy along the normal, local magnetostatics, and the Zeeman energy (a uniform field is not uniform in the
   local frame).
5. **The equivalent flat model**:
   * effective DMI and anisotropy;
   * the best helicity for Bloch skyrmions;
   * Riemann normal coordinates for the metric at second order, G(r) = r − Kr³/6;
   * the limits of validity.
6. **Special surfaces**: surface of revolution R(z), cylinder, sphere, Gaussian bulge and neck, and a gently curved graph
   z = h(x, y).
7. **Mechanical deformation and magnetoelastic coupling** (tube under an axial force F, thin-shell membrane theory):
   * stress resultants N_s = F/(2πr cos θ) and N_φ = −N_s κ_s/κ_φ; plane-stress strains ε_ss, ε_φφ, ε_nn;
   * strain at the centre of a Gaussian bulge or neck: the force concentrates as 1/r, corrected by 2A r/B²;
   * displacements and the deformed profile: the change of curvature is of order ε and negligible;
   * magnetoelastic energy in the local frame (B₁ = B₂ = B): an anisotropy along the normal
     ΔK_mel = B(ε̄ − ε_nn) = −¾λ_s(σ_s + σ_φ), and an in-plane term (B/2)(ε_ss − ε_φφ)(m_s² − m_φ²) that adds to the
     curvature term 2AHΔ;
   * sensor sensitivity ΔK_mel(0)/F, and how `mmfmr.strain` and the mumax3 magnetoelastic module use it.
8. **How the code does it**: the mumax3 fork does not map anything. It simulates the shell on a Cartesian grid with a
   per-cell normal (`ext_NormalFromProfile`, `ext_AnisUAlongNormal`, `ext_DindAlongNormal`). All of these terms, plus
   the non-local magnetostatics, appear by themselves. The flat model is used to predict and interpret the results.

## What to look at

* **Signs.** The normal points outwards, κ > 0 means convex seen from outside, and the frame (e₁, e₂, n) is
  right-handed. For a tube, e₁ = e_φ and e₂ = e_s (along the meridian). Changing the heavy-metal side (D → −D) is
  equivalent to H → −H, so the same bulge can enlarge or shrink a Néel skyrmion.
* **Convention for $`m_n`$ in the interfacial DMI.** If $`m_n`$ = m·n is differentiated as a scalar field (the gradient of n
  included), the curvature term is 2DH m_n². If n is held fixed, it becomes DH m_n² + DΔ(m₂² − m₁²). `check.py` verifies
  both. The code uses the first, because its kernel computes ∇(m·n).
* **Bloch on a sphere.** Δ = 0 on a sphere, so a Bloch film feels no first-order term from its own DMI. Its whole
  first-order coupling to curvature goes through the exchange-induced Néel DMI 2AH, which is orthogonal to its own DMI.

## Checks (`check.py`)

| check | method |
|---|---|
| frame equations, κ_s = −R''/g³, κ_φ = 1/(Rg), K = −ρ''/ρ | exact, surface of revolution |
| components of D_a m | against the Cartesian derivative |
| exchange = flat + DMI 2h_ab(…) + anisotropy | algebraic, general symmetric h |
| split into 2AH (Néel) and 2AΔ (C₂ᵥ); A(H² + Δ²)m_n² + 2AHΔ(m₂² − m₁²) | principal frame |
| interfacial DMI, both conventions; bulk DMI | algebraic |
| cylinder: \|∇m\|² and m·∇×m | against the Cartesian gradient and curl |
| round skyrmion: ⟨L^N⟩ ∝ cos ψ, ⟨L^B⟩ ∝ sin ψ, same radial integral; D_eff = √(D_N² + D_B²) | azimuthal integral |
| sphere: G = a sin(r/a) = r − Kr³/6 | series |
| Gaussian: κ_s(0) = 2A/B², κ_φ(0) = 1/R₀, H(0), K(0) | exact |
| graph z = h(x, y): h_ab = −∂_a∂_b h | exact at a flat point |
| membrane equilibrium, ε_nn = −2ν/(1−ν) ε̄, strains at the centre of a Gaussian | algebraic |
| e_mel is frame invariant; decomposition into ΔK_mel m_n² and the in-plane term | rotation Q = (e_s, e_φ, n) |
| ΔK_mel = B(1+ν)/(1−ν) ε̄ = −¾λ_s(σ_s + σ_φ); sensitivity ΔK_mel(0)/F | algebraic |
| numbers in the text: ε_ss(0) = 1.258 ε₀ (A = −20 nm), F = 1.09 µN per ‰ | numeric |

## Try next

* Use the Gaussian values of `check.py` to estimate the size of a Néel skyrmion on a bulge and a neck from D_eff and
  K_c (for example with the formula of Wang, Yuan and Wang), and compare with the simulations of tutorial 07.
* Add a sinusoidal modulation R(z) = R_b + A cos(2πz/λ) to the figure and find where H, Δ and K change sign.
* Derive the curvature terms for a torus with check.py: parametrize it, compute b_αβ and compare with the formulas.

## Expected figures

**`figures/curvatures.png`**: mean curvature H, curvature anisotropy Δ and Gaussian curvature K along a Gaussian bulge
(red) and neck (blue) on a tube of radius 100 nm; the dashed lines are the cylinder.

![curvatures](figures/curvatures.png)
