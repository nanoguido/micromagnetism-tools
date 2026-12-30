# 02 · From a curved shell to an equivalent flat film

**Goal:** understand, with the full derivation, why a thin film on a curved surface behaves like a flat film with
extra DMI and anisotropy, and get the effective parameters for any surface.

**Physics.** On a curved film the natural magnetization components are taken in a frame that follows the surface:
two tangential components and the normal one, m_n = m·n. Written in this frame, the exchange energy produces three
extra terms:
* a **DMI** of strength 2AH, where H is the mean curvature;
* an **anisotropic DMI** of strength 2AΔ, where Δ is the difference of the principal curvatures;
* an **anisotropy** A(H² + Δ²).

The material's own DMI adds further terms: 2DH m_n² for interfacial DMI and −2DΔ m₁m₂ for bulk DMI. At second order
the metric is also curved. Put together, these give a flat model with effective parameters:

| skyrmion | effective DMI | effective anisotropy |
|---|---|---|
| Néel (interfacial DMI) | D + 2AH, first order | K_eff − 2DH − A(H² + Δ²) |
| Bloch (bulk DMI) | √(D² + 4A²H²), second order | K_eff − A(H² + Δ²) |

This difference in order is why Néel and Bloch skyrmions respond so differently to the same deformation of a tube.

**Publications:**
* Y. Gaididei, V. P. Kravchuk, D. D. Sheka, Phys. Rev. Lett. **112**, 257203 (2014): curvature effects in the
  exchange energy.
* V. P. Kravchuk *et al.*, Phys. Rev. B **94**, 144402 (2016): interfacial DMI on curved shells.

## Run

```bash
python tutorials/04_curved_to_flat/check.py                          # 19 symbolic checks, about 10 s
cd tutorials/04_curved_to_flat && latexmk -pdf derivation.tex        # rebuild the PDF
```

`check.py` needs `sympy` and `matplotlib`. It verifies every boxed formula of the note, prints `PASS`/`FAIL` for each,
and draws `figures/curvatures.png`.

## What is in `derivation.tex` / `derivation.pdf` (8 pages)

1. **Geometry of a general surface** r(u¹, u²):
   * the metric, the outward normal, the second fundamental form b_αβ and the Christoffel symbols;
   * the curvatures H, Δ and K;
   * the orthonormal Darboux frame (e₁, e₂, n), with D_a e_b = ω_a ε_bc e_c − h_ab n and D_a n = h_ab e_b.
2. **Derivative of m in the local frame**, the central formula:
   (D_a m)_c = 𝒟_a m_c + h_ac m_n and (D_a m)_n = D_a m_n − h_ab m_b.
   The connection ω (from the Christoffel symbols) is intrinsic; the terms with h are extrinsic and produce all of the
   curvature-induced chirality.
3. **Thin-shell reduction**: when the reduction holds and what it drops.
4. **Energy terms** for any surface: exchange, interfacial DMI (with the two possible conventions for m_n), bulk DMI,
   anisotropy along the normal, local magnetostatics, and the Zeeman energy (a uniform field is not uniform in the
   local frame).
5. **The equivalent flat model**:
   * effective DMI and anisotropy;
   * the best helicity for Bloch skyrmions;
   * Riemann normal coordinates for the metric at second order, G(r) = r − Kr³/6;
   * the limits of validity.
6. **Special surfaces**: surface of revolution R(z), cylinder, sphere, Gaussian bulge and neck, and a gently curved graph
   z = h(x, y).
7. **How the code does it**: the mumax3 fork does not map anything. It simulates the shell on a Cartesian grid with a
   per-cell normal (`ext_NormalFromProfile`, `ext_AnisUAlongNormal`, `ext_DindAlongNormal`). All of these terms, plus
   the non-local magnetostatics, appear by themselves. The flat model is used to predict and interpret the results.

## What to look at

* **Signs.** The normal points outwards, κ > 0 means convex seen from outside, and the frame (e₁, e₂, n) is
  right-handed. For a tube, e₁ = e_φ and e₂ = e_s (along the meridian). Changing the heavy-metal side (D → −D) is
  equivalent to H → −H, so the same bulge can enlarge or shrink a Néel skyrmion.
* **Convention for m_n in the interfacial DMI.** If m_n = m·n is differentiated as a scalar field (the gradient of n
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

## Try next

* Use the Gaussian values of `check.py` to estimate the size of a Néel skyrmion on a bulge and a neck from D_eff and
  K_c (for example with the formula of Wang, Yuan and Wang), and compare with the simulations of tutorial 06.
* Add a sinusoidal modulation R(z) = R_b + A cos(2πz/λ) to the figure and find where H, Δ and K change sign.
* Derive the curvature terms for a torus with check.py: parametrize it, compute b_αβ and compare with the formulas.

## Expected figures

**`figures/curvatures.png`**: mean curvature H, curvature anisotropy Δ and Gaussian curvature K along a Gaussian bulge
(red) and neck (blue) on a tube of radius 100 nm; the dashed lines are the cylinder.

![curvatures](figures/curvatures.png)
