# Analytic model: Bloch skyrmion in a modulated nanotube R(z)

Files: `derivation.py` (sympy; LaTeX in `derivation_latex.txt`), `stability.py` (numerical, ~2 min),
`results.json`, `figures/`.
Material: Ms = 1.1e5 A/m, A = 8.78 pJ/m, D = 1.2 mJ/m² (bulk), K = 2.1e5 J/m³ (axis = local normal), d = 10 nm.
K_eff = K − μ0Ms²/2 = 2.024e5 J/m³, ℓ_w = 6.59 nm, D_c = 1.697 mJ/m², κ = D/D_c = 0.707.

## 1. Assumptions
* Thin layer: m depends only on the mid surface (R_mid = R − d/2; curvatures of the parallel surface,
  κ_i,mid = κ_i/(1 − dκ_i/2)). The correction dκ ≤ 0.2 for R0 = 50, but reaches 0.4–0.6 in necks of R ≈ 20–25 nm
  (the model is not reliable there).
* Local magnetostatics: −(μ0Ms²/2) m_n² → K_eff. μ0Ms²/2 = 7.6e3 J/m³ = 3.6 % of K. The non-local thin-layer
  correction for a Bloch skyrmion (surface charges, Büttner 2018) is O(μ0Ms² d·πρ²) ≈ 1e-20 J, < 1 % of E_sk ≈ 1.7 aJ.
  The curvature-induced volume-charge term (∝ Ms·H·m_n) is even smaller. They are neglected.
* Curvatures for R(z), outward normal n = (cosφ, sinφ, −R')/g, g = √(1+R'²):
  κ_s = −R''/g³ (> 0 in a bulge, < 0 in a neck), κ_φ = 1/(R g), Ω = R'/(R g) (connection).

## 2. Curvilinear functional (verified symbolically)
Right-handed frame (e_u, e_v, n) = (e_φ, e_s, n); m = m_u e_φ + m_v e_s + m_n n. `derivation.py` verifies the frame
relations and that D_u m and D_v m in components coincide with the Cartesian derivative:

D_u m = (∂_u m_u + Ω m_v + κ_φ m_n,  ∂_u m_v − Ω m_u,  ∂_u m_n − κ_φ m_u),
D_v m = (∂_v m_u,  ∂_v m_v + κ_s m_n,  ∂_v m_n − κ_s m_v).

e = A(|D_u m|² + |D_v m|²) + D m·(∇×m) + K_eff(1 − m_n²), where ∇×m = e_u×D_u m + e_v×D_v m. Separated by order in κ:

* Exchange O(κ), an effective Néel-type DMI with D_i = 2Aκ_i:
  2A[κ_φ(m_n ∂_u m_u − m_u ∂_u m_n) + κ_s(m_n ∂_v m_v − m_v ∂_v m_n)] (+ 2AΩκ_φ m_n m_v).
* Exchange O(κ²), an effective anisotropy: A[κ_φ²(m_u² + m_n²) + κ_s²(m_v² + m_n²)].
* Bulk DMI O(κ), an off-diagonal anisotropy: **D(κ_φ − κ_s) m_φ m_s**.
* Check with the cylinder (κ_s = 0, κ_φ = 1/R): (A/R²)(m_φ² + m_n²) + (2A/R)(m_n ∂_u m_φ − m_φ ∂_u m_n) +
  (D/R) m_φ m_z, which is the known result (Sheka et al.).

## 3. Collective coordinates
Ansatz m = (sinθ cos(χ+ψ), sinθ sin(χ+ψ), cosθ) in the tangent plane (u = r cosχ, v = r sinχ), with constant
curvatures and Ω = 0. Ω is the geodesic curvature of the parallels: it is a gauge effect, because the ansatz with
parallel-transported phase cancels it to first order. We use θ = 2 arctan[sinh(ρ/w)/sinh(r/w)]. Averaging over χ (sympy):

⟨e⟩ = A(θ'² + sin²θ/r²) + [D sinψ + 2AH cosψ](θ' + sinθ cosθ/r) + [K_eff − A(κ_s² + κ_φ²)/2] sin²θ + const,
with H = (κ_s + κ_φ)/2.

* The user's functional (D > 0) corresponds to ψ = +π/2 (Bloch). The curvature DMI (Néel) enters as cosψ and **does not
  couple linearly** to the Bloch skyrmion (∂E/∂κ = 0 at κ = 0), as in Yershov 2022. D(κ_φ−κ_s) m_φ m_s averages to zero and
  only couples to the elliptical mode m = 2.
* Second order:
  * The helicity tilts: tan Δψ = −2AH/D, i.e. 9.2° in a cylinder with R_mid = 45 nm.
    The effective DMI is **D_c = √(D² + 4A²H²)**.
  * The effective anisotropy decreases: **K_c = K_eff − A(κ_s² + κ_φ²)/2**.
  * Diagonal ellipticity ∝ D(κ_φ − κ_s): aspect ratio 1.06 at R_mid = 45 nm and 1.14 at R_mid = 25 nm.
* Energy of a skyrmion relative to the uniform state (2D variational with ρ, w, ψ, ellipse and helicity modulation;
  fit residual 6 %):
  **ΔE ≈ c1(κ_s² + κ_φ²) + c2 κ_s κ_φ, with c1 = −73.4 and c2 = −73.2 aJ·nm²**, i.e.
  **ΔE ≈ −|c|(4H² − K_G) = −|c|(3H² + (κ_s−κ_φ)²/4)**, |c| ≈ 73 aJ·nm².
  The closed perturbative form, without ellipse, is c1 = −(A d/2)S − A²d|I_D|/(2D) = −60.8 and c2 = −A²d|I_D|/D = −86.6,
  with S = ∫sin²θ dA = 399.5 nm² and I_D = 2π∫(θ' + sinθcosθ/r) r dr = −134.8 nm.
  Comparison with Néel (Costilla 2612.27145): there E ∝ −H at first order. For Bloch the effect is second order and
  smaller by a factor ~2AH/D ≈ 0.16 at R = 50 nm.

## 4. Numerical results
**Flat.** The exact radial solver (L-BFGS with analytic gradient) gives ρ = 6.552 nm and E = 1.724 aJ = 19.6 A d.
The DW ansatz gives ρ = 6.57 nm and w = 5.17 nm, with E only +0.04 % above the exact one. The asymptotic formula
ρ ≈ ℓ_w/√(2(1−κ)) = 8.6 nm is only good as an order of magnitude.

**The model does not predict collapse by curvature.** Curvature reduces K and increases D_eff, so the skyrmion grows:

| R_mid (nm) | 300 | 100 | 50 | 40 | 30 | 25 | 20 | 15 | 12 |
|---|---|---|---|---|---|---|---|---|---|
| ρ (nm), effective radial | 6.56 | 6.64 | 6.89 | 7.09 | 7.55 | 8.04 | 9.03 | 11.8 | 17.4 |

Towards R_mid ≈ 9.8 nm (κ_eff = D_c/D_crit(K_c) → 1) confinement is lost: the skyrmion expands or elongates,
the opposite of a collapse. The continuous barrier to Belavin–Polyakov collapse (8πAd − E_min) rises from ≈ 116 kT
(flat) to 124 kT (R = 50) and 159 kT (R = 25). Figures: `E_rho.png` and `cylinder.png`.

**OOMMF profile parameters (from the OOMMF script SIMU_P1.py).** R(z) = R0 + amp [tanh(δz + a) − tanh(δz − a)],
with a = −1 and h0 = −0.6. `P` (`Amp` in the script) is the depth of the modulation in nm: amp = −P/(2 tanh a), so
R(0) = R0 − P. `Esp` is its axial length in nm: δ = (2/Esp)·acosh[(2 sinh 2a − h0 cosh 2a)/h0], i.e. the bracket equals
h0 at z = ±Esp/4 (39 % of the central deviation) and has decayed to 3.4 % at z = ±Esp/2, so Esp is the full length
of the modulation. For Esp = 400 nm the half width at half depth is 87 nm (a Gaussian with the same HWHM has
B = 104 nm ≈ Esp/3.85).

**OOMMF boundary (tanh profile).** At all points of the boundary, the model predicts at z = 0:

* bulge (P < 0 with the formula): ρ(0) = 6.77–7.01 nm and U(0) between −0.4 and +4.5 kT;
* neck: ρ(0) = 6.96–8.75 nm and U(0) between 0 and −32 kT.

These changes are ≪ the barrier of ~120 kT. **The observed boundary is not explained as a local instability of the
profile in a continuum thin-layer model.**

**Position potential U(z0) = ΔE(κ_s(z0), κ_φ(z0)).** The skyrmion seeks large values of 4H² − K_G (figure
`potential_tanh.png`). On the boundary, interpreted as a bulge, U''(0) changes sign:

* Esp ≤ 300: the centre is a minimum (κ_s κ_φ > 0 dominates);
* Esp ≥ 350: the centre is a maximum, so the skyrmion is expelled.

That is why U''(0) is not valid as a single criterion (CV 130 %).

**One-parameter criteria (fitted threshold) vs OOMMF points:**

| criterion | bulge reading | neck reading |
|---|---|---|
| maximum curvature force, F* = 127 fN | rms 2.3 nm | rms 4.7 nm |
| \|R'\|max = 0.142 (geometric) | rms 2.0 nm | rms 2.0 nm |
| κ_s,max R0 = 0.15 (geometric) | rms 3.9 nm | rms 3.9 nm |

Detail of the force criterion in the bulge reading:

* It fits Esp = 200–450 very well: model P_c = 4.1, 8.4, 11.4, 14.5, 17.7, 21.2 versus 4.5, 8.5, 11.5, 14.5,
  16.5, 19.5 in OOMMF.
* It deviates at Esp = 150 (1.4 vs 2.5) and at Esp = 500–550 (25.2 and 29.7 vs 21.5 and 24.5).
* The force is tiny: F*·ρ ≈ 0.8 zJ ≈ 0.2 kT.

That is why I read it as a **correlation**: the mechanism that destroys the skyrmion in OOMMF scales with the curvature
gradients or the slope. It is not a demonstrated dynamical consequence. See `boundary_tanh.png`.

## 5. Gaussian R = R0(1 + a e^{−x²}), x = z/B, b = B/R0 (closed form at O(a), R_m = R0 − d/2)
κ_s ≈ (2aR0/B²)(1 − 2x²)e^{−x²}, κ_φ ≈ 1/R_m − (aR0/R_m²)e^{−x²}. With c1 ≈ c2 ≡ −|c|:

* **U(x) ≈ (2aR0|c|/R_m) e^{−x²} [1/R_m² − (1 − 2x²)/B²]**
* **F(x) = −dU/ds ≈ (4aR0|c|/(R_m B)) x e^{−x²} [1/R_m² − (3 − 2x²)/B²]**. For B ≫ R_m, F_max ≈ 1.72 aR0|c|/(R_m³B)
  at x = 1/√2.
* U(0) = 0 at B = R_m, and **U''(0) = 0 at B_c = √3 R_m ≈ 78 nm** (b_c ≈ 1.56). It is the Bloch analogue of
  Costilla's B_c ≈ √6 R (Néel).
* Numerical (nonlinear in a), bulge (a > 0): centre minimum if b < b_c and maximum if b > b_c, with b_c = 1.75 (a = 0.05),
  1.9 (0.1), 2.5 (0.3) and 3.05 (0.5).
* Numerical, neck (a < 0): the centre is almost always a minimum. There is only a window with a maximum for |a| ≲ 0.1 and
  b ≈ 0.65–1.4.
* Paper case (R0 = B = 50, A = ±25):
  * bulge: well at z = 0 of −9.2 kT with barriers of +4.9 kT at z ≈ ±42 nm;
  * neck: well of −25 kT.
  * With B = 150 (b = 3), the bulge has a maximum of +4.5 kT at z = 0 and the neck a well of −34 kT.
* `figures/gauss_ab.png` shows the sign of U''(0) in (a, b) and the |F|max isoline calibrated with OOMMF. The latter
  is only an empirical extrapolation.

Differences with Costilla (Néel):

* In Néel the energy goes as −H, i.e. linear in curvature: bulge and neck are opposite and the force is ∝ ∇H.
* In Bloch it goes as −(4H² − K_G), quadratic: both are attractive at large B, and the inversion depends on κ_s κ_φ.
* The Bloch force is smaller by a factor ~AH/D ≈ 0.1.

## 6. Sign of P: an important ambiguity
* With the formula (a = −1): R(0) = R0 + 2 amp tanh a = R0 − P, so **P > 0 is a neck and P < 0 is a bulge**. The panel
  that collapses (left, P ∈ [−30, 0]) would then be the **bulge**.
* Fig. 3(b) (Esp = 400, uniform state) suggests the opposite. For P < 0:
  * Dem drops from 78 to 60 (−23 %), and at P > 0 it rises by +20 %; Dem ∝ volume;
  * Exch rises from 54 to 75 (+39 %), and at P > 0 only by +6 %.

  My thin-layer estimate for a tube of ~600 nm gives, in a neck with P = 30: ΔV ≈ −22 % and ΔE_ex ≈ +42 %.
  That points to **P < 0 = neck** in the simulation (for example, amp = +P/(2 tanh a) in the code).
* In addition, the absolute ratios of Fig. 3(b) are not compatible with a uniform m ∥ n with these parameters.
  Observed: Exch/Anis ≈ −1.7 and Dem/Anis ≈ −2.4. Expected: −0.02 and −0.036. And Anis becomes more negative with |P| in
  both signs. The units or the normalization of the energies, Ms (1.1e5 or 1.1e6?), and which state
  is "Uniform" must be checked.
* Expected physics: a smaller radius gives more curvature. In this model that **stabilizes** the skyrmion (enlarges it and
  attracts it). Neither reading produces collapse in the continuum model. Only the force criterion favours the
  bulge reading.

## 7. Limitations and open questions
1. Thickness: d = 10 nm is comparable to ρ and to R in the necks. A thick-layer model is needed: averaging
   1/r² over the thickness and variation of the curvature across the layer.
2. Discretization: on a Cartesian mesh, the slope |R'| ≈ 0.15 produces steps every Δ/|R'| ≈ 7–13 nm (Δ = 1–2
   nm), of the order of the skyrmion size. The best geometric criterion (|R'|max ≈ 0.14 at long Esp, κ_s R0 ≈ 0.15 at
   short Esp) is precisely of that type. Suggested test: repeat some boundary points with cell Δ/2 or with
   the analytic normal.
3. Protocol: the final OOMMF state must be checked. Did the skyrmion collapse, get displaced (the centre of a long
   bulge is a maximum), or leave through the end of the tube? How is it initialized (size and position relative to R(z))?
   Damping also matters: relax with α = 0.5 and not with low-α dynamics.
4. Gradient terms (ρ∂κ/κ): they are ~6 % for Esp = 150 (δ⁻¹ ≈ 27 nm). They were omitted.
5. Non-local and curvature magnetostatics: estimated at < 1 %, not computed explicitly.
