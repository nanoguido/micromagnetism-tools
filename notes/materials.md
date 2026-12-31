# Real materials for isolated skyrmions in modulated nanotubes R(z) — literature review

Date: 2026-12-28. Values marked ✔ were verified by me in the source text (PDF or HTML). Those marked ⚠ come from snippets or secondary sources, or are my own estimates.
Notation: K_d = μ0Ms²/2, K_eff = Ku − K_d, ℓ_w = √(A/K_eff), ℓ_ex = √(2A/μ0Ms²), d = D/√(A K_eff), κ = πd/4.
With κ < 1 there are metastable isolated skyrmions at zero field on a uniform background. With κ > 1 the ground state is a spiral/labyrinth.

## 0. Short conclusion

* **Main material: Pt/Co/AlOx (Néel, interfacial DMI).** This is the Costilla et al. (arXiv 2612.27145) set, which comes from Korniienko et al.: Ms = 1.1e6 A/m, A = 1.6e-11 J/m, K_eff = 5.8e5 J/m³ (no demag), D = 2.8e-3 J/m². It gives κ ≈ 0.72, so there is a metastable isolated skyrmion at zero field, with r_sk ≈ 7.5 nm ≪ R = 100 nm. The normal easy axis is physical because the anisotropy is interfacial. The curvature effect is **first order**.
  **Requirement:** it needs interfacial DMI with respect to the per-cell normal, which is only in the untested branch of the fork. It must be validated first.
* **Alternative: [Pt/Co/Ta]ₙ or Sampaio-type Co/Pt.** Closer to experiments on curved templates: Pt/Co/Ta has been deposited on spheres (Koraltan et al.) and Co/Pd has been rolled into tubes with radial axis. With the effective multilayer parameters, κ is low (≈0.3). In that case the skyrmion needs a field, and in a tube a uniform field is **not** normal to the surface, which is a serious drawback.
* **Discarded:**
  * **CoPt L1₀:** it is centrosymmetric (P4/mmm), so it has no bulk DMI. It is also very hard (K ≈ 4.9 MJ/m³) and its easy axis is crystalline, it does not follow the normal.
  * **FeGe:** bulk DMI (Bloch), K = 0 and curvature effects only of second order. Useful only as a native control of the fork.
  * **Symmetric Pt/Co/Pt:** D ≈ 0.2 ± 0.2 mJ/m².

## 1. Costilla et al., arXiv 2612.27145 (local PDF) ✔ — reference set

| Quantity | Value (exact quote) |
|---|---|
| Material | "Pt/Co/AlOx layer stack [69]". Ref. [69] is Kravchuk et al., PRL 120, 067201 (2018) |
| Ms | 1.1×10⁶ A/m |
| A | 1.6×10⁻¹¹ J/m |
| K | 5.8×10⁵ J/m³. It is **effective**: "K = K_a − K_d", with K_d = μ0Ms²/2 |
| D | 2.8 mJ/m², interfacial, E_DM = D[m_n(∇·m) − (m·∇)m_n] with respect to the local normal n |
| Demag | **Not included explicitly**. They use "in the thin-shell limit, the magnetostatic interaction can be approximated as an easy-surface shape anisotropy with constant K_d = μ0Ms²/2" |
| α, β, P | α = 0.02, β = 0.5, P = 0.5 (Zhang–Li STT dynamics) |
| Thickness ℓ | 1.5 nm |
| Radius R | 100 nm |
| Gaussian | z(x) = R + A e^{−(x/B)²}: CN A = −50 nm, UN A = 0, BN A = 100 nm. B = R and B = 8R. B_c^bn ≈ 544.3 nm (A = R). In the limit \|A\| ≪ R, B_c ≈ √6 R |
| Mesh / solver | SpinFEMx (FEniCSx), tetrahedra of ≈ 1.5 nm, Gmsh. 4.6×10⁶ elements (BN) and 3.1×10⁶ (CN). They state "smaller than the exchange length l_ex = √(A/K) ≈ 5.2 nm" |
| Skyrmion | Nucleated with a disc of radius 15 nm with m = −n at z > 0, relaxed 50 ns without precession. **r_sk ≈ 7.5 nm**, centred at X1 = −300 nm |
| What they report | ΔE(X1) and the force F1 = Ξ[...] with Ξ = 8πℓ(AC1 − DC2); the attractive/repulsive inversion at B_c; the spontaneous azimuthal rotation ω = −Λ_G g22^{-1/2} F1 (max. ≈ 8.2×10⁷ rad/s, f ≈ 13.1 MHz in BN with B = R; 6.1 MHz in CN); transport with U1 = 2.1 m/s and 0.63 m/s (pinning in BN); the critical current U_c (≈ 1.0 m/s at A = 100 nm; ≈ 0.10 m/s at A = −50 nm) |

**Minor inconsistency:**
* Korniienko et al. (same group and same material) give Ku = 1.3e6 J/m³, μ0Ms = 1.38 T and "K_eff = 5.1×10⁵ J/m³".
* With Ms = 1.1e6 A/m one gets K_d = 7.60e5 J/m³ and hence K_eff = 5.40e5 J/m³.
* Costilla's 5.8e5 implies K_a ≈ 1.34e6 J/m³.

The three versions give κ between 0.72 and 0.77, so the difference is physically irrelevant. **To reproduce Costilla, use 5.8e5.**

### 1.1 Feasibility on a Cartesian mesh (mumax3) — key analysis

**1. A 1.5 nm shell on a cubic grid is not viable as is.**
* For a staircased curved shell to stay connected through 6 neighbours (the mumax3 exchange stencil), the thickness must be at least √2·Δ. In practice 3 cells across the thickness are advisable.
* With ℓ = 1.5 nm that requires Δ ≈ 0.5 nm.
* A tube with R = 100 nm and L ≈ 1 µm would need a box of ≈ 420×420×2000 ≈ 3.5×10⁸ cells. Not feasible in memory.
* The exchange stiffness would be 2A/(MsΔ²) ≈ 116 T, giving ~fs time steps.
* With Δ = ℓ = 1.5 nm the shell has gaps along the diagonal directions: connectivity breaks and spurious pinning appears.

**2. Thickening the shell numerically is defensible, but only within the Costilla model.**
* In the Costilla model the energy is H = ℓ∫(E_ex + E_DM + E_an) d²r. All densities are local, there is no demag, and ℓ is just a global prefactor.
* G, D and F (Thiele) scale with ℓ, and u does not depend on ℓ. Therefore the equilibrium textures, r_sk, ω, the velocities and U_c are **independent of ℓ**, as long as m is uniform across the thickness and ℓ ≪ R.
* Conclusion: one can simulate with t' = 3–5 nm (Δ ≈ 1–1.5 nm), **keeping the volume densities unchanged** (A, D and K_eff).
  * With t' = 4 nm and R = 100 nm, the curvature error across the thickness is t'/R ≈ 4 %.
  * Moreover t' < ℓ_w ≈ 5.3 nm, so m is uniform across the thickness.
* There is **no** need to rescale D ∝ 1/t or K_s ∝ 1/t in this case. That rescaling is for going from physical interface constants (D_s, K_s) to volume densities of a real thicker film.
  * If done physically, a 4 nm Co would have D = D_s/t ≈ 1 mJ/m², and K_s/t − K_d < 0, i.e. it would lose the PMA.
  * The thick shell is a **numerical artifice equivalent to the 2D model**, not a real 4 nm material. This must be stated as such in the paper.

**3. Removing the demag and using K_eff is consistent, and mandatory if the shell is thickened.**
* The local approximation K_d = μ0Ms²/2 is valid for ℓ ≪ lateral scale of the texture (r_sk/ℓ ≈ 5) and ℓ ≪ R.
* What is lost:
  * non-local volume charges of the Néel wall, which slightly reduce the effective D;
  * tube-scale dipolar fields, which are small in the radial state of a closed tube.
* If demag were enabled with t' = 4 nm, the demag field would correspond to a film 2.7 times thicker than the real one. That is incorrect, and in addition staircasing introduces surface-charge artifacts.
* **Consistent pair: thick shell + `EnableDemag = false` + `Ku1 = K_eff`** (not Ku).
* If real demag is wanted at some point, one must go back to t = 1.5 nm with Δ ≈ 0.5 nm or use FEM. Not viable on this cluster for R = 100 nm.

**4. Cost with the proposed recipe**
* Δ = 1 nm (≤ ℓ_w/3 ≈ 1.75 nm; ℓ_ex = 4.6 nm), t' = 4 nm, R = 100 nm, L = 1 µm.
* Box ≈ 210×210×1000 ≈ 4.4×10⁷ cells, of which only ~6 % are magnetic.
* Stiffness: 2A/(MsΔ²) ≈ 29 T. Comfortable for the integrator.
* Heavy but feasible on a 40–80 GB GPU. One can go down to R = 50 nm (r_sk/R ≈ 0.15, still perturbative) to have 4× fewer cells.
* Alternative: Δ = 1.5 nm with t' = 4.5 nm (3 cells), ≈ 1.3×10⁷ cells. At the ℓ_w/3 limit the convergence of r_sk must be tested.

**5. DMI**
* Costilla uses interfacial Néel with respect to n, and that requires the fork's **untested branch**.
* With bulk DMI (natively supported) one would get Bloch. For Bloch the energy correction linear in curvature vanishes (Korniienko et al., App. B: "for a Bloch skyrmion (φ = ±π/2) the energy (B22) does not have the contribution linear in curvature"). Yershov–Kákay–Kravchuk: the force on Néel is "linear in the gradient of the mean curvature" and on Bloch it is "proportional to the product of the mean curvature and its gradient".
* Therefore, **Costilla's effects practically disappear with Dbulk**. It is not a substitute.
* Minimal validations of the branch:
  * (i) flat film with n = ẑ against standard `Dind` (same r_sk);
  * (ii) uniform tube (A = 0) with r_sk ≪ R, which must give the flat r_sk and an energy independent of X1;
  * (iii) BN with B = R: minimum at X1 = 0 and Costilla's ω (≈ 8×10⁷ rad/s at α = 0).

## 2. Comparison table

| Material | Ms (A/m) | A (J/m) | Ku / K_eff (J/m³) | D (J/m²), type | α | t | ℓ_w / ℓ_ex (nm) | κ | Physical normal axis on a curve? | Curvature | Comment |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **Pt/Co/AlOx** (Costilla ✔; Korniienko ✔) | 1.1e6 (μ0Ms = 1.38 T) | 1.6e-11 | Ku 1.3e6; K_eff 5.8e5 (C) / 5.1e5 (K) | 2.8e-3 interfacial | 0.02 dyn.; 0.5 relax (K) | 1.5 nm (C), 1 nm (K) | 5.3 / 4.6 | 0.72–0.77 | Yes (interfacial PMA) | 1st order (Néel) | **Recommended**. Isolated sk at H = 0, r ≈ 7.5 nm |
| Co/Pt "Sampaio 2013" (via Zhou & Ezawa ⚠ secondary) | 5.8e5 | 1.5e-11 | Ku 0.7e6 (Zhou-Ezawa) or 0.8e6 (others); K_eff 0.49–0.59e6 | 3e-3 interfacial | 0.3 | ? (not verified) | 5.1–5.5 / 8.4 | 0.79–0.87 | Yes | 1st order | Classic benchmark. Original Nat. Nano not accessible (503) |
| [Ir/Co/Pt]₁₀ (Moreau-Luchaire ✔) | 956e3 (sim); 0.96 ± 0.10 MA/m (measured) | 10e-12 (assumed; range 5–15) | K = 717e3 (sim, with demag); measured K_eff 0.17 ± 0.04 MJ/m³ | 1.9 ± 0.2e-3 interfacial (additive); supplement 1.4–1.8 | — | Co 0.6 nm ×10 (Ir1/Co0.6/Pt1) | 7.7–8.4 / 4.2 | **1.15–1.25** | Yes | 1st order | κ > 1: labyrinth at H ≈ 0. Sk 30–80 nm with 73→12 mT. Bad for a tube (field not normal) |
| [Pt/Co/Ta]₁₅ (Woo ✔ partial) | 6×10⁵ (normalized to Co vol.) | ≈1.2e-11 ⚠ (inferred from 4√(AK) ≈ 5.3 mJ/m²) | μ0Hk = 0.5 T → K_eff ≈ 1.5e5 ⚠ | 1.3 ± 0.2e-3 interfacial | — | 15 repetitions; Co ≈ 0.9 nm ⚠ (review snippet) | 8.8 / 7.2 | ≈0.77 ⚠ | Yes | 1st order | Experimentally: labyrinths at remanence (multilayer demag) |
| [Pt/Co/Ta]₁₂ effective medium (Koraltan, arXiv 2511.22557 ✔) | f·1300 kA/m, f = 2/7 → 371 kA/m | f·15 pJ/m → 4.3e-12 | Ku = f Ms μ0Hk/2 + μ0(fMs)²/2, μ0Hk ≈ 430 mT → Ku ≈ 1.67e5, K_eff ≈ 8.0e4 | f·0.75 mJ/m² → 2.1e-4 interfacial | not reported | t = 84 nm total | 7.3 / 7.0 | **0.29** | Yes ("oriented along the local surface normal") | 1st order + magnetostatics | They use 120 mT. They warn that the effective medium "might not be perfectly suitable for increasing curvature" |
| Rolled-up [Co(0.4)/Pd(0.7)]₅ (Puwenberg ✔) | 500 kA/m (typical, ref. 49) | not given | Ku = 200 kJ/m³ (typical) → K_eff ≈ 4.3e4 | ≈0 (symmetric multilayer; Bloch walls) | — | 5×(0.4 + 0.7) + 2 nm Pd, with Ti 20 nm | ~15 / ~8 ⚠ (A assumed 1e-11) | ≈0 | **Yes, demonstrated**: "anisotropy with radial easy axis upon rolling-up" | — | µm tubes. Strong polycrystalline pinning. Without DMI there is no Néel |
| FeGe (Beg ✔) | 384 kA/m | 8.78 pJ/m | K = 0 ("isotropic") | 1.58 mJ/m² **bulk** (L_D = 70 nm) | — | 10 nm (discs) | — / 9.7 | n/a (K_eff < 0 with shape) | **No** (no PMA; the crystal axis does not follow the normal) | 2nd order (Bloch) | Only a control with native bulk DMI |
| CoPt L1₀ | — | — | K = 4.9×10⁷ erg/cm³ = 4.9 MJ/m³ ✔ (Belashchenko & Antropov) | 0 in bulk (P4/mmm centrosymmetric ✔). Composition-gradient films: 0.15 mJ/m² ✔ | — | — | ~1.5 ⚠ | ≈0 | **No** (crystalline c axis) | — | Discarded. Wall ~5–10 nm ✔ |
| Pt/GdCo/TaOx (Caretta 2018) | ~compensated | — | amorphous PMA | interfacial, "sizeable" | low | — | — | — | Yes (interfacial/amorphous PMA) | 1st order | Sk ~10 nm near T_M; Puwenberg suggests it for tubes. **Parameters not extracted** (503/timeout pages) |
| Ta/CoFeB/TaOx | ~1.0e6 ⚠ | 3 µerg/cm = 3e-12 ⚠ | — | ≈0.05 erg/cm² = 0.5 mJ/m² ⚠ | 0.02 ⚠ | ~1.1 nm ⚠ | — | ~0.5 ⚠ | Yes | 1st order | Low D → large bubbles. Values from snippets only |

The ℓ_w, ℓ_ex and κ in the table were computed by me from the cited parameters. The exchange stiffness 2A/(MsΔ²) at Δ = 1 nm is: Pt/Co/AlOx 29 T, Ir/Co/Pt 21 T, Co/Pt Sampaio 52 T, FeGe 46 T. All PMA candidates require Δ ≲ 1.5–2.5 nm.

## 3. Physical criteria

* **Easy axis along the curved normal:** only physical if the anisotropy is interfacial (films and multilayers deposited on curved templates or rolled up). Demonstrated for rolled-up Co/Pd (Puwenberg; the original reference is Streubel et al. Nat. Commun. 6, ref. [13] of Puwenberg) and for Pt/Co/Ta on spheres (Koraltan). It does not apply to bulk crystals (FeGe, CoPt L1₀).
* **Interfacial Néel DMI:** requires an asymmetric stack (Pt/Co/AlOx, Ir/Co/Pt, Pt/Co/Ta). Symmetric Pt/Co/Pt gives 0.2 ± 0.2 mJ/m² (Moreau-Luchaire).
* **Size versus R:** r_sk(Pt/Co/AlOx) ≈ 7.5 nm, so r_sk/R ≈ 0.075 with R = 100 nm and ≈ 0.3 with R = 25 nm. With R = 25 nm Costilla's linear-in-curvature theory stops being quantitative, and Bichs–Yershov–Kravchuk (arXiv 2412.10218, not opened here) report Néel collapse for large curvatures. I recommend R ≥ 50 nm.
* **Field:** in a tube, a uniform external field has a normal component that changes sign around the circumference. Materials with κ < 1 (metastable at H = 0) are needed. This favours Pt/Co/AlOx and single-layer Co/Pt over Ir/Co/Pt and the Pt/Co/Ta effective medium.
* **Tube fabrication:**
  * Rolled-up tubes have only been demonstrated with µm diameters (Co/Pd, 20×20 µm squares, strained 20 nm Ti layer).
  * For R ≈ 100 nm one would need to deposit on nanowires or core–shell templates. I found no experimental demonstration with Pt/Co/AlOx in tubes of R ~100 nm, so this remains open.
  * Pt/Co/Ta has been sputtered on 919 nm spheres (Koraltan).
  * Puwenberg warns about strong pinning in polycrystalline Co/Pd and Co/Pt and suggests amorphous GdCo.

## 4. Parameter recommendation for mumax3 (nanoguido fork)

**Main: Pt/Co/AlOx (Costilla), reproduction of the 2D model**
```
Msat  = 1.1e6        // A/m
Aex   = 1.6e-11      // J/m
Ku1   = 5.8e5        // J/m^3  = K_eff (includes -μ0Ms²/2); anisU = local normal per cell
Dind  = 2.8e-3       // J/m^2  interfacial with respect to the per-cell normal (untested branch)
alpha = 0.02         // dynamics; to relax use Relax()/Minimize() or alpha = 0.5 (Korniienko)
EnableDemag = false  // consistent with K_eff (thin-shell approximation)
// STT (optional): Pol = 0.5, xi(β) = 0.5
// Numerical shell t' = 3–4.5 nm with Δ = 1–1.5 nm (≥ 3 cells across the thickness), R = 100 nm (or 50 nm)
// Keep the volume densities; do NOT rescale D or K with t' (see §1.1)
```
Expected result: r_sk ≈ 7.5 nm (flat r_sk; check convergence in Δ). In BN with A = B = R = 100 nm, energy minimum at X1 = 0.

**Alternative A (literature benchmark, Co/Pt "Sampaio"):** Msat = 5.8e5, Aex = 1.5e-11, Ku1 = 0.8e6 with local demag, i.e. K_eff = Ku1 − μ0Ms²/2 = 5.9e5 if demag = false, Dind = 3e-3, alpha = 0.3. κ ≈ 0.79. Note: the value of Ku (0.7 versus 0.8 MJ/m³) and the thickness are not verified against the original.

**Alternative B (more experimentally realistic, multilayer on a curved template):** [Pt/Co/Ta]ₙ in effective medium with f = t_Co/t_rep, and Ms, A, D ×f (Koraltan). Requires demag and a field of ~100 mT, and κ ≈ 0.3. For tubes it only makes sense with a real thick shell (t ~ 10–80 nm) and demag enabled. It is a different regime, dominated by magnetostatics.

## 5. Uncertainties

* I could not open: Sampaio (Nat. Nano, HTTP 503), Zarpellon (RSC, 403), PMC12142663 (captcha), Caretta (503/timeout), nor Beg in Sci. Rep. (503; I used the arXiv 1312.7665 version, which matches).
* The D = 2.8 mJ/m² of Pt/Co/AlOx is a modelling value (Korniienko/Costilla). In Pt/Co/AlOx experiments the reported values vary with the method and the oxidation. Moreau-Luchaire only says that their 1.9 mJ/m² is "comparable" to that of Pt|Co|AlOx.
* In Ir/Co/Pt, D depends on the assumed A: 1.9 (A = 10 pJ/m, text), 1.4–1.8 (supplement and other methods).
* In Woo, A and K_eff were inferred by me, with Ms normalized to the nominal Co volume.

## Sources (open)
- Costilla et al., arXiv 2612.27145 (local PDF `Referencias/2612.27145v1.pdf`)
- [Korniienko, Kákay, Sheka, Kravchuk, arXiv 2004.04549](https://arxiv.org/pdf/2004.04549) — Pt/Co/AlOx parameters and absence of a linear term for Bloch
- [Yershov, Kákay, Kravchuk, arXiv 2111.07349](https://ar5iv.arxiv.org/html/2111.07349) — Néel linear in ∇H; Bloch ∝ H∇H (journal not verified)
- [Kravchuk et al., arXiv 1706.05653 (PRL 120, 067201)](https://ar5iv.labs.arxiv.org/html/1706.05653) — d = D/√(AK) as the only parameter
- [Koraltan et al., arXiv 2511.22557](https://arxiv.org/html/2511.22557) — [Pt/Co/Ta]₁₂ in effective medium, anisotropy and DMI along the local normal
- [Moreau-Luchaire et al., arXiv 1607.02958](https://arxiv.org/pdf/1607.02958) — Ir/Co/Pt
- [Woo et al., arXiv 1502.07376](https://arxiv.org/pdf/1502.07376) — Pt/Co/Ta
- [Zhou & Ezawa, arXiv 1404.3350](https://arxiv.org/pdf/1404.3350) — parameters attributed to Sampaio [11]
- [arXiv 1604.01310](https://arxiv.org/pdf/1604.01310) — typical Co/Pt: Ku = 0.8 MJ/m³, K_eff = 0.6 MJ/m³, D = 3.5 mJ/m²
- [Puwenberg et al., PRB 99, 094438](https://link.aps.org/accepted/10.1103/PhysRevB.99.094438) — rolled-up Co/Pd tubes with radial axis
- [Beg et al., arXiv 1312.7665 (Sci. Rep. 5, 17137)](https://ar5iv.labs.arxiv.org/html/1312.7665) — FeGe
- [Materials Project CoPt (OSTI 1313278)](https://www.osti.gov/biblio/1313278) — CoPt P4/mmm
- [Belashchenko & Antropov, arXiv cond-mat/0110526](https://arxiv.org/pdf/cond-mat/0110526) — K(CoPt) = 4.9×10⁷ erg/cm³, 5–10 nm wall
- [arXiv 2203.05220](https://arxiv.org/abs/2203.05220) — DMI of 0.15 mJ/m² in CoPt/FePt films from composition gradient alone

## 6. Néel/Bloch pair at zero field (2026-12-29)

| | Néel: Pt/Co/MgO (Boulle 2016, arXiv:1601.02278) | Bloch: FeGe (Beg 2015) |
|---|---|---|
| Ms | 1.4e6 A/m | 3.84e5 A/m |
| A | 27.5 pJ/m | 8.78 pJ/m |
| D | 2.05 mJ/m², interfacial | 1.58 mJ/m², bulk |
| K | Ku 1.45e6 (K_eff 2.18e5, if Ku is pure uniaxial: verify) | 0 (shape only, μ0Ms²/2 = 9.3e4, easy plane) |
| real t | 1.06 nm | free (10–20 nm in Beg's discs) |
| Scales | ℓ_w 11.2 nm, ℓ_ex 4.7 nm, κ ≈ 0.66 | L_D = 4πA/D ≈ 70 nm, ℓ_ex 9.7 nm |
| flat r_sk (local ansatz) | ≈ 9 nm | ~15–20 nm (diameter ~L_D/2, estimate) |
| Stabilization at H = 0 | metastable by anisotropy + DMI (κ < 1) | confinement + curvature + dipolar (to be tested in a tube) |
The scales and r_sk are my own calculation.
