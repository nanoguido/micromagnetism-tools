# Project notes: skyrmions in curved nanotubes

Date: 2026-12-28

## Main plan
1. Stabilize a skyrmion in a modulated nanotube R(z) and study its stability vs curvature.
2. Magnetic pulse → resonance spectrum; identify which modes depend on curvature.
   - Pulse normal to the surface at the skyrmion position → breathing mode (n=0).
   - Tangential (axial) pulse → elliptical / gyrotropic modes (n=±1, ±2).
3. Effective analytic model: map to a flat geometry (s, ψ); curvature enters as a
   position-dependent effective anisotropy and DMI. Linearize LLG → eigenvalue problem;
   curvature as a perturbation δω_n ≈ ⟨ψ_n|V_curv|ψ_n⟩.
   - Thiele only gives the potential U(z) and the azimuthal drift (no restoring force in φ → no GHz peak);
     it does not capture the internal modes.
   - Prediction: κ1 ≠ κ2 makes the skyrmion elliptical → splits the n=±2 modes ∝ (κ1−κ2).
   - Caveat: for Bloch skyrmions (bulk D) the curvature effects are second order (Yershov 2022).
4. Simulation with the flat geometry and effective parameters to validate.
5. Write the paper.

Geometry: Gaussian profile of Costilla et al. (arXiv 2612.27145), R(z) = R0 + A exp(-(z/B)²),
rescaled (R0 = 50 nm, B = 50 nm, A = −25 / 0 / +25 nm). Geometry only: own bulk DMI
(SIMU_P1: Ms = 1.1e5, A = 8.78e-12, D = 1.2e-3, K = 2.1e5), not the interfacial DMI of the paper.

## Idea A: skyrmion-based mechanical sensor (application section)
- An axial tension F deforms the tube. The geometric change is negligible
  (ε ~ 1e-3 → ΔR ≈ νεR ≈ 0.015 nm, δκ/κ ~ 3e-4 → δω ~ 100 kHz << linewidth ~100 MHz).
- The dominant effect is magnetoelastic: B·ε ~ 1e4 J/m³ ≈ 5% of K → δω ~ 100–500 MHz, measurable.
- Curvature contributes:
  1. Stress concentration at the neck: σ(z) ≈ F / (2π R(z) d), amplification ∝ R0/Rmin,
     exactly where the curvature traps the skyrmion.
  2. Operating near the potential inversion (B_c ≈ √6 R, Costilla Eq. A1): k = U'' → 0,
     susceptibility ∝ 1/k diverges → large response to small perturbations.
  3. The sensor sensitivity is ∂ω_n/∂κ = the result of step 3 (figure of merit for free).
- Implementation in mumax3: ext_magnetoelastic.go already has B1, B2 and exx…eyz as excitations
  (loadable per cell with exx.Add(LoadFile(...), 1), no region limit). mumax3 does not solve
  the elasticity: compute ε externally (analytic membrane, tools/strain.py; or FEM with scikit-fem/FEniCSx).
- Separating effects numerically: the analytic normal (ext_NormalFromProfile) resolves sub-cell
  profile changes with a fixed mask; the magnetoelastic part enters via a strain OVF.

## Idea B (extra, another paper): curvature-only skyrmion in permalloy
- No intrinsic DMI; the effective curvature DMI comes from the 3D exchange of mumax3 (no new code).
- Challenge: without perpendicular anisotropy magnetostatics dominates → vortices / magnetostatic
  quasi-skyrmions (Berganza 2022) rather than chiral skyrmions. Reference: Yang 2021 (no DMI, with PMA).

## Technical to-do
- Curvilinear interfacial DMI implemented on the curvilinear-dmi branch (not compiled or tested);
  useful to compare Bloch vs Néel (Néel has first-order curvature effects).
