# Notas del proyecto: skyrmions en nanotubos curvos

Fecha: 2026-12-28

## Plan principal
1. Estabilizar un skyrmion en un nanotubo modulado R(z) y estudiar su estabilidad vs curvatura.
2. Pulso magnético → espectro de resonancia; identificar qué modos dependen de la curvatura.
   - Pulso normal a la superficie en la posición del skyrmion → modo de respiración (n=0).
   - Pulso tangente (axial) → modos elípticos / de giro (n=±1, ±2).
3. Modelo analítico efectivo: transformar a geometría plana (s, ψ); la curvatura entra como
   anisotropía y DMI efectivas dependientes de la posición. Linealizar LLG → problema de autovalores;
   curvatura como perturbación δω_n ≈ ⟨ψ_n|V_curv|ψ_n⟩.
   - Thiele solo da el potencial U(z) y la deriva azimutal (sin restitución en φ → no hay pico GHz);
     no captura los modos internos.
   - Predicción: κ1 ≠ κ2 elipsifica el skyrmion → desdobla los modos n=±2 ∝ (κ1−κ2).
   - Ojo: con skyrmions de Bloch (Dbulk) los efectos de curvatura son de 2º orden (Yershov 2022).
4. Simulación con la geometría plana y parámetros efectivos para validar.
5. Escribir el paper.

Geometría: perfil gaussiano de Costilla et al. (arXiv 2612.27145), R(z) = R0 + A exp(-(z/B)²),
escalado (R0 = 50 nm, B = 50 nm, A = −25 / 0 / +25 nm). Solo la geometría: DMI de volumen propia
(SIMU_P1: Ms = 1.1e5, A = 8.78e-12, D = 1.2e-3, K = 2.1e5), no la DMI interfacial del paper.

## Idea A: sensor mecánico basado en el skyrmion (sección de aplicación)
- Una tensión axial F deforma el tubo. El cambio geométrico es despreciable
  (ε ~ 1e-3 → ΔR ≈ νεR ≈ 0.015 nm, δκ/κ ~ 3e-4 → δω ~ 100 kHz << ancho de línea ~100 MHz).
- Lo dominante es el efecto magnetoelástico: B·ε ~ 1e4 J/m³ ≈ 5% de K → δω ~ 100–500 MHz, medible.
- La curvatura aporta:
  1. Concentración de esfuerzos en el cuello: σ(z) ≈ F / (2π R(z) d), amplificación ∝ R0/Rmin,
     justo donde la curvatura atrapa al skyrmion.
  2. Operar cerca de la inversión del potencial (B_c ≈ √6 R, Costilla Eq. A1): k = U'' → 0,
     susceptibilidad ∝ 1/k diverge → respuesta grande a perturbaciones pequeñas.
  3. La sensibilidad del sensor es ∂ω_n/∂κ = el resultado del paso 3 (figura de mérito gratis).
- Implementación en mumax3: ext_magnetoelastic.go ya tiene B1, B2 y exx…eyz como excitaciones
  (cargables por celda con exx.Add(LoadFile(...), 1), sin límite de regiones). mumax3 no resuelve
  la elasticidad: calcular ε afuera (membrana analítica, tools/strain.py; o FEM con scikit-fem/FEniCSx).
- Separar efectos numéricamente: la normal analítica (ext_NormalFromProfile) resuelve cambios
  sub-celda del perfil con la máscara fija; la parte magnetoelástica entra vía OVF de deformación.

## Idea B (extra, otro paper): skyrmion inducido solo por curvatura en permalloy
- Sin DMI intrínseca; la DMI efectiva de curvatura sale del intercambio 3D de mumax3 (sin código nuevo).
- Desafío: sin anisotropía perpendicular domina la magnetostática → vórtices / quasi-skyrmions
  magnetostáticos (Berganza 2022) más que skyrmions quirales. Referencia: Yang 2021 (sin DMI, con PMA).

## Pendiente técnico
- DMI interfacial curvilínea implementada en la rama curvilinear-dmi (sin compilar ni probar);
  útil para comparar Bloch vs Néel (Néel tiene efectos de curvatura de 1er orden).
