# Material real para skyrmiones aislados en nanotubos modulados R(z) — revisión bibliográfica

Fecha: 2026-12-28. Los valores marcados ✔ los verifiqué en el texto de la fuente (PDF o HTML). Los marcados ⚠ salen de snippets o fuentes secundarias, o son estimaciones mías.
Notación: K_d = μ0Ms²/2, K_eff = Ku − K_d, ℓ_w = √(A/K_eff), ℓ_ex = √(2A/μ0Ms²), d = D/√(A K_eff), κ = πd/4.
Con κ < 1 hay skyrmiones aislados metaestables a campo cero sobre fondo uniforme. Con κ > 1 el estado fundamental es espiral/laberinto.

## 0. Conclusión corta

* **Material principal: Pt/Co/AlOx (Néel, DMI interfacial).** Es el set de Costilla et al. (arXiv 2612.27145), que sale de Korniienko et al.: Ms = 1.1e6 A/m, A = 1.6e-11 J/m, K_eff = 5.8e5 J/m³ (sin demag), D = 2.8e-3 J/m². Da κ ≈ 0.72, así que hay skyrmión aislado metaestable a campo cero, con r_sk ≈ 7.5 nm ≪ R = 100 nm. El eje fácil normal es físico porque la anisotropía es interfacial. El efecto de curvatura es de **primer orden**.
  **Requisito:** necesita DMI interfacial respecto a la normal por celda, que solo está en la rama no testeada del fork. Hay que validarla antes.
* **Alternativa: [Pt/Co/Ta]ₙ o Co/Pt tipo Sampaio.** Es más cercana a experimentos sobre plantillas curvas: Pt/Co/Ta se ha depositado sobre esferas (Koraltan et al.) y Co/Pd se ha enrollado en tubos con eje radial. Con los parámetros efectivos de multicapa, κ es bajo (≈0.3). En ese caso el skyrmión necesita campo, y en un tubo un campo uniforme **no** es normal a la superficie, lo que es una desventaja seria.
* **Descartados:**
  * **CoPt L1₀:** es centrosimétrico (P4/mmm), así que no tiene DMI de volumen. Además es durísimo (K ≈ 4.9 MJ/m³) y su eje fácil es cristalino, no sigue la normal.
  * **FeGe:** DMI de volumen (Bloch), K = 0 y efectos de curvatura solo de segundo orden. Es útil solo como control nativo del fork.
  * **Pt/Co/Pt simétrico:** D ≈ 0.2 ± 0.2 mJ/m².

## 1. Costilla et al., arXiv 2612.27145 (PDF local) ✔ — set de referencia

| Cantidad | Valor (cita exacta) |
|---|---|
| Material | "Pt/Co/AlOx layer stack [69]". La ref. [69] es Kravchuk et al., PRL 120, 067201 (2018) |
| Ms | 1.1×10⁶ A/m |
| A | 1.6×10⁻¹¹ J/m |
| K | 5.8×10⁵ J/m³. Es **efectiva**: "K = K_a − K_d", con K_d = μ0Ms²/2 |
| D | 2.8 mJ/m², interfacial, E_DM = D[m_n(∇·m) − (m·∇)m_n] respecto a la normal local n |
| Demag | **No se incluye explícitamente**. Usan "in the thin-shell limit, the magnetostatic interaction can be approximated as an easy-surface shape anisotropy with constant K_d = μ0Ms²/2" |
| α, β, P | α = 0.02, β = 0.5, P = 0.5 (dinámica STT Zhang–Li) |
| Espesor ℓ | 1.5 nm |
| Radio R | 100 nm |
| Gaussiana | z(x) = R + A e^{−(x/B)²}: CN A = −50 nm, UN A = 0, BN A = 100 nm. B = R y B = 8R. B_c^bn ≈ 544.3 nm (A = R). En el límite \|A\| ≪ R, B_c ≈ √6 R |
| Malla / solver | SpinFEMx (FEniCSx), tetraedros de ≈ 1.5 nm, Gmsh. 4.6×10⁶ elementos (BN) y 3.1×10⁶ (CN). Dicen "smaller than the exchange length l_ex = √(A/K) ≈ 5.2 nm" |
| Skyrmión | Nucleado con un disco de radio 15 nm con m = −n en z > 0, relajado 50 ns sin precesión. **r_sk ≈ 7.5 nm**, centrado en X1 = −300 nm |
| Qué reportan | ΔE(X1) y la fuerza F1 = Ξ[...] con Ξ = 8πℓ(AC1 − DC2); la inversión atractivo/repulsivo en B_c; la rotación azimutal espontánea ω = −Λ_G g22^{-1/2} F1 (máx. ≈ 8.2×10⁷ rad/s, f ≈ 13.1 MHz en BN con B = R; 6.1 MHz en CN); el transporte con U1 = 2.1 m/s y 0.63 m/s (pinning en BN); la corriente crítica U_c (≈ 1.0 m/s en A = 100 nm; ≈ 0.10 m/s en A = −50 nm) |

**Inconsistencia menor:**
* Korniienko et al. (mismo grupo y mismo material) dan Ku = 1.3e6 J/m³, μ0Ms = 1.38 T y "K_eff = 5.1×10⁵ J/m³".
* Con Ms = 1.1e6 A/m se obtiene K_d = 7.60e5 J/m³ y, de ahí, K_eff = 5.40e5 J/m³.
* El 5.8e5 de Costilla implica K_a ≈ 1.34e6 J/m³.

Las tres versiones dan κ entre 0.72 y 0.77, así que la diferencia es físicamente irrelevante. **Para reproducir Costilla, usar 5.8e5.**

### 1.1 Viabilidad en malla cartesiana (mumax3) — análisis clave

**1. Una cáscara de 1.5 nm en una grilla cúbica no es viable tal cual.**
* Para que una cáscara curva con escalonado (staircasing) siga conectada por vecinos a 6 (el stencil de intercambio de mumax3), el espesor tiene que ser al menos √2·Δ. En la práctica conviene 3 celdas a través del espesor.
* Con ℓ = 1.5 nm eso exige Δ ≈ 0.5 nm.
* Un tubo de R = 100 nm y L ≈ 1 µm necesitaría una caja de ≈ 420×420×2000 ≈ 3.5×10⁸ celdas. Es inviable en memoria.
* La rigidez de intercambio sería 2A/(MsΔ²) ≈ 116 T, lo que da pasos de tiempo de ~fs.
* Con Δ = ℓ = 1.5 nm la cáscara queda con huecos en las direcciones diagonales: se rompe la conectividad y aparece pinning espurio.

**2. Engrosar la cáscara numéricamente es defendible, pero solo dentro del modelo de Costilla.**
* En el modelo de Costilla, la energía es H = ℓ∫(E_ex + E_DM + E_an) d²r. Todas las densidades son locales, no hay demag, y ℓ es solo un prefactor global.
* G, D y F (Thiele) escalan con ℓ, y u no depende de ℓ. Por lo tanto, las texturas de equilibrio, r_sk, ω, las velocidades y U_c son **independientes de ℓ**, siempre que m sea uniforme en el espesor y ℓ ≪ R.
* Conclusión: se puede simular con t' = 3–5 nm (Δ ≈ 1–1.5 nm), **manteniendo iguales las densidades volumétricas** (A, D y K_eff).
  * Con t' = 4 nm y R = 100 nm, el error de curvatura a través del espesor es t'/R ≈ 4 %.
  * Además t' < ℓ_w ≈ 5.3 nm, así que m es uniforme en el espesor.
* **No** hay que reescalar D ∝ 1/t ni K_s ∝ 1/t en este caso. Ese reescalado sirve para pasar de constantes de interfaz físicas (D_s, K_s) a densidades de volumen de un film real más grueso.
  * Si se hiciera físicamente, Co de 4 nm tendría D = D_s/t ≈ 1 mJ/m², y K_s/t − K_d < 0, es decir, perdería la PMA.
  * La cáscara gruesa es un **artificio numérico equivalente al modelo 2D**, no un material real de 4 nm. Hay que decirlo así en el paper.

**3. Quitar la demag y usar K_eff es consistente, y es obligatorio si se engrosa la cáscara.**
* La aproximación local K_d = μ0Ms²/2 es válida para ℓ ≪ escala lateral de la textura (r_sk/ℓ ≈ 5) y ℓ ≪ R.
* Lo que se pierde:
  * cargas de volumen no locales del Néel, que reducen ligeramente el D efectivo;
  * campos dipolares a escala del tubo, que son pequeños en el estado radial de un tubo cerrado.
* Si se activara la demag con t' = 4 nm, el campo demag correspondería a un film 2.7 veces más grueso que el real. Eso es incorrecto, y además el staircasing mete artefactos de carga superficial.
* **Par consistente: cáscara gruesa + `EnableDemag = false` + `Ku1 = K_eff`** (no Ku).
* Si en algún momento se quiere demag real, hay que volver a t = 1.5 nm con Δ ≈ 0.5 nm o usar FEM. No es viable en este cluster para R = 100 nm.

**4. Costo con la receta propuesta**
* Δ = 1 nm (≤ ℓ_w/3 ≈ 1.75 nm; ℓ_ex = 4.6 nm), t' = 4 nm, R = 100 nm, L = 1 µm.
* Caja ≈ 210×210×1000 ≈ 4.4×10⁷ celdas, de las que solo ~6 % son magnéticas.
* Rigidez: 2A/(MsΔ²) ≈ 29 T. Es cómodo para el integrador.
* Es pesado pero factible en una GPU de 40–80 GB. Se puede bajar a R = 50 nm (r_sk/R ≈ 0.15, todavía perturbativo) para tener 4× menos celdas.
* Alternativa: Δ = 1.5 nm con t' = 4.5 nm (3 celdas), ≈ 1.3×10⁷ celdas. En el límite de ℓ_w/3 hay que testear la convergencia de r_sk.

**5. DMI**
* Costilla usa Néel interfacial respecto a n, y eso exige la **rama no testeada** del fork.
* Con DMI de volumen (soportada nativamente) se obtendría Bloch. Para Bloch la corrección de energía lineal en curvatura se anula (Korniienko et al., App. B: "for a Bloch skyrmion (φ = ±π/2) the energy (B22) does not have the contribution linear in curvature"). Yershov–Kákay–Kravchuk: la fuerza sobre Néel es "linear in the gradient of the mean curvature" y sobre Bloch es "proportional to the product of the mean curvature and its gradient".
* Por lo tanto, **los efectos de Costilla prácticamente desaparecen con Dbulk**. No es un sustituto.
* Validaciones mínimas de la rama:
  * (i) film plano con n = ẑ contra `Dind` estándar (mismo r_sk);
  * (ii) tubo uniforme (A = 0) con r_sk ≪ R, que debe dar el r_sk plano y una energía independiente de X1;
  * (iii) BN con B = R: mínimo en X1 = 0 y la ω de Costilla (≈ 8×10⁷ rad/s a α = 0).

## 2. Tabla comparativa

| Material | Ms (A/m) | A (J/m) | Ku / K_eff (J/m³) | D (J/m²), tipo | α | t | ℓ_w / ℓ_ex (nm) | κ | ¿Eje normal físico en curva? | Curvatura | Comentario |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **Pt/Co/AlOx** (Costilla ✔; Korniienko ✔) | 1.1e6 (μ0Ms = 1.38 T) | 1.6e-11 | Ku 1.3e6; K_eff 5.8e5 (C) / 5.1e5 (K) | 2.8e-3 interfacial | 0.02 din.; 0.5 relax (K) | 1.5 nm (C), 1 nm (K) | 5.3 / 4.6 | 0.72–0.77 | Sí (PMA interfacial) | 1er orden (Néel) | **Recomendado**. Sk aislado a H = 0, r ≈ 7.5 nm |
| Co/Pt "Sampaio 2013" (vía Zhou & Ezawa ⚠ secundaria) | 5.8e5 | 1.5e-11 | Ku 0.7e6 (Zhou-Ezawa) ó 0.8e6 (otros); K_eff 0.49–0.59e6 | 3e-3 interfacial | 0.3 | ? (no verificado) | 5.1–5.5 / 8.4 | 0.79–0.87 | Sí | 1er orden | Benchmark clásico. Original Nat. Nano no accesible (503) |
| [Ir/Co/Pt]₁₀ (Moreau-Luchaire ✔) | 956e3 (sim); 0.96 ± 0.10 MA/m (medido) | 10e-12 (asumido; rango 5–15) | K = 717e3 (sim, con demag); K_eff medido 0.17 ± 0.04 MJ/m³ | 1.9 ± 0.2e-3 interfacial (aditivo); suplemento 1.4–1.8 | — | Co 0.6 nm ×10 (Ir1/Co0.6/Pt1) | 7.7–8.4 / 4.2 | **1.15–1.25** | Sí | 1er orden | κ > 1: laberinto a H ≈ 0. Sk 30–80 nm con 73→12 mT. Mal para tubo (campo no normal) |
| [Pt/Co/Ta]₁₅ (Woo ✔ parcial) | 6×10⁵ (normalizado a vol. Co) | ≈1.2e-11 ⚠ (inferido de 4√(AK) ≈ 5.3 mJ/m²) | μ0Hk = 0.5 T → K_eff ≈ 1.5e5 ⚠ | 1.3 ± 0.2e-3 interfacial | — | 15 repeticiones; Co ≈ 0.9 nm ⚠ (snippet de review) | 8.8 / 7.2 | ≈0.77 ⚠ | Sí | 1er orden | Experimentalmente: laberintos a remanencia (demag de multicapa) |
| [Pt/Co/Ta]₁₂ medio efectivo (Koraltan, arXiv 2511.22557 ✔) | f·1300 kA/m, f = 2/7 → 371 kA/m | f·15 pJ/m → 4.3e-12 | Ku = f Ms μ0Hk/2 + μ0(fMs)²/2, μ0Hk ≈ 430 mT → Ku ≈ 1.67e5, K_eff ≈ 8.0e4 | f·0.75 mJ/m² → 2.1e-4 interfacial | no reportado | t = 84 nm total | 7.3 / 7.0 | **0.29** | Sí ("oriented along the local surface normal") | 1er orden + magnetostática | Usan 120 mT. Advierten que el medio efectivo "might not be perfectly suitable for increasing curvature" |
| [Co(0.4)/Pd(0.7)]₅ enrollado (Puwenberg ✔) | 500 kA/m (típico, ref. 49) | no dado | Ku = 200 kJ/m³ (típico) → K_eff ≈ 4.3e4 | ≈0 (multicapa simétrica; paredes Bloch) | — | 5×(0.4 + 0.7) + 2 nm Pd, con Ti 20 nm | ~15 / ~8 ⚠ (A supuesto 1e-11) | ≈0 | **Sí, demostrado**: "anisotropy with radial easy axis upon rolling-up" | — | Tubos de µm. Fuerte pinning policristalino. Sin DMI no hay Néel |
| FeGe (Beg ✔) | 384 kA/m | 8.78 pJ/m | K = 0 ("isotropic") | 1.58 mJ/m² **bulk** (L_D = 70 nm) | — | 10 nm (discos) | — / 9.7 | n/a (K_eff < 0 con forma) | **No** (sin PMA; el eje cristalino no sigue la normal) | 2º orden (Bloch) | Solo control con DMI bulk nativo |
| CoPt L1₀ | — | — | K = 4.9×10⁷ erg/cm³ = 4.9 MJ/m³ ✔ (Belashchenko & Antropov) | 0 en volumen (P4/mmm centrosimétrico ✔). Films con gradiente de composición: 0.15 mJ/m² ✔ | — | — | ~1.5 ⚠ | ≈0 | **No** (eje c cristalino) | — | Descartado. Pared ~5–10 nm ✔ |
| Pt/GdCo/TaOx (Caretta 2018) | ~compensado | — | PMA amorfa | interfacial, "sizeable" | bajo | — | — | — | Sí (PMA interfacial/amorfa) | 1er orden | Sk ~10 nm cerca de T_M; Puwenberg lo sugiere para tubos. **Parámetros no extraídos** (páginas 503/timeout) |
| Ta/CoFeB/TaOx | ~1.0e6 ⚠ | 3 µerg/cm = 3e-12 ⚠ | — | ≈0.05 erg/cm² = 0.5 mJ/m² ⚠ | 0.02 ⚠ | ~1.1 nm ⚠ | — | ~0.5 ⚠ | Sí | 1er orden | D bajo → burbujas grandes. Valores solo de snippets |

Los ℓ_w, ℓ_ex y κ de la tabla los calculé yo a partir de los parámetros citados. La rigidez de intercambio 2A/(MsΔ²) a Δ = 1 nm es: Pt/Co/AlOx 29 T, Ir/Co/Pt 21 T, Co/Pt Sampaio 52 T, FeGe 46 T. Todos los candidatos PMA exigen Δ ≲ 1.5–2.5 nm.

## 3. Criterios físicos

* **Eje fácil a lo largo de la normal curva:** solo es físico si la anisotropía es de interfaz (films y multicapas depositados sobre plantillas curvas o enrollados). Está demostrado para Co/Pd enrollado (Puwenberg; la referencia original es Streubel et al. Nat. Commun. 6, ref. [13] de Puwenberg) y para Pt/Co/Ta sobre esferas (Koraltan). No vale para cristales de volumen (FeGe, CoPt L1₀).
* **DMI Néel interfacial:** exige un stack asimétrico (Pt/Co/AlOx, Ir/Co/Pt, Pt/Co/Ta). Pt/Co/Pt simétrico da 0.2 ± 0.2 mJ/m² (Moreau-Luchaire).
* **Tamaño frente a R:** r_sk(Pt/Co/AlOx) ≈ 7.5 nm, así que r_sk/R ≈ 0.075 con R = 100 nm y ≈ 0.3 con R = 25 nm. Con R = 25 nm la teoría lineal en curvatura de Costilla deja de ser cuantitativa, y Bichs–Yershov–Kravchuk (arXiv 2412.10218, no abierto aquí) reportan colapso del Néel para curvaturas grandes. Recomiendo R ≥ 50 nm.
* **Campo:** en un tubo, un campo externo uniforme tiene una componente normal que cambia de signo alrededor de la circunferencia. Hacen falta materiales con κ < 1 (metaestables a H = 0). Eso favorece Pt/Co/AlOx y Co/Pt de una sola capa frente a Ir/Co/Pt y el medio efectivo de Pt/Co/Ta.
* **Fabricación de tubos:**
  * Los tubos enrollados están demostrados solo con diámetros de µm (Co/Pd, cuadrados de 20×20 µm, capa tensa de Ti de 20 nm).
  * Para R ≈ 100 nm haría falta depositar sobre nanohilos o plantillas core–shell. No encontré una demostración experimental con Pt/Co/AlOx en tubos de R ~100 nm, así que esto queda abierto.
  * Hay sputtering de Pt/Co/Ta sobre esferas de 919 nm (Koraltan).
  * Puwenberg advierte del pinning fuerte en Co/Pd y Co/Pt policristalinos y sugiere GdCo amorfo.

## 4. Recomendación de parámetros para mumax3 (fork nanoguido)

**Principal: Pt/Co/AlOx (Costilla), reproducción del modelo 2D**
```
Msat  = 1.1e6        // A/m
Aex   = 1.6e-11      // J/m
Ku1   = 5.8e5        // J/m^3  = K_eff (incluye -μ0Ms²/2); anisU = normal local por celda
Dind  = 2.8e-3       // J/m^2  interfacial respecto a la normal por celda (rama no testeada)
alpha = 0.02         // dinámica; para relajar usar Relax()/Minimize() o alpha = 0.5 (Korniienko)
EnableDemag = false  // consistente con K_eff (aprox. de cáscara delgada)
// STT (opcional): Pol = 0.5, xi(β) = 0.5
// Cáscara numérica t' = 3–4.5 nm con Δ = 1–1.5 nm (≥ 3 celdas en el espesor), R = 100 nm (o 50 nm)
// Mantener densidades volumétricas; NO reescalar D ni K con t' (ver §1.1)
```
Resultado esperado: r_sk ≈ 7.5 nm (r_sk plano; verificar convergencia en Δ). En BN con A = B = R = 100 nm, mínimo de energía en X1 = 0.

**Alternativa A (benchmark de literatura, Co/Pt "Sampaio"):** Msat = 5.8e5, Aex = 1.5e-11, Ku1 = 0.8e6 con demag local, es decir K_eff = Ku1 − μ0Ms²/2 = 5.9e5 si demag = false, Dind = 3e-3, alpha = 0.3. κ ≈ 0.79. Ojo: el valor de Ku (0.7 frente a 0.8 MJ/m³) y el espesor no están verificados contra el original.

**Alternativa B (más realista experimentalmente, multicapa sobre plantilla curva):** [Pt/Co/Ta]ₙ en medio efectivo con f = t_Co/t_rep, y Ms, A, D ×f (Koraltan). Requiere demag y campo de ~100 mT, y κ ≈ 0.3. Para tubos solo tiene sentido con cáscara gruesa real (t ~ 10–80 nm) y demag activada. Es otro régimen, dominado por la magnetostática.

## 5. Incertidumbres

* No pude abrir: Sampaio (Nat. Nano, HTTP 503), Zarpellon (RSC, 403), PMC12142663 (captcha), Caretta (503/timeout) ni Beg en Sci. Rep. (503; usé la versión arXiv 1312.7665, que coincide).
* El D = 2.8 mJ/m² de Pt/Co/AlOx es un valor de modelado (Korniienko/Costilla). En experimentos de Pt/Co/AlOx los valores reportados varían según el método y la oxidación. Moreau-Luchaire solo dice que su 1.9 mJ/m² es "comparable" al de Pt|Co|AlOx.
* En Ir/Co/Pt, D depende del A supuesto: 1.9 (A = 10 pJ/m, texto), 1.4–1.8 (suplemento y otros métodos).
* En Woo, A y K_eff los inferí yo, con Ms normalizado al volumen nominal de Co.

## Fuentes (abiertas)
- Costilla et al., arXiv 2612.27145 (PDF local `Referencias/2612.27145v1.pdf`)
- [Korniienko, Kákay, Sheka, Kravchuk, arXiv 2004.04549](https://arxiv.org/pdf/2004.04549) — parámetros Pt/Co/AlOx y ausencia de término lineal para Bloch
- [Yershov, Kákay, Kravchuk, arXiv 2111.07349](https://ar5iv.arxiv.org/html/2111.07349) — Néel lineal en ∇H; Bloch ∝ H∇H (journal no verificado)
- [Kravchuk et al., arXiv 1706.05653 (PRL 120, 067201)](https://ar5iv.labs.arxiv.org/html/1706.05653) — d = D/√(AK) como único parámetro
- [Koraltan et al., arXiv 2511.22557](https://arxiv.org/html/2511.22557) — [Pt/Co/Ta]₁₂ en medio efectivo, anisotropía y DMI según la normal local
- [Moreau-Luchaire et al., arXiv 1607.02958](https://arxiv.org/pdf/1607.02958) — Ir/Co/Pt
- [Woo et al., arXiv 1502.07376](https://arxiv.org/pdf/1502.07376) — Pt/Co/Ta
- [Zhou & Ezawa, arXiv 1404.3350](https://arxiv.org/pdf/1404.3350) — parámetros atribuidos a Sampaio [11]
- [arXiv 1604.01310](https://arxiv.org/pdf/1604.01310) — Co/Pt típico Ku = 0.8 MJ/m³, K_eff = 0.6 MJ/m³, D = 3.5 mJ/m²
- [Puwenberg et al., PRB 99, 094438](https://link.aps.org/accepted/10.1103/PhysRevB.99.094438) — tubos enrollados de Co/Pd con eje radial
- [Beg et al., arXiv 1312.7665 (Sci. Rep. 5, 17137)](https://ar5iv.labs.arxiv.org/html/1312.7665) — FeGe
- [Materials Project CoPt (OSTI 1313278)](https://www.osti.gov/biblio/1313278) — CoPt P4/mmm
- [Belashchenko & Antropov, arXiv cond-mat/0110526](https://arxiv.org/pdf/cond-mat/0110526) — K(CoPt) = 4.9×10⁷ erg/cm³, pared de 5–10 nm
- [arXiv 2203.05220](https://arxiv.org/abs/2203.05220) — DMI de 0.15 mJ/m² en films de CoPt/FePt solo por gradiente de composición

## 6. Par Néel/Bloch a campo cero (2026-12-29)

| | Néel: Pt/Co/MgO (Boulle 2016, arXiv:1601.02278) | Bloch: FeGe (Beg 2015) |
|---|---|---|
| Ms | 1.4e6 A/m | 3.84e5 A/m |
| A | 27.5 pJ/m | 8.78 pJ/m |
| D | 2.05 mJ/m², interfacial | 1.58 mJ/m², de volumen |
| K | Ku 1.45e6 (K_eff 2.18e5, si Ku es uniaxial pura: verificar) | 0 (solo forma, μ0Ms²/2 = 9.3e4, plano fácil) |
| t real | 1.06 nm | libre (10–20 nm en discos de Beg) |
| Escalas | ℓ_w 11.2 nm, ℓ_ex 4.7 nm, κ ≈ 0.66 | L_D = 4πA/D ≈ 70 nm, ℓ_ex 9.7 nm |
| r_sk plano (ansatz local) | ≈ 9 nm | ~15–20 nm (diámetro ~L_D/2, estimación) |
| Estabilización a H = 0 | metaestable por anisotropía + DMI (κ < 1) | confinamiento + curvatura + dipolar (por probar en tubo) |
Las escalas y r_sk son cálculo propio.
