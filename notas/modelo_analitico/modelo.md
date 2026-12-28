# Modelo analítico: skyrmion de Bloch en un nanotubo modulado R(z)

Archivos: `derivacion.py` (sympy; LaTeX en `derivacion_latex.txt`), `estabilidad.py` (numérica, ~2 min),
`resultados.json`, `figuras/`.
Material: Ms = 1.1e5 A/m, A = 8.78 pJ/m, D = 1.2 mJ/m² (de volumen), K = 2.1e5 J/m³ (eje = normal local), d = 10 nm.
K_eff = K − μ0Ms²/2 = 2.024e5 J/m³, ℓ_w = 6.59 nm, D_c = 1.697 mJ/m², κ = D/D_c = 0.707.

## 1. Hipótesis
* Capa delgada: m depende solo de la superficie media (R_mid = R − d/2; curvaturas de la superficie paralela,
  κ_i,mid = κ_i/(1 − dκ_i/2)). Corrección dκ ≤ 0.2 para R0 = 50, pero llega a 0.4–0.6 en cuellos de R ≈ 20–25 nm
  (el modelo no es confiable ahí).
* Magnetostática local: −(μ0Ms²/2) m_n² → K_eff. μ0Ms²/2 = 7.6e3 J/m³ = 3.6 % de K. La corrección no local de
  capa delgada para un Bloch (cargas de superficie, Büttner 2018) es O(μ0Ms² d·πρ²) ≈ 1e-20 J, < 1 % de E_sk ≈ 1.7 aJ.
  El término de cargas de volumen inducido por la curvatura (∝ Ms·H·m_n) es todavía menor. Se desprecian.
* Curvaturas para R(z), normal exterior n = (cosφ, sinφ, −R')/g, g = √(1+R'²):
  κ_s = −R''/g³ (> 0 en una panza, < 0 en un cuello), κ_φ = 1/(R g), Ω = R'/(R g) (conexión).

## 2. Funcional curvilíneo (verificado simbólicamente)
Marco derecho (e_u, e_v, n) = (e_φ, e_s, n); m = m_u e_φ + m_v e_s + m_n n. `derivacion.py` verifica las relaciones de
marco y que D_u m y D_v m en componentes coinciden con la derivada cartesiana:

D_u m = (∂_u m_u + Ω m_v + κ_φ m_n,  ∂_u m_v − Ω m_u,  ∂_u m_n − κ_φ m_u),
D_v m = (∂_v m_u,  ∂_v m_v + κ_s m_n,  ∂_v m_n − κ_s m_v).

e = A(|D_u m|² + |D_v m|²) + D m·(∇×m) + K_eff(1 − m_n²), donde ∇×m = e_u×D_u m + e_v×D_v m. Separado por orden en κ:

* Intercambio O(κ), una DMI efectiva tipo Néel con D_i = 2Aκ_i:
  2A[κ_φ(m_n ∂_u m_u − m_u ∂_u m_n) + κ_s(m_n ∂_v m_v − m_v ∂_v m_n)] (+ 2AΩκ_φ m_n m_v).
* Intercambio O(κ²), una anisotropía efectiva: A[κ_φ²(m_u² + m_n²) + κ_s²(m_v² + m_n²)].
* DMI de volumen O(κ), una anisotropía fuera de la diagonal: **D(κ_φ − κ_s) m_φ m_s**.
* Chequeo con el cilindro (κ_s = 0, κ_φ = 1/R): (A/R²)(m_φ² + m_n²) + (2A/R)(m_n ∂_u m_φ − m_φ ∂_u m_n) +
  (D/R) m_φ m_z, que es el resultado conocido (Sheka et al.).

## 3. Coordenadas colectivas
Ansatz m = (sinθ cos(χ+ψ), sinθ sin(χ+ψ), cosθ) en el plano tangente (u = r cosχ, v = r sinχ), con curvaturas
constantes y Ω = 0. Ω es la curvatura geodésica de los paralelos: es un efecto de gauge, porque el ansatz con fase
transportada en paralelo la cancela a primer orden. Se usa θ = 2 arctan[sinh(ρ/w)/sinh(r/w)]. Promediando en χ (sympy):

⟨e⟩ = A(θ'² + sin²θ/r²) + [D sinψ + 2AH cosψ](θ' + sinθ cosθ/r) + [K_eff − A(κ_s² + κ_φ²)/2] sin²θ + const,
con H = (κ_s + κ_φ)/2.

* El funcional del usuario (D > 0) corresponde a ψ = +π/2 (Bloch). La DMI de curvatura (Néel) entra como cosψ y **no
  acopla linealmente** al Bloch (∂E/∂κ = 0 en κ = 0), igual que en Yershov 2022. D(κ_φ−κ_s) m_φ m_s promedia a cero y
  solo acopla al modo elíptico m = 2.
* Segundo orden:
  * La helicidad se inclina: tan Δψ = −2AH/D, es decir 9.2° en un cilindro con R_mid = 45 nm.
    La DMI efectiva es **D_c = √(D² + 4A²H²)**.
  * La anisotropía efectiva baja: **K_c = K_eff − A(κ_s² + κ_φ²)/2**.
  * Elipticidad diagonal ∝ D(κ_φ − κ_s): razón de aspecto 1.06 en R_mid = 45 nm y 1.14 en R_mid = 25 nm.
* Energía de un skyrmion relativa al estado uniforme (2D variacional con ρ, w, ψ, elipse y modulación de helicidad;
  residuo del ajuste 6 %):
  **ΔE ≈ c1(κ_s² + κ_φ²) + c2 κ_s κ_φ, con c1 = −73.4 y c2 = −73.2 aJ·nm²**, es decir
  **ΔE ≈ −|c|(4H² − K_G) = −|c|(3H² + (κ_s−κ_φ)²/4)**, |c| ≈ 73 aJ·nm².
  La forma perturbativa cerrada, sin elipse, es c1 = −(A d/2)S − A²d|I_D|/(2D) = −60.8 y c2 = −A²d|I_D|/D = −86.6,
  con S = ∫sin²θ dA = 399.5 nm² e I_D = 2π∫(θ' + sinθcosθ/r) r dr = −134.8 nm.
  Comparación con Néel (Costilla 2612.27145): allí E ∝ −H a primer orden. Para Bloch el efecto es de segundo orden y
  menor en un factor ~2AH/D ≈ 0.16 a R = 50 nm.

## 4. Resultados numéricos
**Plano.** El solver radial exacto (L-BFGS con gradiente analítico) da ρ = 6.552 nm y E = 1.724 aJ = 19.6 A d.
El ansatz DW da ρ = 6.57 nm y w = 5.17 nm, con E solo +0.04 % sobre el exacto. La fórmula asintótica
ρ ≈ ℓ_w/√(2(1−κ)) = 8.6 nm sirve solo como orden de magnitud.

**El modelo no predice colapso por curvatura.** La curvatura reduce K y aumenta D_eff, así que el skyrmion crece:

| R_mid (nm) | 300 | 100 | 50 | 40 | 30 | 25 | 20 | 15 | 12 |
|---|---|---|---|---|---|---|---|---|---|
| ρ (nm), radial efectivo | 6.56 | 6.64 | 6.89 | 7.09 | 7.55 | 8.04 | 9.03 | 11.8 | 17.4 |

Hacia R_mid ≈ 9.8 nm (κ_eff = D_c/D_crit(K_c) → 1) se pierde el confinamiento: el skyrmion se expande o se elonga,
lo contrario de un colapso. La barrera continua hasta el colapso Belavin–Polyakov (8πAd − E_min) sube de ≈ 116 kT
(plano) a 124 kT (R = 50) y 159 kT (R = 25). Figuras: `E_rho.png` y `cilindro.png`.

**Frontera OOMMF (perfil tanh).** En todos los puntos de la frontera, el modelo predice a z = 0:

* panza (P < 0 con la fórmula): ρ(0) = 6.77–7.01 nm y U(0) entre −0.4 y +4.5 kT;
* cuello: ρ(0) = 6.96–8.75 nm y U(0) entre 0 y −32 kT.

Estos cambios son ≪ que la barrera de ~120 kT. **La frontera observada no se explica como inestabilidad local del
perfil en un modelo continuo de capa delgada.**

**Potencial de posición U(z0) = ΔE(κ_s(z0), κ_φ(z0)).** El skyrmion busca valores grandes de 4H² − K_G (figura
`potencial_tanh.png`). Sobre la frontera, interpretada como panza, U''(0) cambia de signo:

* Esp ≤ 300: el centro es un mínimo (domina κ_s κ_φ > 0);
* Esp ≥ 350: el centro es un máximo, así que el skyrmion es expulsado.

Por eso U''(0) no sirve como criterio único (CV 130 %).

**Criterios de un parámetro (umbral ajustado) vs puntos OOMMF:**

| criterio | lectura panza | lectura cuello |
|---|---|---|
| fuerza máxima de curvatura, F* = 127 fN | rms 2.3 nm | rms 4.7 nm |
| \|R'\|max = 0.142 (geométrico) | rms 2.0 nm | rms 2.0 nm |
| κ_s,max R0 = 0.15 (geométrico) | rms 3.9 nm | rms 3.9 nm |

Detalle del criterio de fuerza en la lectura panza:

* Ajusta muy bien Esp = 200–450: P_c del modelo = 4.1, 8.4, 11.4, 14.5, 17.7, 21.2 frente a 4.5, 8.5, 11.5, 14.5,
  16.5, 19.5 en OOMMF.
* Se desvía en Esp = 150 (1.4 vs 2.5) y en Esp = 500–550 (25.2 y 29.7 vs 21.5 y 24.5).
* La fuerza es minúscula: F*·ρ ≈ 0.8 zJ ≈ 0.2 kT.

Por eso lo leo como una **correlación**: el mecanismo que destruye el skyrmion en OOMMF escala con los gradientes de
curvatura o la pendiente. No es una consecuencia dinámica demostrada. Ver `frontera_tanh.png`.

## 5. Gaussiana R = R0(1 + a e^{−x²}), x = z/B, b = B/R0 (forma cerrada a O(a), R_m = R0 − d/2)
κ_s ≈ (2aR0/B²)(1 − 2x²)e^{−x²}, κ_φ ≈ 1/R_m − (aR0/R_m²)e^{−x²}. Con c1 ≈ c2 ≡ −|c|:

* **U(x) ≈ (2aR0|c|/R_m) e^{−x²} [1/R_m² − (1 − 2x²)/B²]**
* **F(x) = −dU/ds ≈ (4aR0|c|/(R_m B)) x e^{−x²} [1/R_m² − (3 − 2x²)/B²]**. Para B ≫ R_m, F_max ≈ 1.72 aR0|c|/(R_m³B)
  en x = 1/√2.
* U(0) = 0 en B = R_m, y **U''(0) = 0 en B_c = √3 R_m ≈ 78 nm** (b_c ≈ 1.56). Es el análogo Bloch del
  B_c ≈ √6 R de Costilla (Néel).
* Numérico (no lineal en a), panza (a > 0): centro mínimo si b < b_c y máximo si b > b_c, con b_c = 1.75 (a = 0.05),
  1.9 (0.1), 2.5 (0.3) y 3.05 (0.5).
* Numérico, cuello (a < 0): el centro es casi siempre un mínimo. Solo hay una ventana con máximo para |a| ≲ 0.1 y
  b ≈ 0.65–1.4.
* Caso del paper (R0 = B = 50, A = ±25):
  * panza: pozo en z = 0 de −9.2 kT con barreras de +4.9 kT en z ≈ ±42 nm;
  * cuello: pozo de −25 kT.
  * Con B = 150 (b = 3), la panza tiene un máximo de +4.5 kT en z = 0 y el cuello un pozo de −34 kT.
* `figuras/gauss_ab.png` muestra el signo de U''(0) en (a, b) y la isolínea de |F|max calibrada con OOMMF. Esta
  última es solo una extrapolación empírica.

Diferencias con Costilla (Néel):

* En Néel la energía va como −H, es decir lineal en la curvatura: panza y cuello son opuestos y la fuerza es ∝ ∇H.
* En Bloch va como −(4H² − K_G), cuadrática: los dos son atractivos a B grande, y la inversión depende de κ_s κ_φ.
* La fuerza Bloch es menor en un factor ~AH/D ≈ 0.1.

## 6. Signo de P: ambigüedad importante
* Con la fórmula (a = −1): R(0) = R0 + 2 amp tanh a = R0 − P, así que **P > 0 es cuello y P < 0 es panza**. El panel
  que colapsa (izquierdo, P ∈ [−30, 0]) sería entonces la **panza**.
* La Fig. 3(b) (Esp = 400, estado uniforme) sugiere lo contrario. Para P < 0:
  * Dem baja de 78 a 60 (−23 %), y en P > 0 sube un +20 %; Dem ∝ volumen;
  * Exch sube de 54 a 75 (+39 %), y en P > 0 solo un +6 %.

  Mi estimación de capa delgada para un tubo de ~600 nm da, en un cuello con P = 30: ΔV ≈ −22 % y ΔE_ex ≈ +42 %.
  Eso apunta a que en la simulación **P < 0 = cuello** (por ejemplo, amp = +P/(2 tanh a) en el código).
* Además, los cocientes absolutos de la Fig. 3(b) no son compatibles con un uniforme m ∥ n con estos parámetros.
  Observado: Exch/Anis ≈ −1.7 y Dem/Anis ≈ −2.4. Esperado: −0.02 y −0.036. Y Anis se vuelve más negativa con |P| en
  los dos signos. Hay que revisar las unidades o la normalización de las energías, Ms (¿1.1e5 o 1.1e6?), y qué estado
  es "Uniform".
* Física esperada: un radio menor da más curvatura. En este modelo eso **estabiliza** el skyrmion (lo agranda y lo
  atrae). Ninguna de las dos lecturas produce colapso en el modelo continuo. Solo el criterio de fuerza favorece la
  lectura panza.

## 7. Limitaciones y preguntas abiertas
1. Espesor: d = 10 nm es comparable a ρ y a R en los cuellos. Hace falta un modelo de capa gruesa: promedio de
   1/r² en el espesor y variación de la curvatura a través de la capa.
2. Discretización: en una malla cartesiana, la pendiente |R'| ≈ 0.15 produce escalones cada Δ/|R'| ≈ 7–13 nm (Δ = 1–2
   nm), del orden del tamaño del skyrmion. El mejor criterio geométrico (|R'|max ≈ 0.14 a Esp largo, κ_s R0 ≈ 0.15 a
   Esp corto) es justamente de ese tipo. Prueba sugerida: repetir algunos puntos de la frontera con celda Δ/2 o con
   la normal analítica.
3. Protocolo: hay que revisar el estado final de OOMMF. ¿El skyrmion colapsó, se desplazó (el centro de una panza
   larga es un máximo), o salió por el extremo del tubo? ¿Cómo se inicializa (tamaño y posición respecto de R(z))?
   También importa el amortiguamiento: relajar con α = 0.5 y no con dinámica a bajo α.
4. Términos de gradiente (ρ∂κ/κ): son ~6 % para Esp = 150 (δ⁻¹ ≈ 27 nm). Se omitieron.
5. Magnetostática no local y de curvatura: estimada en < 1 %, sin calcular explícitamente.
