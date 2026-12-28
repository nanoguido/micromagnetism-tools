# mmfmr — análisis FMR y de modos para mumax3

Paquete liviano (numpy, scipy, matplotlib) para:

* **Espectros**: χ(f) = FFT(δm)/FFT(B) desde `table.txt`, usando la columna de tiempo real
  (remuestrea si el muestreo no es uniforme), ventana opcional, zero padding, división
  regularizada (NaN donde |B̃| < rel_tol·max), búsqueda de picos y ajuste Lorentziano
  (f0, FWHM, Q). PSD de δm cuando no hay campo de referencia.
* **Mapas de modos**: consume pares `*_re.ovf` / `*_im.ovf` (DFT en GPU) o hace la DFT en
  streaming de una pila de snapshots (`m*.ovf` con su tiempo del encabezado, o `.npy` + `--dt`).
* **Tubos**: marco local (e_s, e_φ, n) desde `normal.ovf` o un perfil `z R`, proyección de δm,
  mapas desenrollados (z, R̄φ) de amplitud y fase, y descomposición en armónicos e^{inθ}
  alrededor del skyrmion → etiqueta: breathing (n=0), gyrotropic (±1), elliptical (±2), ...

Uso desde `cluster/tools/` (o con esa carpeta en `PYTHONPATH`).

## Espectro

```bash
# χ_zz con el pulso en B_extz; picos + ajuste Lorentziano
python3 -m mmfmr spectrum runs/sk_R50 --m mz --b B_extz --fmax 20
# sin campo de referencia: PSD de δmz (p. ej. ruido térmico o relajación libre)
python3 -m mmfmr spectrum runs/sk_R50 --m mz --window hann
```

Opciones útiles: `--window none|hann|half-hann` (half-hann no atenúa un pulso en t≈0),
`--pad 4`, `--rel-tol 1e-3`, `--tmin 0.5` (ns), `--quantity imag|real|abs`, `--prominence 0.05`.
Para anchos de línea usar `--window none` y un registro largo (la ventana ensancha/estrecha picos).

Salida en `runs/sk_R50/analysis/`: `chi_mz_B_extz.{pdf,png,csv}`, `peaks_chi_mz_B_extz.{json,csv}`.

Convención: por defecto Im χ > 0 en absorción (`convention="physics"`, conjugado de la razón
de FFT de numpy).

## Modos

```bash
# pares re/im (busca *_re.ovf en run_dir y run_dir/*.out); normal.ovf y mn_relaxed.ovf se detectan solos
python3 -m mmfmr modes runs/sk_R50
python3 -m mmfmr modes runs/sk_R50 --pairs 'modemap_f*_re.ovf' --freq-regex 'f(?P<f>[0-9.]+)(?P<unit>GHz)'

# desde snapshots: frecuencias a mano o de los picos de 'spectrum'
python3 -m mmfmr modes runs/sk_R50 --snapshots 'm*.ovf' --freqs 4.2,7.9 --save-ovf
python3 -m mmfmr modes runs/sk_R50 --snapshots 'm*.ovf' --from-peaks runs/sk_R50/analysis/peaks_chi_mz_B_extz.json
# snapshots .npy antiguos (sin tiempo): dt en ps y tamaño de celda en nm
python3 -m mmfmr modes viejo/ --snapshots '*.npy' --dt 10 --cell 2,2,2 --profile cn.txt --center 0,90
```

Geometría: `--normal normal.ovf` > `--profile perfil.txt` (de `profile.py`) > `normal*.ovf` en el run >
cilindro (con aviso). Con `--profile` además s es longitud de arco del meridiano.
Estado base: `--mn mn_relaxed.ovf` o `--ground m_relaxed.ovf` (m·n se calcula con la normal).

Opciones: `--component n|s|phi|inplane|all` (default n = δm·n), `--nmax 4`, `--rmax 30` (nm; por
defecto 2·R_est del skyrmion), `--conj` si la DFT de origen usa e^{+iωt}.

Salida: `mode_f<f>GHz.{png,pdf}` (amplitud y fase desenrolladas + barras |c_n|²), `modes.json`, `modes.csv`.

**Signo de n**: con la convención de numpy, un mapa ∝ e^{inθ} a f > 0 es δm ∝ cos(nθ + ωt), que gira
en sentido horario visto desde fuera del tubo para n > 0 (θ va de e_φ hacia e_s, antihorario
visto desde fuera). Verificar la convención de la DFT en GPU antes de interpretar el sentido de giro.

## Desde Python

```python
from mmfmr import read_table, susceptibility, find_spectrum_peaks
tab = read_table("run/input.out/table.txt")
sp = susceptibility(tab["t"], tab["mz"], tab["B_extz"], pad=4)
peaks = find_spectrum_peaks(sp.f, sp.quantity("imag"), fmin=1e9, fmax=20e9)

from mmfmr.io import read_ovf, Mesh
from mmfmr.modes import tube_frame, project_local, skyrmion_center, surface_coords, harmonic_decomposition
```

## Tests

```bash
python3 -m pytest -q mmfmr/tests            # o: python3 mmfmr/tests/test_spectrum.py (etc.)
```
(`MMFMR_TMP=<dir>` fija la carpeta temporal de los tests.)
