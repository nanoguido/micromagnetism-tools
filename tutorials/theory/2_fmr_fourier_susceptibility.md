# 2 · Ferromagnetic resonance, Fourier transforms and the susceptibility

*Physics notes for the tutorials. Previous: [1 · Magnetization, energy and the LLG equation](1_magnetization_energy_llg.md).*

## 2.1 What an FMR experiment measures

In a **ferromagnetic resonance** (FMR) experiment the sample sits in a static field and a weak microwave field
$`\mathbf{h}(t)`$ shakes it. When the microwave frequency matches an eigenmode of the magnet (chapter 1.5), the
magnetization absorbs energy and the transmitted microwave power drops. Plotting the absorption against frequency
gives a spectrum with one peak per eigenmode that the microwave field can excite.

The quantity behind the absorption is the **dynamic susceptibility**: how much magnetization the small field produces,
at each frequency. A simulation can compute it in two equivalent ways:
* **frequency by frequency**, like the experiment: apply $`h\cos(2\pi f t)`$, wait, measure the amplitude, change $`f`$;
* **all frequencies at once**: give a short kick that contains all frequencies, record the ringdown
  $`\mathbf{m}(t)`$, and Fourier-transform it. This is what the tutorials do.

![A kick and its spectrum](figures/resonance.png)

## 2.2 Linear response

For a small field the response is linear: twice the field gives twice the response. In the time domain the
magnetization now depends on the field at all earlier times:

```math
\delta M_i(t) = \int_{-\infty}^{t} \chi_{ij}(t - t')\, h_j(t')\, dt' .
```

This convolution becomes a simple product after a Fourier transform. We use the transform

```math
\tilde{x}(\omega) = \int x(t)\, e^{\,i\omega t}\, dt , \qquad \omega = 2\pi f ,
```

so that

```math
\delta \tilde{M}_i(\omega) = \chi_{ij}(\omega)\, \tilde{h}_j(\omega)
\qquad\Longrightarrow\qquad
\chi_{ij}(\omega) = \frac{\delta\tilde{M}_i(\omega)}{\tilde{h}_j(\omega)} .
```

The **susceptibility tensor** $`\chi_{ij}(\omega)`$ is dimensionless (A/m divided by A/m). It is a complex number at
each frequency:
* the real part $`\chi'`$ (dispersion) is the response in phase with the field;
* the imaginary part $`\chi''`$ (absorption) is the response 90° out of phase, the part that takes energy from the
  field.

Near an isolated mode of frequency $`f_0`$, $`\chi''`$ is a Lorentzian peak with a width set by the damping,
$`\Delta f \approx 2\alpha f_0`$ for a simple precession.

**In a simulation:** mumax3 works with $`\mathbf{b} = \mu_0\mathbf{h}`$ (tesla) and the reduced magnetization
$`\mathbf{m} = \mathbf{M}/M_s`$. The susceptibility in absolute units is therefore

```math
\chi_{ij}(\omega) = \mu_0 M_s\, \frac{\tilde{m}_i(\omega)}{\tilde{b}_j(\omega)} .
```

## 2.3 Why χ″ is positive, and when it is not

The average power that an oscillating field $`\mathbf{h}\cos\omega t`$ gives to the magnet is

```math
P(\omega) = \tfrac{1}{2}\,\mu_0\,\omega\, V\, \mathbf{h}^{*}\!\cdot \chi''(\omega)\, \mathbf{h} .
```

A damped magnet can only absorb energy, never give it back on average, so for a field along a single axis
$`j`$ the diagonal component $`\chi''_{jj}`$ is positive at every frequency. Three practical rules follow:

1. **Pulse along one axis, measure the same axis.** The off-diagonal components $`\chi_{xy} = -\chi_{yx}`$ come from
   the precession (the magnetization turns *around* the field). Their imaginary part changes sign across each
   resonance. A pulse along $`(1, 1, 1)`$ measures $`\chi_{xx} + \chi_{xy} + \chi_{xz}`$, which shows negative dips.
2. **Average over the whole region that the field acts on.** The positivity holds for the total absorption. A small
   window inside the sample can oscillate out of phase with the rest and show negative values near the modes of
   the rest of the sample.
3. **Check the numerics** (section 2.5): a wrong phase of the pulse transform mixes $`\chi'`$ into $`\chi''`$.

## 2.4 From the ringdown to the spectrum: the discrete Fourier transform

The simulation writes $`\mathbf{m}(t)`$ at regular times $`t_n = n\,\Delta t`$ (for example $`\Delta t = 5`$ ps) for a
total time $`T`$. The integral of section 2.2 becomes a sum, computed with the fast Fourier transform (FFT):

```math
\tilde{m}(f_k) \approx \Delta t \sum_{n=0}^{N-1} m(t_n)\, e^{\,2\pi i f_k t_n} .
```

Three numbers decide what the spectrum can show:

| quantity | formula | tutorial values | meaning |
|---|---|---|---|
| highest frequency (Nyquist) | $`f_{\max} = 1/(2\Delta t)`$ | 100 GHz for 5 ps | faster oscillations are folded back (aliasing) |
| frequency resolution | $`\delta f = 1/T`$ | 0.25 GHz for 4 ns | two peaks closer than this merge |
| linewidth of the mode | $`\Delta f \approx 2\alpha f_0`$ | 0.2 GHz at 10 GHz, α = 0.01 | the physical width of the peak |

Common tricks:
* **zero padding** (adding zeros after the data) interpolates the spectrum on a finer grid. It makes peaks smoother
  but does not improve the true resolution $`1/T`$;
* a **window** (for example half of a Hann window, which goes smoothly to zero at the end of the record) removes the
  ripples caused by cutting the ringdown before it has decayed, at the cost of slightly wider peaks;
* **subtracting the static part** $`m(t) - m(0)`$ or a slow linear drift removes a large peak at $`f = 0`$.

mag-tools does all of this in one call:

```python
from mmfmr.spectrum import susceptibility
sp = susceptibility(t, mx, pulse, dt=5e-12, pad=8, subtract="linear", window="half-hann")
chi = mu0 * Ms * sp.value          # complex chi(f) on the grid sp.f
```

## 2.5 The exciting pulse

The pulse must contain the frequencies we want to see. The tutorials use two shapes.

**The sinc pulse** (tutorials 01, 03–08):

```math
b(t) = b_0\, \frac{\sin[2\pi f_c (t - t_0)]}{2\pi f_c (t - t_0)} ,
\qquad
|\tilde{b}(f)| = \begin{cases} b_0/(2f_c) & |f| < f_c \\ 0 & |f| > f_c \end{cases}
```

Its spectrum is flat up to the cut-off $`f_c`$ (40 GHz in the tutorials), so it excites all modes below $`f_c`$ with
the same strength. It is centred at $`t_0`$ (75 ps) and almost all of its energy is in the central lobe, between the
zeros at $`t_0 \pm 1/(2f_c)`$, about 25 ps. With $`t_0 = 3/f_c`$ it starts exactly at zero.

**The exponential pulse** (tutorial 02, as in Dao *et al.* 2004):

```math
h(t) = h_0\, e^{-t/\tau}\ \ (t \ge 0), \qquad \tilde{h}(f) = \frac{h_0\,\tau}{1 - 2\pi i f \tau} .
```

It switches on abruptly at $`t = 0`$. A jump needs care in the discrete transform: the first sample must have half
weight (trapezoidal rule). Without it, the computed $`\tilde{h}`$ gets a phase error of about $`\omega\Delta t/2`$
(0.6 rad at 40 GHz with 5 ps), which mixes $`\chi'`$ into $`\chi''`$ and shifts the peaks.

## 2.6 Susceptibility, power spectrum and mode maps

* The **power spectral density** $`|\tilde{m}(f)|^2`$ shows where the modes are but mixes them with the spectrum of
  the pulse and has no sign. The susceptibility divides by the pulse and keeps the phase: it is the quantity an
  experiment measures.
* A **mode map** is the Fourier transform of $`\delta\mathbf{m}(\mathbf{r}, t)`$ in every cell at one frequency.
  Its amplitude shows where the mode lives and its phase how the different regions move relative to each other.
  The fork computes mode maps on the GPU during the run (`ext_ModeMaps`); see tutorials 01 and 04.

## Further reading

* C. Kittel, *On the theory of ferromagnetic resonance absorption*, Phys. Rev. **73**, 155 (1948).
* A. Baker *et al.*, J. Magn. Magn. Mater. **421**, 428 (2017): the micromagnetic FMR standard problem (tutorial 01).
* N. Dao *et al.*, Nanotechnology **15**, S634 (2004): the susceptibility of nanopillars (tutorial 02).
* W. H. Press *et al.*, *Numerical Recipes*, chapter 13: Fourier transforms of sampled data, windows and aliasing.
