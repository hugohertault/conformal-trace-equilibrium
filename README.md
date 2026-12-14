# The conformal mode as the trace sector

**A conditional trace relation for causal diamonds under homogeneous dilatations**

![python](https://img.shields.io/badge/python-3.9%2B-blue) ![license](https://img.shields.io/badge/license-MIT-green) ![tests](https://img.shields.io/badge/tests-8%20passing-brightgreen) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24891030.svg)](https://doi.org/10.5281/zenodo.24891030)

Symbolic and numerical checks for the paper by H. Hertault (2026), archived on Zenodo:
[doi:10.5281/zenodo.24891030](https://doi.org/10.5281/zenodo.24891030). Companion paper: [Closing the dark clock](https://doi.org/10.5281/zenodo.24894299)
([code](https://github.com/hugohertault/dark-clock-closure)).

📄 **Paper:** [`paper/conformal_trace_equilibrium.pdf`](paper/conformal_trace_equilibrium.pdf) (source [`paper/conformal_trace_equilibrium.tex`](paper/conformal_trace_equilibrium.tex))

<p align="center">
  <img src="figures/fig1_free_energy.png" width="90%" alt="Modular free energy of a flat ball, and the ratio I required by stationarity in de Sitter space">
  <br><em>(a) For a pure vacuum and an exact area law, the functional has a unique minimum. (b) In four-dimensional de Sitter space the stationary radius at I = 1 depends on the variation: 0.956 L or 0.877 L, against 1.581 L for the flat-ball formula.</em>
</p>

## The result in one paragraph

Thermodynamic derivations of Einstein's equation fix its trace-free part and leave the cosmological constant Λ as an
integration constant. A homogeneous dilatation of the metric probes the trace, and at fixed Λ it leaves the space of
solutions. The paper asks which combination of Λ and the radius ℓ of a causal diamond is constrained if an effective
functional Φ = ⟨K⟩ − S_ent is required to be stationary along this direction. Under four hypotheses (a postulated vacuum
term K_Λ = 2π ρ_Λ V_ζ at fixed Λ, adiabatic transport of a perfect fluid, a pure area law S_ent = I A/4G, the flat-ball
approximation), the stationarity condition is

  (D − 2) S_ent = (2π ℓ V/(D + 1)) (−T^μ_μ).

A classical radiation fluid does not contribute. With the trace of Einstein's equation, I = Rℓ²/(2(D² − 1)), that is
I = (2/15) Λℓ² = (2/5)(ℓ/L)² for the vacuum in four dimensions, with L the de Sitter radius. The relation constrains the
product Λℓ² only: it is invariant under (Λ, ℓ) → (Λ/b², bℓ) and does not determine Λ without an independent length or an
independent law for I. It is controlled for I ≪ 1. At I = 1 it reaches the curvature scale, where the flat-ball
approximation fails: on the exact de Sitter geometry two variations that agree for small diamonds give ℓ = 0.956 L and
ℓ = 0.877 L, and neither places the stationary point on the horizon.

## Layout

```
derivations/   symbolic and numerical checks (sympy, mpmath, numpy); each script asserts its own results
  d01_modular_weights.py    ball moment of the weighted energy; weights for adiabatic transport (D, 1, 0) and for a fixed state (D)
  d02_equilibrium.py        stationarity theorem, uniqueness and minimum for a pure vacuum (D = 3..7); vacuum + dust mixture
  d03_trace_relation.py     I = R l^2/(2(D^2-1)); invariance under (Lambda, l) -> (Lambda/b^2, b l); holographic coefficient; FLRW identity
  d04_energy_functional.py  why an energy functional (e^{D sigma} = I) is not suitable
  d05_gr_dilatation.py      delta A - k delta V = 0 for a flat ball; conformal transformation of R
  d06_dimension_four.py     sqrt(N_vol) and N_area scale alike only in D = 4; coefficient sqrt(2/(3 pi))
  d07_free_energy_decomposition.py  Phi = S(rho||sigma) + K_Lambda - S(sigma); linear response is second order
  d08_de_sitter.py          the functional on the exact de Sitter geometry (D = 4): two variations, l/L = 0.956 and 0.877 at I = 1
tests/         runs every script (pytest)
figures/       figure 1 (make_figures.py)
paper/         LaTeX source and PDF
```

## Reproduce

```bash
pip install sympy mpmath numpy matplotlib pytest
pytest -q tests/            # all eight scripts
python make_figures.py      # figures/fig1_free_energy.{pdf,png}
```

The scripts verify the identities stated in the paper under their hypotheses. They do not test the hypotheses.

## Main results reproduced

| Statement | Value | Script |
|---|---|---|
| Ball moment | ∫(ℓ² − r²)/(2ℓ) dV = Vℓ/(D + 1) | `d01` |
| Weights, adiabatic transport | vacuum D, dust 1, radiation 0; dK/dσ ∝ −T^μ_μ | `d01` |
| Weights, fixed homogeneous state | D for every equation of state | `d01` |
| Stationary point, pure vacuum | e^{2σ*} = (D − 2)s/(Dk), unique minimum, Φ* = −2S*/D | `d02` |
| Mixture | Φ″ = 2D K_Λ − (D − 3) K_m at a stationary point; a dust term adds a local maximum | `d02` |
| Vacuum, D = 4 | I = (2/15) Λℓ² = (2/5)(ℓ/L)² | `d02`, `d03` |
| Trace relation | I = Rℓ²/(2(D² − 1)) | `d03` |
| Scaling degeneracy | I unchanged under (Λ, ℓ) → (Λ/b², bℓ) | `d03` |
| Holographic coefficient | c² = 5I/2 (conformal Killing weight), I/2 (uniform weight) | `d03` |
| Flat FLRW, ℓ = 1/H | I = (1 − 3 w_tot)/10 | `d03` |
| Energy functional | no stationary point with E − TS, in reference time, or in dimensionless form | `d04` |
| Four dimensions | √N_vol / S_BH = √(2/(3π)) ≈ 0.461 for a flat diamond | `d06` |
| Decomposition | Φ = S(ρ‖σ) + K_Λ − S(σ) | `d07` |
| de Sitter, D = 4, I = 1 | ℓ/L = 0.95598 (homothety at fixed Λ), 0.87700 (edge displaced), 1.58114 (flat formula, outside the slice) | `d08` |
| de Sitter horizon, ℓ = L | homothety requires I = 2; edge displacement has no stationary point | `d08` |

## Citation

```bibtex
@misc{Hertault2026trace,
  author = {Hertault, Hugo},
  title  = {The conformal mode as the trace sector: a conditional trace relation for causal diamonds under homogeneous dilatations},
  year   = {2026},
  doi    = {10.5281/zenodo.24891030},
  url    = {https://doi.org/10.5281/zenodo.24891030}
}
```

## Licence

MIT.
