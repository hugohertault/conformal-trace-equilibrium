# The conformal mode as the trace sector

**A trace identity for comoving causal diamonds**

![python](https://img.shields.io/badge/python-3.9%2B-blue) ![license](https://img.shields.io/badge/license-MIT-green) ![tests](https://img.shields.io/badge/tests-10%20passing-brightgreen) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24891030.svg)](https://doi.org/10.5281/zenodo.24891030)

Symbolic and numerical checks for the paper by H. Hertault (2026), archived on Zenodo:
[doi:10.5281/zenodo.24891030](https://doi.org/10.5281/zenodo.24891030). Companion paper: [Closing the dark clock](https://doi.org/10.5281/zenodo.24894299)
([code](https://github.com/hugohertault/dark-clock-closure)).

📄 **Paper:** [`paper/conformal_trace_equilibrium.pdf`](paper/conformal_trace_equilibrium.pdf) (source [`paper/conformal_trace_equilibrium.tex`](paper/conformal_trace_equilibrium.tex))

<p align="center">
  <img src="figures/fig1_free_energy.png" width="90%" alt="The functional of a flat ball, and the ratio dK/dS_BH in de Sitter space">
  <br><em>(a) For a pure vacuum and an exact area law, the functional K − S_ent has a unique minimum. (b) Four-dimensional de Sitter space: the ratio dK/dS_BH of a comoving ball in the flat and closed slicings, the ratio required by stationarity when the edge is displaced in the static patch, and the Smarr ratio, which equals 1 on the horizon.</em>
</p>

## The result in one paragraph

Thermodynamic derivations of Einstein's equation fix its trace-free part and leave the cosmological constant Λ as an
integration constant. A homogeneous dilatation at fixed Λ probes the missing trace, and cosmic expansion performs it on
every comoving ball: the ball is dilated, Λ is fixed, matter is transported adiabatically by energy conservation. Along
this flow, let K be the energy of the total stress tensor weighted by the conformal Killing field of the causal diamond
of the ball (the modular Hamiltonian of a conformal field in its vacuum), and S_BH = A/4G the entropy of its edge. For
any spatially flat solution of Einstein's equations, any matter content, any radius ℓ and any dimension D,

  dK/dS_BH = 8πG ℓ² (−T^μ_μ)/((D − 2)(D² − 1)) = Rℓ²/(2(D² − 1)).

Radiation does not contribute. In four dimensions the ratio is Rℓ²/30, and (1 − 3 w_tot)/10 at the Hubble radius. With
spatial curvature the same statement holds with a known function of the comoving radius. In de Sitter space the ratio is
(2/5)(ℓ/L)² in the flat slicing and reaches 1 at ℓ = 0.956 L in the closed slicing; the Smarr relation of Jacobson and
Visser gives a third exact ratio, equal to 1 on the horizon. The identity constrains the product Λℓ² only and does not
determine Λ. Its reading as a statement about entanglement is a separate hypothesis: the ratio equals the fraction
I = S_ent/S_BH of an area-law entanglement entropy only if K − S_ent is assumed stationary along the flow.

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
  d08_de_sitter.py          the exact de Sitter geometry (D = 4): closed slicing and displaced edge, l/L = 0.956 and 0.877 at ratio 1
  d09_smarr_identity.py     Smarr relation 2 K_Lambda = (D-2) S_BH - (D-1) k V/4G for every ball in de Sitter space (D = 3..7)
  d10_comoving_diamond.py   dK/dS_BH = R l^2/(2(D^2-1)) along the flow of a comoving ball: flat slicing in any D, curved slicings, numerical check
tests/         runs every script (pytest)
figures/       figure 1 (make_figures.py)
paper/         LaTeX source and PDF
```

## Reproduce

```bash
pip install sympy mpmath numpy matplotlib pytest
pytest -q tests/            # all ten scripts
python make_figures.py      # figures/fig1_free_energy.{pdf,png}
```

The scripts verify the identities stated in the paper. They do not test the hypotheses of its entanglement reading.

## Main results reproduced

| Statement | Value | Script |
|---|---|---|
| Trace identity, flat slicing, any D | dK/dS_BH = Rℓ²/(2(D² − 1)) for any content and any ℓ | `d10` |
| Curved slicings, D = 4 | dK/dS_BH = (Ra²/6) g_k(χ₀) | `d10` |
| Numerical check, matter + radiation + Λ | identity reproduced to 10⁻⁶ at six epochs | `d10` |
| Smarr relation in de Sitter space | 2K_Λ = (D − 2)S_BH − (D − 1)kV/4G; ratio 1 on the horizon | `d09` |
| Ball moment | ∫(ℓ² − r²)/(2ℓ) dV = Vℓ/(D + 1) | `d01` |
| Weights, adiabatic transport | vacuum D, dust 1, radiation 0; dK/dσ ∝ −T^μ_μ | `d01` |
| Weights, fixed homogeneous state | D for every equation of state | `d01` |
| Stationary point, pure vacuum | e^{2σ*} = (D − 2)s/(Dk), unique minimum, Φ* = −2S*/D | `d02` |
| Mixture | Φ″ = 2D K_Λ − (D − 3) K_m at a stationary point; a dust term adds a local maximum | `d02` |
| Vacuum, D = 4 | I = (2/15) Λℓ² = (2/5)(ℓ/L)² | `d02`, `d03` |
| Stationarity condition | I = Rℓ²/(2(D² − 1)) | `d03` |
| Scaling degeneracy | I unchanged under (Λ, ℓ) → (Λ/b², bℓ) | `d03` |
| Holographic coefficient | c² = 5I/2 (conformal Killing weight), I/2 (uniform weight) | `d03` |
| Flat FLRW, ℓ = 1/H | I = (1 − 3 w_tot)/10 | `d03` |
| Energy functional | no stationary point with E − TS, in reference time, or in dimensionless form | `d04` |
| Four dimensions | √N_vol / S_BH = √(2/(3π)) ≈ 0.461 for a flat diamond | `d06` |
| Decomposition | Φ = S(ρ‖σ) + K_Λ − S(σ) | `d07` |
| de Sitter, D = 4, ratio 1 | ℓ/L = 0.95598 (closed slicing), 0.87700 (edge displaced), 1.58114 (flat slicing, beyond ℓ = L) | `d08` |
| de Sitter horizon, ℓ = L | 2/5 (flat slicing), 2 (closed slicing), no stationary point (edge displaced), 1 (Smarr) | `d08`, `d09`, `d10` |

## Citation

```bibtex
@misc{Hertault2026trace,
  author = {Hertault, Hugo},
  title  = {The conformal mode as the trace sector: a trace identity for comoving causal diamonds},
  year   = {2026},
  doi    = {10.5281/zenodo.24891030},
  url    = {https://doi.org/10.5281/zenodo.24891030}
}
```

## Licence

MIT.
