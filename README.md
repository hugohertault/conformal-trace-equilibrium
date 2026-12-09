# The conformal mode as the trace sector

**An entanglement-equilibrium principle for the cosmological constant**

![python](https://img.shields.io/badge/python-3.9%2B-blue) ![license](https://img.shields.io/badge/license-MIT-green) ![tests](https://img.shields.io/badge/tests-7%20passing-brightgreen) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24891030.svg)](https://doi.org/10.5281/zenodo.24891030)

Symbolic derivations for the paper by H. Hertault (2026), archived on Zenodo:
[doi:10.5281/zenodo.24891030](https://doi.org/10.5281/zenodo.24891030). Companion paper: [Closing the dark clock](https://doi.org/10.5281/zenodo.24894299)
([code](https://github.com/hugohertault/dark-clock-closure)).

📄 **Paper:** [`paper/conformal_trace_equilibrium.pdf`](paper/conformal_trace_equilibrium.pdf) (source [`paper/conformal_trace_equilibrium.tex`](paper/conformal_trace_equilibrium.tex))

<p align="center">
  <img src="figures/fig1_free_energy.png" width="90%" alt="Modular free energy of a causal diamond under dilatations">
  <br><em>The modular free energy of a causal diamond has a unique minimum, at the scale of the cosmological horizon.</em>
</p>

## The result in one paragraph

Thermodynamic derivations of Einstein's equation fix its trace-free part and leave a constant Λ free: the zero mode of the
conformal factor σ of the metric. General relativity is blind to this direction. Requiring the **modular** free energy
Φ = ⟨K⟩ − S_ent of a small causal diamond (dimensionless, independent of the choice of time) to be stationary under
dilatations gives the trace law

  (D − 2) S_ent = (2π ℓ V/(D + 1)) (−T^μ_μ).

Radiation drops out (it is traceless), the holographic scaling ρ_Λ ∝ 1/(Gℓ²) follows, the entanglement saturation of a
diamond becomes a measure of its curvature, I = Rℓ²/(2(D² − 1)) (Rℓ²/30 in four dimensions), and the equilibrium exists only
at the horizon scale, ℓ_eq² = (2 + 2/D) L_dS². For the conformal mode: e^{2σ} = I.

## Layout

```
derivations/   verified symbolic derivations (sympy); each script asserts its own results
  d01_modular_weights.py    ball moment of the modular Hamiltonian, weights (D, 1, 0), dilatation Ward identity
  d02_equilibrium.py        equilibrium theorem, uniqueness and minimum (D = 3..7), I in trace form
  d03_trace_relation.py     I = R l^2/(2(D^2-1)), holographic coefficient, l_eq^2/L_dS^2 = 2 + 2/D
  d04_energy_functional.py  why an energy functional (e^{D sigma} = I) fails
  d05_gr_dilatation.py      delta A - k delta V = 0 under dilatations; conformal transformation of R
  d06_dimension_four.py     sqrt(N_vol) = N_area only in D = 4
  d07_free_energy_decomposition.py  Phi = S(rho||sigma) + K_Lambda - S(sigma): a free energy, not a relative entropy
tests/         runs every derivation (pytest)
figures/       figure 1 (make_figures.py)
paper/         LaTeX source and PDF
```

## Reproduce

```bash
pip install sympy numpy matplotlib pytest
pytest -q tests/            # all seven derivations
python make_figures.py      # figures/fig1_free_energy.{pdf,png}
```

## Main results reproduced

| Statement | Value | Script |
|---|---|---|
| Ball moment of K | ∫(ℓ² − r²)/(2ℓ) dV = Vℓ/(D + 1) | `d01` |
| Modular weights | vacuum D, dust 1, radiation 0; dK/dσ ∝ −T^μ_μ | `d01` |
| Equilibrium | e^{2σ*} = (D − 2)s/(Dk), unique minimum | `d02` |
| Saturation (vacuum, D = 4) | I = (2/15) 8πGρ_Λℓ² | `d02` |
| Trace relation | I = Rℓ²/(2(D² − 1)) | `d03` |
| Holographic coefficient | c² = 5/2 (modular weight), 1/2 (uniform weight) | `d03` |
| Equilibrium size | ℓ_eq²/L_dS² = 2 + 2/D | `d03` |
| Energy functional | no stationary point with E − TS, in reference time, or in modular form | `d04` |
| Free-energy decomposition | Φ = S(ρ‖σ) + K_Λ − S(σ); Φ_* = −2S_*/D < 0 | `d07` |

## Citation

```bibtex
@misc{Hertault2026trace,
  author = {Hertault, Hugo},
  title  = {The conformal mode as the trace sector: an entanglement-equilibrium principle for the cosmological constant},
  year   = {2026},
  doi    = {10.5281/zenodo.24891030},
  url    = {https://doi.org/10.5281/zenodo.24891030}
}
```

## Licence

MIT.
