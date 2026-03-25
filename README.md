# HD 335406: Mass-Gap Candidate Publication Package

HD 335406 (Gaia DR3 1864614563575793920) — an SB1 binary with a possible
compact companion at the neutron-star/mass-gap boundary from Gaia DR3.

## Key Results

| Parameter | Value |
|-----------|-------|
| Spectral type | G5 III (inferred) |
| Distance | 635 ± 39 pc |
| Period | 808.0 d |
| Eccentricity | 0.150 |
| K₁ | 21.0 km/s |
| f(M) | 0.752 M☉ |
| M₁ (adopted) | 2.0 ± 0.5 M☉ |
| M₂,min | 2.47 M☉ |
| M₂ (median MC) | 3.16 M☉ |
| P(M₂ > TOV) | 92% |
| P(M₂ > 3 M☉) | 56% |
| RUWE | 7.94 (elevated) |

**Key finding:** The companion sits at the NS/mass-gap boundary.
The NS scenario is viable (not merely marginal). A single spectroscopic
measurement of M₁ would resolve the companion nature.

## Repository Structure

```
paper/
  manuscript.tex        MNRAS manuscript
  cover_letter.tex      Cover letter
  references.bib        BibTeX references
  figures/              Publication figures (PDFs)
scripts/
  02_fit_sed_extinction.py     SED and extinction analysis
  03_compute_mass_posterior.py  Mass function and MC posterior
  04_companion_exclusion.py     Luminous companion exclusion
  05_alternative_scenarios.py   Alternative scenario assessment
  06_make_figures.py            Additional figure generation
  07_sensitivity_analysis.py    M₁ prior sensitivity analysis
results/
  JSON outputs from each script
```

## Reproduction

```bash
pip install -r requirements.txt
cd scripts
python 02_fit_sed_extinction.py
python 03_compute_mass_posterior.py
python 04_companion_exclusion.py
python 05_alternative_scenarios.py
python 06_make_figures.py
python 07_sensitivity_analysis.py
```

## Author

Joel Ayala-Baez (jayalabaez@gmail.com) — Independent Researcher

## License

MIT License
