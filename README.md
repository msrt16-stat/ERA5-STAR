# ERA5-STAR: exact spectral likelihood for large spatio-temporal lattice data

Code and result files for

> A. Ansari, M. Mohammadzadeh and K. Motarjem, *Modelling large spatio-temporal data with an exact spectral
> likelihood on an auxiliary lattice* (submitted to Spatial Statistics).

Archived release with the daily data files: DOI [10.5281/zenodo.25639670](https://doi.org/10.5281/zenodo.25639670). Code: MIT licence (`LICENSE`); data and result
files: CC BY 4.0 (`data/LICENSE-DATA.md`).

## What the model is
First-order STAR field with nine-point stencils on a lattice with reflecting boundaries. The innovation precision
and the transition matrix are diagonalised by the 2-D DCT-II, so the likelihood factorises exactly into N
independent AR(1) series in the spectral domain; with no observation error it depends on the data only through five
sums per mode, so each evaluation costs O(N) after one pass over the data. Regression coefficients differ by
spatial-frequency band (seven bands). Main model: band-wise within estimator (Driscoll-Kraay SEs), then STAR on the
residuals (MCMC). Application: daily mean 2 m temperature (ERA5), buffered 0.25 deg lattice 108 x 83, scored on
5-25 E, 42-55 N (81 x 53); training 2019-2023, test years 2024 and 2025.

## Reproducing the paper
* `run_paper1.sh <step>` lists every step in order: `data` (download; needs a CDS key stored with
  `ecmwfr::wf_set_key()`, never in a file), `stats`, `fits`, `chains`, `uncert`, `eval`, `test2025`, `checks`, `spde`,
  `figures`, `check`. Approximate run times are given in the script (2 cores, 8 GB).
* The INLA fits of the SPDE comparison need about 13 GB of memory and were run separately
  (`scripts/spde_inla_fit.R`, `scripts/spde_inla_seasonal.R`); their outputs are included in `results_spde/`.
* `Rscript scripts/audit_numbers_buf.R` recomputes every number reported in Section 5 of the paper from the result
  files and compares it with the printed value (610 checks; `results_paper/audit_numbers_buf.csv`).
* Plan of the SPDE comparison (its draft of 2026-12-18, written before any fit; the approved version and its list of
  recorded deviations were lost before publication) and the original plan of its seasonal extension:
  `results_check/PREREG_SPDE_*.md`.

## Layout
```
R/              library (sufficient statistics, likelihood, sampler, priors, design, SPDE Kalman filter)
scripts/        data download and construction, fits, chains, evaluation, checks, SPDE comparison, figures, audit
tests/          unit tests (sufficient-statistics likelihood equals the Kalman filter; SPDE filter)
results_*/      result files read by the audit and the figure scripts
paper_en/       manuscript sources; figures in paper/Images/
data/           README.md (source, construction, MD5 of the daily files), LICENSE-DATA.md
```
