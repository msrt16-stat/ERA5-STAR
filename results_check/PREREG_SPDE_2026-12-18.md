# Pre-registration: STAR vs separable INLA-SPDE on a data subset

Status of THIS FILE: RECONSTRUCTED on 2026-12-24.
- The frozen (approved) version of this plan, its commit and its list of recorded deviations were lost on 2026-12-23,
  together with the development history of the repository, in a failure of the working environment (before publication).
- Sections 1-9 below are the text of the draft of 2026-12-18, which survived as a separate file; the plan was approved by
  the supervisor on 2026-12-18 and frozen before any fit. Whether the approved text differed from the draft in wording
  cannot be checked; the paper (comparison with the separable SPDE model) describes the plan as carried out.
- Section 10 lists the deviations as far as they are documented in the paper. The original numbering (D1-D4) is known,
  the content of every item is not; nothing here is new or invented.

## 1. Question
The question is whether STAR's frequency-dependent dependence (phi_j and lambda_j vary with the lattice eigenvalue,
non-separable in space-time) forecasts better than the standard separable alternative. That alternative is AR(1) in
time x Matern field in space, via the SPDE representation (Lindgren et al. 2011), the model cited in the paper's
future-work item "SPDE models". Both models get the SAME mean and the SAME residual field, so the comparison isolates the
dependence model. The main model of the paper is not changed by the result.

## 2. Data subset (fixed before any fit)
- Grid thinned by 2 in both directions (0.5 deg spacing). Kept nodes: those whose lon and lat offsets from the
  study-domain corner (5 E, 42 N) are even multiples of 0.25 deg.
  - Buffered thinned grid: 54 x 41 = 2214 nodes (lon 2-28.5 E, lat 38.5-58.5 N approx.).
  - Study domain thinned: 41 x 27 = 1107 nodes.
- Input field: residuals of the paper's main model (7-band within-OLS coefficients estimated on the full-resolution
  grid, exactly as in the paper), thinned to the nodes above. Per-node training means are subtracted for both models.
  This matches the fixed-mean plug-in used for the paper's forecasts.
- Training window for both models: 2023 (365 days). This is the primary comparison.
  Secondary (STAR only, context, no test): STAR fitted on 2019-2023 on the same thinned grid.
- Test years: 2024 and 2025. 2025 is primary, because STAR's design choices were made after seeing 2024. The SPDE
  model has no tuning on either year.

## 3. Models
M1, STAR (as in the paper):
- Same dependence parametrisation: 9-point operators, intrinsic field + separate constant mode, kappa1 on B1,
  sigma_e^2 = 0.
- Refitted by ML on the thinned residuals on the 54 x 41 reflecting-boundary lattice.
- B1 is defined by the same physical wavelengths as in the paper, not the same w threshold: on a grid thinned by 2,
  w for a given wavelength is about 4 times larger. The exact mapping is computed from the eigenvalue formula and
  recorded in the log.
- Scored on the 1107 study nodes.

M2, separable SPDE (INLA):
- r_t(s) = xi_t(s) + eps_t(s).
- xi_t = rho xi_{t-1} + omega_t, with omega_t a Matern field (alpha = 2, SPDE) and eps_t iid N(0, sigma_eps^2).
- Coordinates: local equirectangular projection in km (x = lon * 111.32 * cos(48.5 deg), y = lat * 110.57).
- Mesh: fmesher, all 2214 thinned nodes inside the inner boundary; cutoff = 0.5 x spacing, outer max.edge = 5 x spacing,
  outer extension = 1/3 of the domain width. Inner max.edge is the finest of {1, 1.5, 2} x spacing that passes the
  resource pilot in section 9. The pilot measures time and memory only and never looks at scores, so this rule is fixed
  before any result is seen. The chosen value and the vertex count are recorded.
- INLA settings: control.inla(strategy = "gaussian", int.strategy = "eb"), because only the hyperparameter mode is used
  (section 4); num.threads = "8:1"; default sparse solver, because PARDISO is not available on the machine.
- Fitted on all 2214 thinned nodes, the same nodes M1 uses, so neither model sees more data.
- Priors:
  - PC prior on range, P(range < 50 km) = 0.05.
  - PC prior on marginal sd, P(sigma > 3 s_r) = 0.01, where s_r = sd of the training residuals.
  - pc.cor1 on rho, P(rho > 0) = 0.9.
  - PC prior on the nugget sd, P(sigma_eps > s_r) = 0.01.
- Hyperparameters fixed at their posterior mode for forecasting (plug-in, as STAR uses its ML estimates).

M3, site AR(1): reference, exactly as in the paper.

## 4. Forecasts
One-step-ahead, conditional on the concurrent covariates (as in the paper), for every day of 2024 and 2025.
- M1: as in the paper.
- M2: exact Kalman filter in mesh space. The state xi_t lives on the mesh vertices, the observation is
  r_t = A xi_t + eps_t, and the filter is initialised at the stationary distribution on 2024-01-01 using the 2023 data.
  The predictive distribution of r_{t+1} given r_{1..t} is Gaussian with a full covariance.
- Parameters are not re-estimated during the test years (same as STAR).

## 5. Scores and tests
- Primary: mean CRPS over the 1107 study nodes and the days of 2025.
- Secondary:
  - RMSE.
  - Joint log score of the 1107-dimensional predictive.
  - Coverage of the 90% intervals.
  - Mean z^2 by distance to the study-domain edge (as Fig. 6).
  - Wall time and peak memory of fitting and of forecasting, on the same machine.
- Tests, as in the paper: Diebold-Mariano on the daily CRPS differences (Bartlett HAC, L = 7/30/90, Harvey
  correction) and the circular block bootstrap (30-day blocks, B = 19999).
- Holm correction over 2 tests: M1 vs M2 in 2024, and M1 vs M2 in 2025.

## 6. Decision rule and wording (fixed now)
- STAR significantly better in 2025 at all three L: "On this subset, frequency-dependent STAR dependence forecast
  better than the separable SPDE model."
- Otherwise, if neither model is significantly better: "The two dependence models forecast comparably on this subset;
  STAR's advantage is computational."
- SPDE significantly better in 2025 at all three L: reported as such in the abstract and conclusion. The main model is
  not changed, and the discussion states that separable SPDE is the better dependence model for one-step forecasting
  at this resolution.
- 2024 is reported in every case but is never the basis of a claim.
- Limitations stated in the paper whatever the outcome:
  - thinned grid, one training year;
  - plug-in hyperparameters;
  - only one competitor class;
  - the mean is held fixed, so INLA's joint estimation of beta is not used.

## 7. Placement in the paper
- Main text: model definition (about 0.5 page), one results table (M1, M2, M3 x 2024/2025), one interpretation
  paragraph.
- Supplement: mesh figure, Fig. 6-type z^2 profile for both models, INLA settings, mesh sensitivity.
- The future-work item "SPDE models" is shortened accordingly.

## 8. Sensitivity (reported, not used for claims)
One finer mesh than the one chosen in section 9 (next value down in the list, or 0.75 x spacing), if it is feasible in memory. Only the M2 vs M1 CRPS difference is
reported.

## 9. Where it runs, and the resource pilot
Machine: the supervisor's PC.
- Windows, R 4.5.3, INLA 25.10.19, fmesher 0.8.0.
- Intel Core Ultra 5 225U, 12 physical cores, 15.5 GB RAM.
- No PARDISO.

Division of work:
- PC: the INLA fit of M2 only. The script saves the hyperparameter mode, the mesh matrices (C, G, A) and the timing
  and memory.
- Workspace: everything else (residual thinning, M1, M3, the Kalman filter for M2, all scores). The Kalman filter
  needs only the saved mesh matrices and hyperparameters.

Resource pilot (before the real fit; scores are never computed in the pilot):
- Fit M2 on the first 60 days of 2023 with each candidate inner max.edge, coarsest first.
- Record wall time and peak memory, and extrapolate linearly in the number of days to 365.
- Choose the finest mesh whose extrapolated peak memory is below 11 GB and whose time is below 8 hours.
- If none passes: shorten the training window for BOTH M1 and M2 to the last 183 consecutive days of 2023, with the
  coarsest mesh, and record this as a deviation. Days are not thinned, because that would turn the daily AR(1) into a
  lag-2 process.

## 10. Deviations (reconstructed from the paper; the original list is lost)
- Training window (deviation D4 in the original list). The resource pilot (Section 9) showed that INLA could not be fitted
  to a full year on the PC (60-day fit: 2.9 h and 12.7 GB with inner max.edge = 2 x spacing, 1912 mesh vertices;
  linear extrapolation to 365 days: about 77 GB). All three models were therefore trained on the same FIRST 60 days of
  2023 (1 January - 1 March), instead of 2023 or the last 183 days. Recorded before any score was computed.
- Mesh: inner max.edge = 2 x spacing (the coarsest candidate), 1912 vertices.
- The secondary STAR fit (Section 2) used the whole of 2023 on the thinned grid (context only, no test).
- Hyperparameter mode: the exported mode is that of INLA's final automatic rerun of the winter fit; the forecasts were
  also recomputed with the mode of another run (paper: difference unchanged to four decimal places).
- The other recorded deviations (D1-D3) cannot be recovered and are not listed.

Implementation notes of the reconstructed code (2026-12-23; scripts/spde_*.R, R/spde_*.R):
- B1 on the thinned lattice: {j : 0 < w_j / 4 < 0.05} (41 modes), which reproduces the original STAR scores.
- Kalman filter: started at the stationary distribution on 2023-01-01 and run through 2023 into the test years; the
  filter covariance converges after about 40 days, long before 2024.
- Joint log score on the deviance scale (-2 log density per node; half of it in nats).
- Mean z^2 by distance to the study-region edge, capped at 8 thinned nodes (= 16 full-lattice nodes, as Fig. 6).
