# Extension E1 of the STAR vs separable SPDE comparison: seasonal robustness (2026-12-19)

Status: written and committed BEFORE any of the three new INLA fits was run and before any score for the new windows
was computed. The confirmatory comparison (PREREG_SPDE_2026-12-18.md with deviations D1-D4) is closed and unchanged;
this extension is EXPLORATORY (not part of the original pre-registration) and will be reported as such.

Motivation (supervisor, 2026-12-19): the confirmatory comparison trained all models on one winter window
(2023-01-01..03-01). A reviewer may ask whether the result is specific to winter.

## Design (identical to D4 except for the training window)
- Windows (all 60 days of 2023, non-leap year; day-of-year indices):
  - W1 winter = days 1-60 (2023-01-01..03-01) -- the existing confirmatory fit, reused unchanged;
  - W2 spring = days 91-150 (2023-04-01..05-30);
  - W3 summer = days 182-241 (2023-07-01..08-29);
  - W4 autumn = days 274-333 (2023-10-01..11-29).
- Data: the thinned main-model residuals (results_spde/inla_input_2023.rds, resid_thin.rds), unchanged.
- In each window, all three models are trained on the same 60 days, with per-node means of that window removed:
  - M1 STAR: ML exactly as in spde_star_thin.R (same start values and optimiser);
  - M3 site AR(1): exactly as in spde_star_thin.R;
  - M2 separable SPDE: INLA exactly as in spde_inla_fit.R (same mesh, inner max.edge 2 x h, 1912 vertices; same PC
    priors, with s_r computed from the window as before; strategy "gaussian", int.strategy "eb", cmin = 0,
    12 threads); hyperparameter MODE of the converged fit used as plug-in.
- Forecasts: one-step, fixed parameters, scored on the 1107 study nodes for 2024 and 2025. STAR and site AR(1)
  filters continue from the last day of 2023; the SPDE Kalman filter (R/spde_kalman.R) runs through all of 2023.
  Same as D4.

## Criteria and reporting rule (fixed now)
- Primary quantity per window: 2025 mean CRPS difference STAR - SPDE (relative to SPDE), with Diebold-Mariano tests
  (Bartlett HAC, L = 7, 30, 90) and the circular block bootstrap (block 30, B = 19999, seed 1).
- Multiplicity: Holm over the four windows, separately for each L (2025 only).
- Summary statement allowed in the paper:
  - "the advantage of STAR holds in all four seasons" ONLY if in every window the 2025 CRPS of STAR is lower AND the
    Holm-adjusted DM p-value is < 0.05 at all three L;
  - otherwise the result is reported window by window (e.g. "STAR better in k of 4 windows, SPDE better in ..."),
    including any window where SPDE is better or the difference is not significant.
- Secondary (descriptive, no decision): 2024 CRPS, RMSE, 90% coverage, joint log score per node, for all windows.
- All four windows are reported whatever the outcome. Absolute CRPS values are not compared across windows (the
  per-node means differ by window); only within-window differences are interpreted.

## Resource rule
- If an INLA fit fails after INLA's own automatic reruns, it is rerun once unchanged. If it fails again, that window
  is reported as "not completed" with the INLA log; no model change is made to obtain a result.
- Expected cost on the PC: about 3 h and 12-13 GB per window (the clean winter run), 9 h or more in total.

## Code
- PC: scripts/spde_inla_seasonal.R (one INLA fit per window; writes results_spde/inla_win_<name>.rds and .log).
- Workspace: scripts/spde_seasonal_star.R (M1, M3 per window), scripts/spde_seasonal_score.R (scores and tests).
  The scoring code is checked by reproducing the published W1 numbers before the new windows are scored.

## Outcome (appended 2026-12-20, after scoring; nothing above was changed)
- All three INLA fits converged at the first attempt (161, 213, 208 min; peak about 12.5 GB).
- Scoring code reproduced the published winter numbers before the new windows were scored.
- Rule NOT met: 2025 CRPS STAR - SPDE relative: winter -1.2% (p_Holm 2e-6 at L=30), spring +0.5% (0.27),
  summer +1.1% (0.27), autumn +1.6% (2e-5). Summary: "STAR significantly better in 1 of 4 (winter); SPDE
  significantly better in 1 (autumn)". Joint log score: STAR better in every window and year (0.36 to 0.44 per node).
- Reported window by window in Sect. 5.7 (Table tab:spde_season), abstract and discussion revised accordingly.
