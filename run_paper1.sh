#!/usr/bin/env bash
## run_paper1.sh -- order of all steps behind Paper1_v2 (buffered domain, seven-band main analysis, test years
## 2024-2025). Run from the repository root. Times are rough (2 cores, 8 GB). Long steps are restartable.
## The CDS token is read with ecmwfr::wf_get_key(); store it once with ecmwfr::wf_set_key() -- never in a file here.
set -euo pipefail
STEP=${1:-check}   # data | stats | fits | chains | uncert | eval | test2025 | checks | spde | figures | check
R="Rscript scripts/run_buf15.R"      # sets DOMAIN_TAG = "buf15"
if [[ $STEP == data ]]; then          # hours; network
  Rscript -e 'source("scripts/domain_buf15.R"); YEARS <- 2019:2025; source("scripts/download_era5_arco.R")'
  Rscript -e 'source("scripts/domain_buf15.R"); YEARS <- 2019:2025; VARS <- c("snow_depth","volumetric_soil_water_layer_1"); source("scripts/download_era5_hourly.R")'
  Rscript -e 'source("scripts/domain_buf15_crop.R"); YEARS <- 2019:2025; source("scripts/era5_hourly_to_daily.R")'
fi
if [[ $STEP == stats ]]; then $R scripts/star_my_stats.R cspl 8 2019 2023; fi            # ~12 min
if [[ $STEP == fits ]]; then                                                             # ~1-2 h each K
  for K in 1 5; do $R scripts/star_fe_buf.R - $K; BUF_K=$K $R scripts/star_buf_se.R; done
  $R scripts/star_buf_finebands.R 5; for K in 1 5; do $R scripts/star_buf_qd1.R $K; done
  for K in 1 5; do BUF_K=$K $R scripts/star_buf_decomp.R; done; BUF_K=5 DECOMP_B1SPLIT=2 $R scripts/star_buf_decomp.R
  $R scripts/star_buf_exog.R; BUF_K=5 $R scripts/star_buf_innov_acf.R
  $R scripts/star_buf_sige_profile.R; $R scripts/star_buf_sige_multistart.R
fi
if [[ $STEP == chains ]]; then
  BUF_K=5 $R scripts/star_buf_reschain.R 100000 50000 int                              # ~6 min
  $R scripts/star_buf_reschain.R 100000 50000 int; $R scripts/star_buf_reschain.R 100000 50000
  Rscript scripts/run_buf_chains.R; Rscript scripts/star_buf_chain_summary.R              # joint model, 4 x ~3 h
fi
if [[ $STEP == uncert ]]; then         # main model (Sect. 3.1, 5.4, Table 6 col. 3): needs results of 'fits' and 'chains'
  BUF_K=5 $R scripts/star_buf_multistart.R           # 20 dispersed ML starts + 4 overdispersed chains, ~10 min
  BUF_K=5 $R scripts/star_buf_dkcov.R                # full Driscoll-Kraay covariance of the 190 coefficients, ~5 min, needs data/
  BUF_K=5 $R scripts/star_buf_propagate.R            # first-stage propagation, 2 x 200 ML refits, ~10 min
  BUF_K=5 $R scripts/propriety_constants.R           # data conditions (D1), (D2) of the propriety result, ~5 min
fi
if [[ $STEP == eval ]]; then
  for K in 1 5; do BUF_K=$K $R scripts/star_buf_eval.R; done; Rscript scripts/cbb_size_sim.R
  Rscript scripts/sim_twostage.R 100 2; Rscript scripts/star_benchmark_p.R
fi
if [[ $STEP == test2025 ]]; then
  for K in 1 5; do BUF_K=$K $R scripts/star_buf_score_years.R; done; Rscript scripts/star_buf_test2025.R
fi
if [[ $STEP == spde ]]; then           # pre-registered STAR vs separable INLA-SPDE comparison (results_check/PREREG_SPDE_2026-12-18.md)
  BUF_K=5 $R scripts/spde_prep_thin.R               # thinned main-model residuals (results_spde/resid_thin.rds, inla_input_2023.rds)
  $R scripts/spde_star_thin.R                       # M1 (STAR) and M3 (site AR(1)), 60-day window (deviation D4)
  ## M2 needs R-INLA and ~13 GB of memory; it was run on another machine:
  ##   SPDE_MODE <- "pilot"; SPDE_PILOT_ME <- 2; source("scripts/spde_inla_fit.R")   (~3 h; INLA mode in its log)
  ##   source("scripts/spde_export_mesh.R")         (results_spde/spde_mesh_export.rds, tracked)
  $R scripts/spde_score.R; $R scripts/spde_sensitivity_mode.R; $R scripts/spde_exploratory.R
  Rscript tests/test_spde_kalman.R
  ## exploratory seasonal extension E1 (results_check/PREREG_SPDE_2026-12-19_seasonal.md)
  Rscript scripts/spde_seasonal_star.R               # M1, M3 on the four 60-day windows
  ##   SPDE on the spring/summer/autumn windows (R-INLA, ~13 GB, ~3 h each; run on another machine):
  ##   source("scripts/spde_inla_seasonal.R")          (results_spde/inla_win_<window>.rds and .log, tracked)
  Rscript scripts/spde_seasonal_score.R
fi
if [[ $STEP == checks ]]; then         # pre-declared checks (results_check/PREREG_2026-12-17.md), ~25 min
  Rscript scripts/crop_buf15_to_study.R
  Rscript -e 'DOMAIN_TAG <- "buf15orig"; commandArgs <- function(trailingOnly = FALSE) if (trailingOnly) c("cspl", "8") else base::commandArgs(FALSE); source("scripts/star_my_stats.R")'
  for v in "buf15 1" "buf15orig 1" "buf15 2"; do set -- $v; VAR_TAG=$1 VAR_B1SPLIT=$2 Rscript scripts/star_variant_score.R; done
  Rscript scripts/check_variants_tests.R
fi
if [[ $STEP == figures ]]; then
  BUF_K=5 $R scripts/paper_figures_buf.R; BUF_K=5 Rscript scripts/paper_fig06_buf.R
  Rscript scripts/paper_fig07_coef.R; Rscript scripts/paper_tab_beta_full.R; Rscript scripts/paper_figures.R
fi
if [[ $STEP == check ]]; then Rscript tests/test_suffstat.R; Rscript scripts/audit_numbers_buf.R; fi
