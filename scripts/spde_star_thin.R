## spde_star_thin.R -- (2026-12-18; reconstructed 2026-12-23) M1 and M3 for the confirmatory STAR vs SPDE comparison:
## the first 60 days of 2023 (deviation D4) and, secondary, STAR on the whole of 2023. Same code as the seasonal
## extension (scripts/spde_seasonal_star.R). Output: results_spde/star_thin_winter.rds, star_thin_year2023.rds
commandArgs <- function(trailingOnly = FALSE) if (trailingOnly) c("winter", "year2023") else base::commandArgs(FALSE)
source("scripts/spde_seasonal_star.R")
