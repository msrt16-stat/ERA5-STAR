## =============================================================================
## domain_buf15.R -- (2026-12-09) settings for the BUFFERED domain: the original Paper1 domain
## (5-25 E, 42-55 N, 81 x 53 cells) extended by 15 cells (3.75 deg) on every side:
## 1.25-28.75 E, 38.25-58.75 N, 0.25 deg -> 111 x 83 = 9213 cells. The model is fitted on the buffered lattice and
## evaluated on the original 81 x 53 cells only (reflecting-boundary edge effects reach ~8 cells; see
## paper/build/review_independent.md, M1). Old files are untouched: everything goes to *_buf15 paths.
##
## Usage (R console, project root), one step after the other:
##   source("scripts/domain_buf15.R"); source("scripts/download_era5_arco.R")        # 10 variables, ARCO store
##   source("scripts/domain_buf15.R"); VARS <- c("snow_depth", "volumetric_soil_water_layer_1")
##     MONTHS_PER_REQ <- 6; source("scripts/download_era5_hourly.R")                  # 2 variables + static, CDS
##   source("scripts/domain_buf15.R"); source("scripts/era5_hourly_to_daily.R")      # -> data/era5_buf15_<year>_daily_h24.rds
## =============================================================================
YEARS       <- 2019:2024
LAT_RANGE   <- c(38.25, 58.75); LON_RANGE <- c(1.25, 28.75)
AREA        <- c(58.75, 1.25, 38.25, 28.75)           # North, West, South, East (CDS order)
ARCO_DIR    <- "data/raw_arco_buf15"
OUT_DIR     <- "data/raw_hourly_buf15"
HOURLY_DIRS <- "data/raw_hourly_buf15"
STATIC_FILE <- "data/raw/era5_static_buf15.nc"
DOMAIN_TAG  <- "buf15"
message("domain buf15: lon ", paste(LON_RANGE, collapse = "-"), ", lat ", paste(LAT_RANGE, collapse = "-"),
        " (", length(seq(LON_RANGE[1], LON_RANGE[2], 0.25)), " x ", length(seq(LAT_RANGE[1], LAT_RANGE[2], 0.25)), " cells)")
