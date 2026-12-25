## =============================================================================
## domain_buf15_crop.R -- (2026-12-10) buffered domain with the three westernmost columns removed:
## 2.00-28.75 E, 38.25-58.75 N -> 108 x 83 = 8964 cells; west buffer 12 cells, other sides 15.
## Reason: one ARCO chunk of v10 (1.25-1.75 E, 38.25-38.75 N, 2019-2021) cannot be read from the store
## (data/raw_arco_buf15/arco_log.txt, 2026-12-10). v10 is downloaded again for the cropped domain into its own folder;
## all other variables (already downloaded for 1.25-28.75 E) are cropped when the daily files are built.
##
## Usage (R console, project root):
##   source("scripts/domain_buf15_crop.R"); ARCO_VARS <- "v10"; ARCO_DIR <- "data/raw_arco_buf15_v10"
##     LON_RANGE <- c(2.00, 28.75); source("scripts/download_era5_arco.R")             # v10 only, ~1 hour
##   source("scripts/domain_buf15_crop.R"); source("scripts/era5_hourly_to_daily.R")   # after the CDS download has finished
## =============================================================================
source("scripts/domain_buf15.R")
ARCO_DIR <- c("data/raw_arco_buf15", "data/raw_arco_buf15_v10")   # daily ARCO files are looked up in both folders
LON_KEEP <- c(2.00, 28.75)
message("cropped to lon 2.00-28.75 (108 x 83 cells)")
