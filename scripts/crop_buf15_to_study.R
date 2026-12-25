## =============================================================================
## crop_buf15_to_study.R -- (2026-12-17; reconstructed 2026-12-23) pre-declared check (1), net effect of the buffer:
## crops the daily buffered files (data/era5_buf15_<year>_daily_h24.rds, 108 x 83 cells, 2.00-28.75 E, 38.25-58.75 N)
## to the study region (5-25 E, 42-55 N: 81 x 53 = 4293 cells) and writes them under the tag "buf15orig"
## (data/era5_buf15orig_<year>_daily_h24.rds). Nothing else is changed (same variables, same daily means), so the
## cropped lattice sees exactly the data of the evaluation nodes, without a buffer.
## Usage: Rscript scripts/crop_buf15_to_study.R [years, default 2019:2025]
## =============================================================================
args <- commandArgs(trailingOnly = TRUE); yrs <- if (length(args)) as.integer(args) else 2019:2025
eps <- 1e-9
for (y in yrs) {
  fi <- sprintf("data/era5_buf15_%d_daily_h24.rds", y); fo <- sprintf("data/era5_buf15orig_%d_daily_h24.rds", y)
  d <- readRDS(fi); keep <- d$x >= 5 - eps & d$x <= 25 + eps & d$y >= 42 - eps & d$y <= 55 + eps
  o <- d[keep, , drop = FALSE]; rownames(o) <- NULL
  nx <- length(unique(o$x)); ny <- length(unique(o$y)); nd <- length(unique(o$date))
  stopifnot(nx == 81, ny == 53, nrow(o) == nx * ny * nd, !anyNA(o$temp_C))
  saveRDS(o, fo); cat(sprintf("%d: %d x %d cells, %d days -> %s\n", y, nx, ny, nd, fo)); rm(d, o); invisible(gc())
}
