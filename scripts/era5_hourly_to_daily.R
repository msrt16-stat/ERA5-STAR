## =============================================================================
## era5_hourly_to_daily.R -- daily means from the hourly ERA5 files of download_era5_hourly.R, written in the
## same layout as data/era5_europe_2023_full_all_vars.rds (one .rds per year), plus a comparison with the
## existing 2023 file.
##
## DEFINITION OF THE DAILY MEAN (UTC day D) -- state this in the paper's data section:
##   * instantaneous variables (temperatures, wind, pressures, cloud cover, snow depth, soil water):
##     mean of the 24 values at 00:00, 01:00, ..., 23:00 UTC of day D;
##   * accumulated variables (total_precipitation, surface_solar_radiation_downwards): in ERA5 hourly data
##     the value stamped t is the accumulation over the hour ending at t, so day D is covered by the values
##     stamped 01:00 ... 23:00 of D and 00:00 of D+1; their mean is the mean hourly accumulation
##     (x 24 = daily total). Units are kept as in the CDS files (m and J m^-2 per hour), as in the 2023 file.
##     For the very last day of the series, 00:00 of the following day is used if that month was
##     downloaded; otherwise the mean of the 23 available values is used and a warning is printed.
## Static fields: elevation_m = geopotential / 9.80665, land_sea_mask, from data/raw/era5_static.nc.
##
## USAGE (inside R, working directory = repository root)
##   install.packages("ncdf4")          # once
##   YEARS <- 2023; source("scripts/era5_hourly_to_daily.R")         # converts and compares with the old file
##   SAMPLE <- "h6"; YEARS <- 2019:2024; source(...)                # old-file definition (6-hourly)
##   YEARS <- 2019:2024; source("scripts/era5_hourly_to_daily.R")
## Output: data/era5_europe_<year>_daily_<SAMPLE>.rds and data/era5_daily_build_log.txt
## Memory: one variable-month at a time (about 25 MB); the daily result for one year is about 150 MB.
## =============================================================================
suppressPackageStartupMessages(library(ncdf4))
years <- if (exists("YEARS", envir = globalenv())) get("YEARS", envir = globalenv()) else 2019:2024
getg <- function(nm, def) if (exists(nm, envir = globalenv())) get(nm, envir = globalenv()) else def
IN <- getg("HOURLY_DIRS", c("data/raw_hourly2", "data/raw_hourly"))   # snow/soil-only downloads first, then 12-variable months
ARCO <- getg("ARCO_DIR", "data/raw_arco")                         # daily means of 10 variables from scripts/download_era5_arco.R
LOGF <- "data/era5_daily_build_log.txt"
## SAMPLE = "h24": mean of all 24 hourly values (accumulated variables shifted one hour, see above);  DEFAULT
## SAMPLE = "h6" : mean of the values stamped 00, 06, 12, 18 UTC of day D, for ALL variables, no shift.
##                 This reproduces exactly how data/era5_europe_2023_full_all_vars.rds was built (CDS daily
##                 statistics, daily_mean, frequency 6_hourly, UTC): checked on January 2023, cor = 1.00000
##                 for t2m, msl, ssrd, tp, tcc (2026-12-02).
SAMPLE <- if (exists("SAMPLE", envir = globalenv())) get("SAMPLE", envir = globalenv()) else "h24"
stopifnot(SAMPLE %in% c("h24", "h6"))

## CDS short name -> column name of the existing .rds; accumulated variables flagged
VMAP <- c(t2m = "2m_temperature", d2m = "2m_dewpoint_temperature", u10 = "10m_u_component_of_wind",
          v10 = "10m_v_component_of_wind", msl = "mean_sea_level_pressure", sp = "surface_pressure",
          skt = "skin_temperature", sd = "snow_depth", ssrd = "surface_solar_radiation_downwards",
          tcc = "total_cloud_cover", tp = "total_precipitation", swvl1 = "volumetric_soil_water_layer_1")
ACCUM <- c("ssrd", "tp")
logit <- function(...) { s <- paste0(...); message(s); cat(s, "\n", file = LOGF, append = TRUE) }

## time axis of a NetCDF file, as POSIXct UTC ("<unit> since <origin>")
nc_time <- function(nc) {
  tn <- intersect(c("valid_time", "time"), names(nc$dim))[1]
  u  <- nc$dim[[tn]]$units; v <- nc$dim[[tn]]$vals
  unit <- sub(" since.*", "", u); org <- sub(".*since ", "", u)
  mult <- c(seconds = 1, minutes = 60, hours = 3600, days = 86400)[[unit]]
  as.POSIXct(org, tz = "UTC", tryFormats = c("%Y-%m-%d %H:%M:%S", "%Y-%m-%dT%H:%M:%S", "%Y-%m-%d %H:%M", "%Y-%m-%d")) + v * mult
}
## one variable of one month -> list(arr = [lon, lat, time], lon, lat, time); NULL if the month is missing
read_var <- function(y, m, v) {
  ## the month may sit in a single-month folder (YYYY_MM) or in a multi-month one (YYYY_MM-MM)
  cand <- unlist(lapply(IN[dir.exists(IN)], list.dirs, recursive = FALSE))
  cand <- cand[file.exists(file.path(cand, ".done")) & startsWith(basename(cand), paste0(y, "_"))]
  hit  <- vapply(sub("^\\d{4}_", "", basename(cand)), function(s) { r <- as.integer(strsplit(s, "-")[[1]]); m >= r[1] && m <= r[length(r)] }, TRUE)
  if (!any(hit)) return(NULL)
  dir <- cand[hit][1]
  for (f in list.files(dir, pattern = "\\.nc$", full.names = TRUE)) {
    nc <- nc_open(f)
    if (v %in% names(nc$var)) {
      a  <- ncvar_get(nc, v, collapse_degen = FALSE)
      dn <- vapply(nc$var[[v]]$dim, function(d) d$name, "")
      lon <- as.vector(ncvar_get(nc, "longitude")); lat <- as.vector(ncvar_get(nc, "latitude")); tm <- nc_time(nc)
      nc_close(nc)
      tn <- intersect(c("valid_time", "time"), dn)[1]
      extra <- setdiff(dn, c("longitude", "latitude", tn))     # e.g. expver / number: merge by first non-NA
      a <- aperm(a, match(c("longitude", "latitude", tn, extra), dn))
      if (length(extra)) { d <- dim(a); a <- array(a, c(d[1:3], prod(d[-(1:3)])))
        b <- a[, , , 1]; for (k in seq_len(dim(a)[4])[-1]) { i <- is.na(b); b[i] <- a[, , , k][i] }; a <- b }
      ot <- order(tm); ot <- ot[format(tm[ot], "%Y-%m", tz = "UTC") == sprintf("%d-%02d", y, m)]   # this month only
      o1 <- order(lon); o2 <- order(lat)
      return(list(arr = a[o1, o2, ot, drop = FALSE], lon = lon[o1], lat = lat[o2], time = tm[ot]))
    }
    nc_close(nc)
  }
  stop(sprintf("variable %s not found in %s", v, dir), call. = FALSE)
}
## daily means of one variable for one month: [lon, lat, ndays]
daily_month <- function(y, m, v) {
  r <- read_var(y, m, v); if (is.null(r)) stop(sprintf("month %d-%02d not downloaded", y, m), call. = FALSE)
  a <- r$arr; tm <- r$time
  hrs <- as.integer(format(tm, "%H", tz = "UTC")); stopifnot(hrs[1] == 0, length(tm) %% 24 == 0, all(diff(as.numeric(tm)) == 3600))
  nd <- length(tm) / 24
  if (SAMPLE == "h6") {                                   # old-file definition: stamps 00, 06, 12, 18 of day D
    d <- dim(a); a <- array(a, c(d[1], d[2], 24, nd))[, , c(1, 7, 13, 19), , drop = FALSE]
    out <- colMeans(aperm(a, c(3, 1, 2, 4)), dims = 1)
    return(list(arr = out, lon = r$lon, lat = r$lat, dates = as.Date(tm[seq(1, length(tm), by = 24)])))
  }
  if (v %in% ACCUM) {                                     # day D = values stamped 01..23 of D and 00 of D+1
    ny <- if (m == 12) y + 1 else y; nm <- if (m == 12) 1 else m + 1
    nxt <- tryCatch(read_var(ny, nm, v), error = function(e) NULL)
    first_next <- if (!is.null(nxt)) nxt$arr[, , 1, drop = FALSE] else NULL
    a <- a[, , -1, drop = FALSE]
    if (is.null(first_next)) {
      logit(sprintf("  WARNING %s %d-%02d: next month not available; last day uses 23 hourly values", v, y, m))
      a <- abind_t(a, array(NA_real_, c(dim(a)[1:2], 1)))
    } else a <- abind_t(a, first_next)
  }
  d <- dim(a); a <- array(a, c(d[1], d[2], 24, nd))
  out <- colMeans(aperm(a, c(3, 1, 2, 4)), dims = 1, na.rm = TRUE)   # mean over the 24 hours -> [lon, lat, nd]
  list(arr = out, lon = r$lon, lat = r$lat, dates = as.Date(tm[seq(1, length(tm), by = 24)]))
}
abind_t <- function(a, b) { d <- dim(a); array(c(a, b), c(d[1], d[2], d[3] + dim(b)[3])) }

## static fields
st <- nc_open(getg("STATIC_FILE", "data/raw/era5_static.nc"))
s_lon <- as.vector(ncvar_get(st, "longitude")); s_lat <- as.vector(ncvar_get(st, "latitude"))
z   <- ncvar_get(st, "z"); lsm <- ncvar_get(st, "lsm"); nc_close(st)
z   <- array(z, c(length(s_lon), length(s_lat))); lsm <- array(lsm, c(length(s_lon), length(s_lat)))
z   <- z[order(s_lon), order(s_lat)]; lsm <- lsm[order(s_lon), order(s_lat)]; s_lon <- sort(s_lon); s_lat <- sort(s_lat)
## optional longitude crop (LON_KEEP = c(west, east)), applied to every variable and to the static fields
LON_KEEP <- getg("LON_KEEP", NULL)
crop_part <- function(p) { if (is.null(LON_KEEP) || is.null(p)) return(p); i <- which(p$lon >= LON_KEEP[1] - 1e-6 & p$lon <= LON_KEEP[2] + 1e-6)
  p$arr <- p$arr[i, , , drop = FALSE]; p$lon <- p$lon[i]; p }
if (!is.null(LON_KEEP)) { i <- which(s_lon >= LON_KEEP[1] - 1e-6 & s_lon <= LON_KEEP[2] + 1e-6); z <- z[i, , drop = FALSE]; lsm <- lsm[i, , drop = FALSE]; s_lon <- s_lon[i] }

for (y in years) {
  logit(sprintf("== %d  (%s)", y, format(Sys.time())))
  cols <- list(); lon <- lat <- dates <- NULL
  for (v in names(VMAP)) {
    fa <- list.files(ARCO, pattern = sprintf("^daily_%s_\\d{4}-\\d{4}\\.rds$", v), full.names = TRUE)
    rg <- lapply(regmatches(basename(fa), regexpr("\\d{4}-\\d{4}", basename(fa))), function(z) as.integer(strsplit(z, "-")[[1]]))
    fa <- fa[vapply(rg, function(z) y >= z[1] && y <= z[2], TRUE)][1]  # an ARCO file covering year y, if any
    if (SAMPLE == "h24" && !is.na(fa)) {             # ARCO daily means (same 24-hour rule), cut to year y
      A <- readRDS(fa); keep <- format(A$dates, "%Y") == as.character(y)
      parts <- list(list(arr = A$arr[, , keep, drop = FALSE], lon = A$lon, lat = A$lat, dates = A$dates[keep]))
      logit(sprintf("  %s from ARCO", v))
    } else parts <- lapply(1:12, function(m) daily_month(y, m, v))
    parts <- lapply(parts, crop_part)
    if (is.null(lon)) { lon <- parts[[1]]$lon; lat <- parts[[1]]$lat; dates <- do.call(c, lapply(parts, `[[`, "dates"))
      stopifnot(isTRUE(all.equal(lon, s_lon)), isTRUE(all.equal(lat, s_lat))) }
    arr <- array(unlist(lapply(parts, `[[`, "arr")), c(length(lon), length(lat), length(dates)))
    cols[[VMAP[[v]]]] <- arr
    logit(sprintf("  %-34s mean %.4g  NA %d", VMAP[[v]], mean(arr, na.rm = TRUE), sum(is.na(arr))))
  }
  ## long format, rows ordered by x, then y, then date (as in the 2023 file)
  g <- expand.grid(date_i = seq_along(dates), y_i = seq_along(lat), x_i = seq_along(lon))
  idx <- cbind(g$x_i, g$y_i, g$date_i)
  d <- data.frame(x = lon[g$x_i], y = lat[g$y_i], datetime = as.POSIXct(dates[g$date_i], tz = "UTC"))
  for (nm in VMAP) d[[nm]] <- cols[[nm]][idx]
  d$temp_C <- d[["2m_temperature"]] - 273.15
  d$date <- dates[g$date_i]
  d$hour <- if (SAMPLE == "h24") "mean_00-23" else "mean_00-06-12-18"
  d$elevation_m   <- (z / 9.80665)[cbind(g$x_i, g$y_i)]
  d$land_sea_mask <- lsm[cbind(g$x_i, g$y_i)]
  f <- sprintf("data/era5_%s_%d_daily_%s.rds", getg("DOMAIN_TAG", "europe"), y, SAMPLE); saveRDS(d, f)
  logit(sprintf("  wrote %s: %d rows x %d columns, %d days, grid %d x %d, MD5 %s", f, nrow(d), ncol(d), length(dates),
                length(lon), length(lat), unname(tools::md5sum(f))))

  ## comparison with the existing 2023 file
  if (y == 2023 && getg("DOMAIN_TAG", "europe") == "europe" && file.exists("data/era5_europe_2023_full_all_vars.rds")) {
    old <- as.data.frame(readRDS("data/era5_europe_2023_full_all_vars.rds"))
    key_o <- paste(old$x, old$y, old$date); key_n <- paste(d$x, d$y, d$date)
    mt <- match(key_o, key_n); logit(sprintf("  comparison with the old 2023 file: %d of %d rows matched", sum(!is.na(mt)), nrow(old)))
    for (nm in c(unname(VMAP), "elevation_m", "land_sea_mask")) {
      a <- old[[nm]]; b <- d[[nm]][mt]; ok <- !is.na(a) & !is.na(b)
      logit(sprintf("  %-34s cor %.6f  mean|diff| %.4g  max|diff| %.4g  ratio of means %.4f", nm,
                    suppressWarnings(cor(a[ok], b[ok])), mean(abs(a[ok] - b[ok])), max(abs(a[ok] - b[ok])), mean(b[ok]) / mean(a[ok])))
    }
    logit("  -> cor ~ 1 and mean|diff| ~ 0 for every variable means the old file was built the same way;")
    logit("     otherwise the years cannot be mixed with the old file: use the new 2023 file for all analyses.")
  }
}
