## =============================================================================
## download_era5_arco.R -- daily 24-hour means of 10 ERA5 single-level variables for the Paper1 domain, read
## directly from the ECMWF ARCO Zarr store (no CDS queue), through GDAL's Zarr driver.
##
## Store   : https://arco.datastores.ecmwf.int/cadl-arco-geo-002/arco/reanalysis_era5_single_levels/sfc/geoChunked.zarr
##           ("geo-chunked": chunks of 67,584 hours x 4 x 4 grid points; global 0.25 deg grid, latitude decreasing,
##           longitude 0..359.75; time = valid time, hourly). Authentication: CDS personal access token.
## Variables: t2m d2m u10 v10 msl sp skt ssrd tcc tp. NOT in the store: snow depth (sd) and volumetric soil
##           water layer 1 (swvl1) -> scripts/download_era5_hourly.R with VARS <- c("snow_depth",
##           "volumetric_soil_water_layer_1"), OUT_DIR <- "data/raw_hourly2", MONTHS_PER_REQ <- 6.
## Daily rule (identical to era5_hourly_to_daily.R, SAMPLE = "h24"):
##   instantaneous: mean of 00..23 UTC of day D;  accumulated (ssrd, tp): mean of the values stamped 01..23 of D
##   and 00 of D+1 (value stamped t = accumulation over the hour ending at t).
## Method  : for each variable, each band of 4 latitude rows (one chunk row) and each segment of <= 3 years, gdalmdimtranslate cuts the
##           full period (all hours of YEARS plus 00 UTC of the following 1 January) to a temporary local NetCDF
##           file; daily means are computed in R and the temporary file is deleted. Every remote chunk is therefore
##           fetched once. Rough download volume: ~0.5-1.5 GB per variable (compressed chunks; estimate).
## Check   : if data/raw_hourly/2023_01 (hourly CDS download, January 2023) exists, the ARCO hourly values of
##           January 2023 are compared with it for every band; the maximum absolute difference is logged and
##           should be ~0 (same ERA5 data, float32).
## Output  : data/raw_arco/daily_<var>_<firstyear>-<lastyear>.rds  list(arr = [lon, lat, day], lon, lat (ascending), dates)
##           data/raw_arco/parts/  (per-band results, for resuming), data/raw_arco/arco_log.txt
## USAGE (inside R, working directory = repository root; needs sf, ncdf4, ecmwfr with the key set)
##   YEARS <- 2019:2024; source("scripts/download_era5_arco.R")
## Resumable: rerunning skips finished bands. To limit to some variables: ARCO_VARS <- c("t2m", "tp").
## =============================================================================
suppressPackageStartupMessages({ library(sf); library(ncdf4) })
getg  <- function(nm, def) if (exists(nm, envir = globalenv())) get(nm, envir = globalenv()) else def
years <- getg("YEARS", 2019:2024)
VARS  <- getg("ARCO_VARS", c("t2m", "d2m", "u10", "v10", "msl", "sp", "skt", "ssrd", "tcc", "tp"))
ACCUM <- c("ssrd", "tp")
YR    <- sprintf("%d-%d", min(years), max(years))       # file tag, so a test run (e.g. 2023 only) never mixes with the full run
LAT <- getg("LAT_RANGE", c(42, 55)); LON <- getg("LON_RANGE", c(5, 25))   # domain; see scripts/domain_buf15.R
OUT <- getg("ARCO_DIR", "data/raw_arco"); PARTS <- file.path(OUT, "parts"); TMP <- file.path(OUT, "tmp")
for (d in c(OUT, PARTS, TMP)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
LOGF <- file.path(OUT, "arco_log.txt")
say <- function(...) { s <- paste0(format(Sys.time(), "%H:%M:%S "), ...); message(s); cat(s, "\n", file = LOGF, append = TRUE) }

## ---- GDAL access settings -------------------------------------------------------------------------
Sys.setenv(GDAL_HTTP_HEADERS = paste0("Authorization: Bearer ", ecmwfr::wf_get_key()),
           GDAL_HTTP_MAX_RETRY = "20", GDAL_HTTP_RETRY_DELAY = "30", GDAL_HTTP_TIMEOUT = "600",
           GDAL_DISABLE_READDIR_ON_OPEN = "EMPTY_DIR", CPL_VSIL_CURL_CHUNK_SIZE = "10485760")
SRC <- 'ZARR:"/vsicurl/https://arco.datastores.ecmwf.int/cadl-arco-geo-002/arco/reanalysis_era5_single_levels/sfc/geoChunked.zarr"'
cut_to_nc <- function(arrays, out) {          # arrays: character vector of gdalmdimtranslate -array specs
  if (file.exists(out)) unlink(out)
  opts <- c("-of", "netCDF", "-co", "FORMAT=NC4", as.vector(rbind("-array", arrays)))
  for (att in 1:5) {
    ok <- tryCatch({ sf::gdal_utils("mdimtranslate", SRC, out, options = opts, quiet = TRUE); file.exists(out) },
                   error = function(e) { say("  GDAL error (attempt ", att, "): ", substr(conditionMessage(e), 1, 150)); FALSE })
    if (ok) return(invisible(out))
    Sys.sleep(60 * c(1, 2, 5, 10, 20)[att])
  }
  stop("Could not read from the ARCO store after 5 attempts; rerun later (finished parts are kept).", call. = FALSE)
}
## read one variable from a NetCDF file as [lon, lat, time] (any dimension order on disk)
## (GDAL names the cut dimensions e.g. "subset_longitude_740_1_81"; coordinates are taken from the dimensions)
nc_arr <- function(f, v) {
  nc <- nc_open(f); on.exit(nc_close(nc))
  a  <- ncvar_get(nc, v, collapse_degen = FALSE); dims <- nc$var[[v]]$dim; dn <- vapply(dims, function(d) d$name, "")
  pick <- function(re) { i <- grep(re, dn, ignore.case = TRUE); if (length(i) == 1) i else NA_integer_ }
  p <- c(pick("lon"), pick("lat"), pick("time"))
  if (anyNA(p) || length(dim(a)) != length(dn))
    stop(sprintf("unexpected dimensions of '%s' in %s: [%s], array dims %s", v, basename(f),
                 paste(dn, collapse = ", "), paste(dim(a), collapse = "x")), call. = FALSE)
  extra <- setdiff(seq_along(dn), p)
  if (length(extra)) { if (any(dim(a)[extra] != 1)) stop("non-degenerate extra dimension(s): ", paste(dn[extra], collapse = ", "), call. = FALSE)
    a <- aperm(a, c(p, extra)); dim(a) <- dim(a)[1:3] } else a <- aperm(a, p)
  list(arr = a, lon = as.vector(dims[[p[1]]]$vals), lat = as.vector(dims[[p[2]]]$vals))
}
## ---- coordinates and index ranges -------------------------------------------------------------------
fc <- file.path(OUT, "coords.nc")
if (!file.exists(fc)) { say("reading coordinates"); cut_to_nc(c("name=latitude", "name=longitude", "name=time"), fc) }
nc <- nc_open(fc); lat <- as.vector(ncvar_get(nc, "latitude")); lon <- as.vector(ncvar_get(nc, "longitude"))
tsec <- as.vector(ncvar_get(nc, "time")); nc_close(nc)
tt <- as.POSIXct(tsec, origin = "1970-01-01", tz = "UTC")
stopifnot(format(min(tt), "%Y") >= "1940", format(max(tt), "%Y") <= "2030")   # time really is seconds since 1970
rows <- which(lat >= LAT[1] - 1e-6 & lat <= LAT[2] + 1e-6) - 1L          # 0-based indices for GDAL views
cols <- which(lon >= LON[1] - 1e-6 & lon <= LON[2] + 1e-6) - 1L
stopifnot(length(rows) == round(diff(LAT) / 0.25) + 1, length(cols) == round(diff(LON) / 0.25) + 1, all(diff(rows) == 1), all(diff(cols) == 1))
## time segments of at most 3 years (GDAL's netCDF writer is limited to 32,768 time steps per file);
## each segment runs from 00 UTC of its first 1 January to 00 UTC of the 1 January after its last year
ys <- sort(years); SEGS <- split(ys, ceiling(seq_along(ys) / 3))
seg_info <- lapply(SEGS, function(sy) {
  ts <- as.POSIXct(sprintf("%d-01-01 00:00:00", min(sy)), tz = "UTC"); te <- as.POSIXct(sprintf("%d-01-01 00:00:00", max(sy) + 1), tz = "UTC")
  i0 <- match(as.numeric(ts), as.numeric(tt)); i1 <- match(as.numeric(te), as.numeric(tt))
  if (is.na(i0)) stop("start of ", min(sy), " not in the store", call. = FALSE)
  nxt <- !is.na(i1); if (!nxt) i1 <- match(as.numeric(te - 3600), as.numeric(tt))
  stopifnot(!is.na(i1), all(diff(tsec[i0:i1]) == 3600))
  list(i0 = i0, i1 = i1, has_next = nxt, dates = seq(as.Date(ts), as.Date(te) - 1, by = "day"), tag = paste(range(sy), collapse = "-"))
})
dates <- do.call(c, lapply(seg_info, `[[`, "dates")); nd <- length(dates)
say(sprintf("period %s .. %s: %d days in %d time segment(s); rows %d-%d, cols %d-%d%s", dates[1], dates[nd], nd, length(SEGS),
            min(rows), max(rows), min(cols), max(cols),
            if (seg_info[[length(seg_info)]]$has_next) "" else "  (00 UTC after the last day not yet available)"))
bands <- split(rows, rows %/% 4)                                       # one band = one chunk row (4 latitudes)

## optional check against the hourly CDS download of January 2023
cds_dir <- "data/raw_hourly/2023_01"                  # check only for the original domain (the CDS file covers only that)
do_check <- file.exists(file.path(cds_dir, ".done")) && 2023 %in% years && !exists("ARCO_DIR", envir = globalenv())
cds_hour <- function(v) {
  for (f in list.files(cds_dir, pattern = "\\.nc$", full.names = TRUE)) {
    nc <- nc_open(f); has <- v %in% names(nc$var)
    if (has) { nc_close(nc); return(nc_arr(f, v)) }
    nc_close(nc)
  }
  NULL
}
## daily means of one band and one time segment
band_segment <- function(v, r, S, C) {
  blat <- lat[r + 1]; blon <- lon[cols + 1]                           # coordinates of the view (known exactly)
  ## a failed remote read does not always stop GDAL: the chunk is filled with NaN, or the coordinates are wrong.
  ## These ERA5 fields have no missing values in this domain, so any NaN means a bad read -> read again.
  for (att in 1:4) {
    ## unique temporary name: on Windows a file still held open cannot be overwritten or deleted
    tmp <- file.path(TMP, sprintf("%s_%d_%s_%s.nc", v, min(r), S$tag, format(Sys.time(), "%Y%m%d%H%M%OS3")))
    cut_to_nc(sprintf("name=%s,view=[%d:%d,%d:%d,%d:%d]", v, S$i0 - 1, S$i1, min(r), max(r) + 1, min(cols), max(cols) + 1), tmp)
    R <- tryCatch(nc_arr(tmp, v), error = function(e) NULL); suppressWarnings(unlink(tmp))
    bad <- if (is.null(R)) "file not readable" else if (!identical(dim(R$arr), c(length(blon), length(blat), S$i1 - S$i0 + 1L)))
      "wrong dimensions" else if (anyNA(R$arr)) sprintf("%d missing values", sum(is.na(R$arr))) else
      if (!identical(as.numeric(R$lon), as.numeric(seq_along(R$lon))) &&
          !(isTRUE(all.equal(as.numeric(R$lon), blon)) && isTRUE(all.equal(as.numeric(R$lat), blat)))) "wrong coordinates" else ""
    if (!nzchar(bad)) break
    say(sprintf("  bad read of %s lat %.2f-%.2f %s (%s); retry %d in %d min", v, min(blat), max(blat), S$tag, bad, att, c(1, 2, 5, 10)[att]))
    if (att == 4) stop("repeated bad reads (", bad, ")", call. = FALSE)
    Sys.sleep(60 * c(1, 2, 5, 10)[att])
  }
  H <- R$arr; rm(R)                                                    # H: [lon, lat(band), hours]
  if (!is.null(C)) {                                                   # January 2023: ARCO vs CDS hourly
    k <- which(format(tt[S$i0:S$i1], "%Y-%m", tz = "UTC") == "2023-01")
    if (length(k)) {
      a <- H[, , k, drop = FALSE]; cb <- C$arr[match(round(blon, 3), round(C$lon, 3)), match(round(blat, 3), round(C$lat, 3)), , drop = FALSE]
      say(sprintf("  check %s lat %.2f-%.2f vs CDS Jan 2023: max|diff| = %.3g (scale %.3g)", v, min(blat), max(blat),
                  max(abs(a - cb), na.rm = TRUE), max(abs(cb), na.rm = TRUE)))
    }
  }
  n <- length(S$dates)
  idx <- if (v %in% ACCUM) 1 + seq_len(24 * n) else seq_len(24 * n)
  if (v %in% ACCUM && !S$has_next) idx[24 * n] <- NA                   # last day: 23 values only
  A <- H[, , ifelse(is.na(idx), 1, idx), drop = FALSE]; if (anyNA(idx)) A[, , which(is.na(idx))] <- NA
  A <- array(A, c(dim(A)[1:2], 24, n))
  list(D = colMeans(aperm(A, c(3, 1, 2, 4)), dims = 1, na.rm = TRUE), lat = blat, lon = blon)   # D: [lon, lat(band), day]
}

## ---- main loop ------------------------------------------------------------------------------------
## a band that keeps failing is skipped (recorded) and the run goes on; rerun the script later to fill the gaps
failed <- character(0)
for (v in VARS) {
  fout <- file.path(OUT, sprintf("daily_%s_%s.rds", v, YR))
  if (file.exists(fout)) { say("skip ", v, " (done)"); next }
  C <- if (do_check) cds_hour(v) else NULL
  for (b in names(bands)) {
    r <- bands[[b]]; fp <- file.path(PARTS, sprintf("%s_%s_%s.rds", v, YR, b))
    if (file.exists(fp)) next
    t1 <- Sys.time()
    res <- tryCatch(lapply(seg_info, function(S) band_segment(v, r, S, C)), error = function(e) {
      say(sprintf("  SKIPPED %s band %s: %s", v, b, conditionMessage(e))); NULL })
    if (is.null(res)) { failed <- c(failed, sprintf("%s band %s (lat %.2f-%.2f)", v, b, min(lat[r + 1]), max(lat[r + 1]))); next }
    D <- array(unlist(lapply(res, `[[`, "D")), c(length(cols), length(r), nd))   # segments are consecutive in time
    saveRDS(list(arr = D, lat = res[[1]]$lat, lon = res[[1]]$lon), fp)
    say(sprintf("  %s band %s (lat %.2f-%.2f): %.1f min", v, b, min(res[[1]]$lat), max(res[[1]]$lat),
                as.numeric(difftime(Sys.time(), t1, units = "mins"))))
  }
  ## assemble the bands -> [lon ascending, lat ascending, day]
  if (!all(file.exists(file.path(PARTS, sprintf("%s_%s_%s.rds", v, YR, names(bands)))))) { say("  ", v, " incomplete: not assembled"); next }
  P <- lapply(names(bands), function(b) readRDS(file.path(PARTS, sprintf("%s_%s_%s.rds", v, YR, b))))
  la <- unlist(lapply(P, `[[`, "lat")); arr <- array(NA_real_, c(length(cols), length(la), nd))
  pos <- 0; for (p in P) { n <- length(p$lat); arr[, pos + seq_len(n), ] <- p$arr; pos <- pos + n }
  ol <- order(P[[1]]$lon); oa <- order(la)
  saveRDS(list(arr = arr[ol, oa, , drop = FALSE], lon = P[[1]]$lon[ol], lat = la[oa], dates = dates), fout)
  say(sprintf("done %s: mean %.4g, NA %d", v, mean(arr, na.rm = TRUE), sum(is.na(arr))))
}
left <- list.files(TMP, full.names = TRUE); if (length(left)) suppressWarnings(unlink(left))   # leftovers from interrupted runs
say("finished: ", paste(VARS[file.exists(file.path(OUT, sprintf("daily_%s_%s.rds", VARS, YR)))], collapse = " "))
if (length(failed)) say("NOT DONE (rerun the script later to retry): ", paste(failed, collapse = "; "))
