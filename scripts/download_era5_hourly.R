## =============================================================================
## download_era5_hourly.R -- ERA5 HOURLY single-level fields for the Paper1 domain; MONTHS_PER_REQ consecutive
## months per request (default 3), up to MAX_ACTIVE requests (default 3) in the CDS queue at a time, resumable
## without duplicate submissions. (2026-12-02: a single month waited ~7 h in the queue, so 72 strictly
## sequential monthly requests would take weeks; fewer, larger requests kept in the queue in parallel instead.) Daily means are computed afterwards
## by scripts/era5_hourly_to_daily.R (not by the CDS server).
##
## Domain  : lon 5..25 E, lat 42..55 N, native 0.25 deg grid (81 x 53 = 4293 cells).
## Dataset : reanalysis-era5-single-levels, product_type reanalysis, all 24 hours of every day.
##           Static fields (land-sea mask, geopotential) come from scripts/download_era5_daily.R
##           (data/raw/era5_static.nc), or are fetched here if missing.
##
## ONE-TIME SETUP (already done if download_era5_daily.R ran):
##   install.packages(c("ecmwfr", "httr", "jsonlite"))
##   ecmwfr::wf_set_key(key = "<PERSONAL-ACCESS-TOKEN>")
##   Licence "Licence to use Copernicus Products" accepted on the CDS profile page.
##
## USAGE (inside R, working directory = repository root)
##   YEARS <- 2023; MONTHS <- 1           # test: one month
##   source("scripts/download_era5_hourly.R")
##   YEARS <- 2019:2024; MONTHS <- 1:12   # full run (24 requests of 3 months; months on disk are skipped)
##   source("scripts/download_era5_hourly.R")
## or from a terminal:  Rscript scripts/download_era5_hourly.R 2019 2024
##
## HOW IT AVOIDS THE PROBLEMS SEEN WITH THE DAILY-STATISTICS DATASET
##   * At most MAX_ACTIVE requests in the queue (the CDS limits queued requests per user and dataset);
##     a refused submission pauses new submissions for 15 min. Months already on disk are skipped.
##   * The CDS job ID of every submitted request is written to data/raw_hourly/jobs.csv BEFORE waiting.
##     After an interruption (network, closed R, reboot) the script resumes POLLING THAT JOB instead of
##     submitting a new one, so no duplicate requests pile up in the queue.
##   * Waiting uses short status calls once a minute, never one long-open connection; a network failure
##     during waiting only delays the next status call.
##   * Downloads are retried; a month counts as done only when its file(s) exist and a ".done" marker
##     with the MD5 has been written.
## Output  : data/raw_hourly/<YYYY>_<MM> or <YYYY>_<MM>-<MM>/  (one or more .nc files; the CDS often splits instantaneous and
##           accumulated variables into two files inside a zip, which is unpacked here)
##           data/raw_hourly/jobs.csv (job log: year, month, job ID, status, times, MD5)
## =============================================================================
suppressPackageStartupMessages({ library(httr); library(jsonlite) })
KEY  <- ecmwfr::wf_get_key()                       # personal access token stored by wf_set_key()
API  <- "https://cds.climate.copernicus.eu/api/retrieve/v1"
DS   <- "reanalysis-era5-single-levels"
getg <- function(nm, def) if (exists(nm, envir = globalenv())) get(nm, envir = globalenv()) else def
AREA <- getg("AREA", c(55, 5, 42, 25))            # North, West, South, East; see scripts/domain_buf15.R
VARS_ALL <- c("2m_temperature", "2m_dewpoint_temperature", "10m_u_component_of_wind",
          "10m_v_component_of_wind", "mean_sea_level_pressure", "surface_pressure",
          "skin_temperature", "snow_depth", "surface_solar_radiation_downwards",
          "total_cloud_cover", "total_precipitation", "volumetric_soil_water_layer_1")
## VARS / OUT_DIR can be overridden, e.g. only the two variables missing from the ARCO store:
##   VARS <- c("snow_depth", "volumetric_soil_water_layer_1"); OUT_DIR <- "data/raw_hourly2"; MONTHS_PER_REQ <- 6
VARS <- getg("VARS", VARS_ALL)
OUT  <- getg("OUT_DIR", "data/raw_hourly"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
JOBS <- file.path(OUT, "jobs.csv")
POLL <- 120                                        # seconds between status rounds
MAX_ACTIVE     <- getg("MAX_ACTIVE", 4)            # jobs kept in the CDS queue at once (CDS refuses more than a few per user)
MONTHS_PER_REQ <- getg("MONTHS_PER_REQ", 1)        # months per request: 1 month (8,928 fields) accepted, 3 months refused as too large (2026-12-02)

args   <- commandArgs(trailingOnly = TRUE)
years  <- if (length(args) >= 2) seq(as.integer(args[1]), as.integer(args[2])) else
          if (exists("YEARS", envir = globalenv())) get("YEARS", envir = globalenv()) else 2019:2024
months <- if (exists("MONTHS", envir = globalenv()) && length(args) < 2) get("MONTHS", envir = globalenv()) else 1:12

## ---- small helpers -----------------------------------------------------------------------------
say  <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)
hdr  <- add_headers("PRIVATE-TOKEN" = KEY)
## an HTTP call that survives network failures: waits 1, 2, 5, 10, 15, 20, 30, 30 ... min and retries;
## gives up (stop) only after about 6 hours without any successful call
robust <- function(call_fun, what) {
  waits <- c(1, 2, 5, 10, 15, 20, rep(30, 10))
  for (i in seq_len(length(waits) + 1)) {
    r <- tryCatch(call_fun(), error = function(e) e)
    if (!inherits(r, "error")) return(r)
    if (i > length(waits)) stop("No connection to the CDS for about 6 hours while ", what, ": ", conditionMessage(r),
                                "\nRerun the same command later; the job ID is kept and nothing is resubmitted.", call. = FALSE)
    say("  network problem while ", what, " (", substr(conditionMessage(r), 1, 70), "); retry in ", waits[i], " min")
    Sys.sleep(60 * waits[i])
  }
}
read_jobs  <- function() if (file.exists(JOBS)) utils::read.csv(JOBS, colClasses = "character") else
  data.frame(year = character(), month = character(), job_id = character(), status = character(),
             submitted = character(), finished = character(), md5 = character())
write_job  <- function(y, m, ...) {
  J <- read_jobs(); key <- J$year == y & J$month == m; new <- list(...)
  if (!any(key)) { J[nrow(J) + 1, ] <- NA; key <- seq_len(nrow(J)) == nrow(J); J$year[key] <- y; J$month[key] <- m }
  for (nm in names(new)) if (length(new[[nm]]) == 1) J[key, nm] <- as.character(new[[nm]])   # ignore empty values
  utils::write.csv(J, JOBS, row.names = FALSE)
}
job_of <- function(y, m) { J <- read_jobs(); r <- J[J$year == y & J$month == m, ]; if (nrow(r)) r[1, ] else NULL }

submit <- function(req) {
  r <- robust(function() POST(sprintf("%s/processes/%s/execute", API, DS), hdr, body = list(inputs = req),
                              encode = "json", timeout(120)), "submitting")
  ct <- content(r, as = "parsed", simplifyVector = TRUE)
  if (http_error(r)) {
    msg <- paste(unlist(ct), collapse = " ")
    if (grepl("licen", msg, ignore.case = TRUE))
      stop("Licence not accepted: open https://cds.climate.copernicus.eu/datasets/", DS,
           "?tab=download#manage-licences", call. = FALSE)
    stop("Submission refused (HTTP ", status_code(r), "): ", msg, call. = FALSE)
  }
  ct$jobID
}
status_of <- function(id) {
  r <- robust(function() GET(sprintf("%s/jobs/%s", API, id), hdr, timeout(60)), "checking status")
  if (status_code(r) == 404) return(list(status = "unknown"))      # job deleted or expired on the server
  ct <- tryCatch(content(r, as = "parsed", simplifyVector = TRUE), error = function(e) list())
  st <- if (is.list(ct) && length(ct$status) == 1 && nzchar(ct$status)) as.character(ct$status) else NA_character_
  ## a server error or an answer without a status (seen 2026-12-03 23:08) is transient: keep the job, ask again later
  if (http_error(r) || is.na(st)) return(list(status = "pending_check", message = sprintf("HTTP %d, no status", status_code(r))))
  list(status = st, message = paste(unlist(ct$message), collapse = " "))
}
## reason for a failed / rejected job: the status call carries no message, the results call does
reason_of <- function(id) {
  r <- tryCatch(GET(sprintf("%s/jobs/%s/results", API, id), hdr, timeout(60)), error = function(e) NULL)
  if (is.null(r)) return("(reason not available: network)")
  ct <- tryCatch(content(r, as = "parsed", simplifyVector = TRUE), error = function(e) list())
  txt <- paste(unlist(ct[intersect(c("title", "detail", "message"), names(ct))]), collapse = " | ")
  if (!nzchar(txt)) txt <- substr(paste(unlist(ct), collapse = " "), 1, 300)
  if (!nzchar(txt)) "(no reason returned)" else txt
}
download_result <- function(id, dir) {
  r  <- robust(function() GET(sprintf("%s/jobs/%s/results", API, id), hdr, timeout(60)), "getting the file address")
  ct <- content(r, as = "parsed", simplifyVector = TRUE)
  href <- ct$asset$value$href; if (is.null(href)) stop("No download address returned for job ", id, call. = FALSE)
  tmp <- file.path(dir, "download.part")
  for (att in 1:6) {                                # large file: retry the whole transfer if it breaks
    ok <- tryCatch({ g <- GET(href, write_disk(tmp, overwrite = TRUE), timeout(3600)); !http_error(g) },
                   error = function(e) { say("  download interrupted (", substr(conditionMessage(e), 1, 60), ")"); FALSE })
    if (ok && file.exists(tmp) && file.size(tmp) > 1000) break
    if (att == 6) stop("Download of job ", id, " failed 6 times; rerun later (the job stays on the server for some days).", call. = FALSE)
    Sys.sleep(60 * c(1, 2, 5, 10, 15)[att])
  }
  if (identical(readBin(tmp, "raw", 2), charToRaw("PK"))) {   # zip: usually instant + accum NetCDF files
    files <- utils::unzip(tmp, exdir = dir); unlink(tmp)
  } else { files <- file.path(dir, "data.nc"); file.rename(tmp, files) }
  files
}

## ---- static fields (only if not already downloaded by download_era5_daily.R) ----------------------
static <- getg("STATIC_FILE", "data/raw/era5_static.nc")
if (!file.exists(static)) {
  dir.create("data/raw", showWarnings = FALSE, recursive = TRUE)
  say("static fields: submitting")
  id <- submit(list(product_type = "reanalysis", variable = c("land_sea_mask", "geopotential"), year = "2023",
                    month = "01", day = "01", time = "00:00", area = AREA, data_format = "netcdf",
                    download_format = "unarchived"))
  repeat { s <- status_of(id)$status; if (s %in% c("successful", "failed", "rejected", "unknown")) break; Sys.sleep(POLL) }
  stopifnot(s == "successful")
  f <- download_result(id, tempdir()); file.copy(f[1], static)
}

## ---- tasks: consecutive months of one year, MONTHS_PER_REQ per request ------------------------------
## months already on disk (any earlier chunk, e.g. the single-month test 2023_01) are not requested again
covered <- function(y) {
  d <- list.dirs(OUT, recursive = FALSE, full.names = TRUE)
  d <- d[file.exists(file.path(d, ".done")) & startsWith(basename(d), paste0(y, "_"))]
  unlist(lapply(sub("^\\d{4}_", "", basename(d)), function(s) { r <- as.integer(strsplit(s, "-")[[1]]); seq(r[1], r[length(r)]) }))
}
tasks <- list()
for (y in years) {
  todo <- setdiff(months, covered(y))
  while (length(todo)) {                                # consecutive runs, cut into pieces of MONTHS_PER_REQ
    run <- todo[1]; while (length(run) < MONTHS_PER_REQ && (tail(run, 1) + 1) %in% todo) run <- c(run, tail(run, 1) + 1)
    lab <- if (length(run) == 1) sprintf("%02d", run) else sprintf("%02d-%02d", run[1], tail(run, 1))
    tasks[[length(tasks) + 1]] <- list(y = as.character(y), m = run, lab = lab, dir = file.path(OUT, sprintf("%d_%s", y, lab)))
    todo <- setdiff(todo, run)
  }
}
say(length(tasks), " request(s) to do; up to ", MAX_ACTIVE, " in the CDS queue at a time; ", MONTHS_PER_REQ, " month(s) per request")

make_req <- function(t) list(product_type = "reanalysis", variable = VARS, year = t$y, month = sprintf("%02d", t$m),
                             day = sprintf("%02d", 1:31), time = sprintf("%02d:00", 0:23), area = AREA,
                             data_format = "netcdf", download_format = "unarchived")
## a job is "active" if it was submitted and has not ended badly; resume these instead of resubmitting
active_id <- function(t) { j <- job_of(t$y, t$lab)
  if (!is.null(j) && !is.na(j$job_id) && !(j$status %in% c("failed", "rejected", "unknown"))) j$job_id else NA_character_ }

## ---- scheduler: keep up to MAX_ACTIVE jobs queued, poll them, download whichever finishes ------------
pending <- tasks; hold_until <- Sys.time() - 1; n_rej <- list()
for (k in seq_along(pending)) pending[[k]]$lab_full <- paste(pending[[k]]$y, pending[[k]]$lab)
while (length(pending)) {
  ## 1. submit while there is room in the queue
  n_active <- sum(!is.na(vapply(pending, active_id, "")))
  for (k in seq_along(pending)) {
    if (n_active >= MAX_ACTIVE || Sys.time() < hold_until) break
    t <- pending[[k]]; if (!is.na(active_id(t))) next
    id <- tryCatch(submit(make_req(t)), error = function(e) {
      msg <- conditionMessage(e); say("  submission of ", t$y, "-", t$lab, " refused: ", msg)
      if (grepl("too large|cost limit", msg, ignore.case = TRUE))       # not transient: retrying cannot help
        stop("Request too large for the CDS (", length(t$m), " month(s) x ", length(VARS), " variables x 24 h).\n",
             "Rerun with MONTHS_PER_REQ <- 1 (one month = 12 variables x 24 h x 31 days was accepted).", call. = FALSE)
      NA })
    if (is.na(id)) { hold_until <- Sys.time() + 900; break }             # e.g. queue limit: wait 15 min
    write_job(t$y, t$lab, job_id = id, status = "accepted", submitted = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
    say("submitted ", t$y, "-", t$lab, "  job ", id); n_active <- n_active + 1
  }
  ## 2. poll every active job once; download the finished ones
  done_k <- integer(0)
  for (k in seq_along(pending)) {
    t <- pending[[k]]; id <- active_id(t); if (is.na(id)) next
    s <- status_of(id); old <- job_of(t$y, t$lab)$status
    if (s$status == "pending_check") { say("  ", t$y, "-", t$lab, ": no valid status from the server (", s$message, "); will ask again"); next }
    if (!identical(s$status, old)) { say("  ", t$y, "-", t$lab, ": ", s$status); write_job(t$y, t$lab, status = s$status) }
    if (s$status == "successful") {
      dir.create(t$dir, showWarnings = FALSE)
      files <- download_result(id, t$dir)
      md5 <- paste(basename(files), unname(tools::md5sum(files)), sep = ":", collapse = ";")
      writeLines(md5, file.path(t$dir, ".done"))
      write_job(t$y, t$lab, finished = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), md5 = md5)
      say("done  ", t$y, "-", t$lab, "  (", round(sum(file.size(files)) / 2^20), " MB, ", length(files), " file(s))")
      done_k <- c(done_k, k)
    } else if (s$status %in% c("failed", "rejected", "unknown")) {
      why <- if (s$status == "unknown") "job no longer on the server" else reason_of(id)
      n_rej[[t$lab_full]] <- (if (is.null(n_rej[[t$lab_full]])) 0 else n_rej[[t$lab_full]]) + 1
      say("  ", t$y, "-", t$lab, " ended as '", s$status, "' (", n_rej[[t$lab_full]], "x): ", why)
      write_job(t$y, t$lab, status = s$status)
      if (grepl("too large|cost limit", why, ignore.case = TRUE))
        stop("The request is too large for the CDS. Rerun with MONTHS_PER_REQ <- 1.", call. = FALSE)
      if (grepl("queued", why, ignore.case = TRUE) && MAX_ACTIVE > 1) {
        MAX_ACTIVE <- MAX_ACTIVE - 1; say("  queue limit: from now on at most ", MAX_ACTIVE, " requests at a time")
      }
      if (n_rej[[t$lab_full]] >= 4)
        stop("Request ", t$y, "-", t$lab, " was refused 4 times (last reason: ", why, ").\n",
             "Check https://cds.climate.copernicus.eu/requests ('Check reason') and send the reason.", call. = FALSE)
      hold_until <- Sys.time() + 1800                       # no new submissions for 30 min after any refusal
      say("  no new submissions until ", format(hold_until, "%H:%M"))
    }
  }
  if (length(done_k)) pending <- pending[-done_k]
  if (length(pending)) Sys.sleep(POLL)
}

todo <- expand.grid(year = years, month = months)
miss <- todo[!mapply(function(y, m) m %in% covered(y), todo$year, todo$month), ]
if (nrow(miss)) { message("\nNot finished (rerun the same command):"); print(miss, row.names = FALSE) } else message("\nAll months present.")
