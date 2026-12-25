## =============================================================================
## era5_design.R -- multi-year design for the ERA5 STAR model (2026-12-06, multi-year stage).
## Data: data/era5_europe_<year>_daily_h24.rds (24-hour daily means; see data/README.md).
## Response: 2 m temperature (deg C).  Columns (d = 1 + P):
##   y | intercept | the student's 10 covariates (dew point, mslp, wind speed, cloud, solar, precip, soil
##   moisture, snow, elevation, land-sea mask), standardised with means / SDs of the TRAINING years only |
##   seasonal terms s_k(tau) and s_k(tau) x {lsm, elev, lat} (static fields standardised over cells), where
##   tau = (day of year - 0.5) / (days in that year) is the phase of the calendar year (periodic by construction):
##     spec "harm": s = sin, cos (2 pi h tau), h = 1..K;
##     spec "cspl": periodic cubic B-spline in tau with nb equally spaced knots, last basis function dropped
##                  (the nb functions sum to 1, collinear with the intercept / the static covariates).
## Rows of one day are sites s = (i - 1) m2 + j (longitude i, latitude j fastest), as in star_era5_prep.R.
## =============================================================================
ERA5_VARS <- c("dewpoint_2m", "mslp", "wind_speed", "cloud_cover", "solar_rad", "precip",
               "soil_moisture", "snow_depth", "elevation_m", "land_sea_mask")
era5_read_year <- function(y) {
  tag <- if (exists("DOMAIN_TAG", envir = globalenv())) get("DOMAIN_TAG", envir = globalenv()) else "europe"
  d <- as.data.frame(readRDS(file.path("data", sprintf("era5_%s_%d_daily_h24.rds", tag, y))))
  d$wind_speed <- sqrt(d[["10m_u_component_of_wind"]]^2 + d[["10m_v_component_of_wind"]]^2)
  ren <- c(dewpoint_2m = "2m_dewpoint_temperature", mslp = "mean_sea_level_pressure", cloud_cover = "total_cloud_cover",
           solar_rad = "surface_solar_radiation_downwards", precip = "total_precipitation", soil_moisture = "volumetric_soil_water_layer_1")
  for (nm in names(ren)) d[[nm]] <- d[[ren[[nm]]]]
  d <- d[order(d$date, d$x, d$y), c("x", "y", "date", "temp_C", ERA5_VARS)]
  rownames(d) <- NULL; d
}
## means / SDs of the covariates over the training years (two moments accumulated year by year)
era5_std <- function(years) {
  s1 <- s2 <- setNames(numeric(length(ERA5_VARS)), ERA5_VARS); N <- 0
  for (y in years) { d <- era5_read_year(y); N <- N + nrow(d)
    for (v in ERA5_VARS) { s1[v] <- s1[v] + sum(d[[v]]); s2[v] <- s2[v] + sum(d[[v]]^2) } }
  mu <- s1 / N; list(mean = mu, sd = sqrt((s2 - N * mu^2) / (N - 1)))
}
## periodic cubic B-spline basis on [0, 1) with nb functions
pbs_basis <- function(tau, nb) {
  kn <- seq(-3, nb + 3) / nb; B <- splines::splineDesign(kn, tau, ord = 4, outer.ok = TRUE)
  P <- B[, 1:nb, drop = FALSE]; P[, 1:3] <- P[, 1:3] + B[, nb + 1:3]; P
}
era5_seasonal <- function(tau, spec, K) {
  if (spec == "harm") { S <- do.call(cbind, lapply(1:K, function(h) cbind(sin(2 * pi * h * tau), cos(2 * pi * h * tau))))
    colnames(S) <- as.vector(t(outer(1:K, c("sin", "cos"), function(h, f) paste0(f, h)))); return(S) }
  S <- pbs_basis(tau, K)[, -K, drop = FALSE]; colnames(S) <- sprintf("cs%d", 1:(K - 1)); S
}
## design of one year: list(A = (n * days) x d matrix [y, X], dates, xnames); rows ordered by date, then site
era5_year_design <- function(y, spec, K, std) {
  d <- era5_read_year(y); dates <- sort(unique(d$date)); n <- nrow(d) / length(dates)
  stopifnot(n == round(n), all(d$date == rep(dates, each = n)))
  first <- d[seq_len(n), ]
  zc <- function(v) (v - mean(v)) / sd(v)
  zs <- list(lsm = zc(first$land_sea_mask), elev = zc(first$elevation_m), lat = zc(first$y))
  doy <- as.integer(format(d$date, "%j")); ny <- ifelse(as.integer(format(d$date, "%Y")) %% 4 == 0, 366, 365)
  S <- era5_seasonal((doy - 0.5) / ny, spec, K)
  ## (2026-12-23) filled column by column into one preallocated matrix: same values and column order as
  ## cbind(y, intercept, covariates, S, S x lsm, S x elev, S x lat), about half the peak memory
  xnames <- c("intercept", ERA5_VARS, colnames(S), unlist(lapply(names(zs), function(nm) paste0(colnames(S), "_x_", nm))))
  A <- matrix(0, nrow(d), 1 + length(xnames), dimnames = list(NULL, c("y", xnames)))
  A[, 1] <- d$temp_C; A[, 2] <- 1
  for (k in seq_along(ERA5_VARS)) { v <- ERA5_VARS[k]; A[, 2 + k] <- (d[[v]] - std$mean[[v]]) / std$sd[[v]] }
  rm(d); off <- 2 + length(ERA5_VARS); A[, off + seq_len(ncol(S))] <- S
  for (g in seq_along(zs)) { zz <- rep(zs[[g]], length(dates)); for (k in seq_len(ncol(S))) A[, off + g * ncol(S) + k] <- S[, k] * zz }
  list(A = A, dates = dates, n = n, xnames = xnames, x = first$x, lat = first$y)
}
