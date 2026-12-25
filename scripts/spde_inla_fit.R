## =============================================================================
## spde_inla_fit.R -- (2026-12-18) separable AR(1) x Matern (SPDE) fit with R-INLA for the pre-registered
## comparison (results_check/PREREG_SPDE_2026-12-18.md, model M2 and section 9). Runs on the supervisor's PC.
##
## Usage (R or RStudio, working directory = the ERA5-STAR folder):
##   setwd("C:/Users/Mohsen/Myfolder/STUDENTS/Ansari/ERA5-Project/ERA5-STAR")
##   SPDE_MODE <- "mesh"; source("scripts/spde_inla_fit.R")       # seconds: vertex counts of the candidate meshes only
##   SPDE_MODE <- "pilot"; source("scripts/spde_inla_fit.R")      # resource pilot: 60 days, meshes 2, 1.5, 1 x h
##   (optional: SPDE_PILOT_ME <- 2 before source() to pilot one mesh only)
##   SPDE_MODE <- "full"; SPDE_ME <- 1.5; source("scripts/spde_inla_fit.R")   # main fit, 365 days of 2023
##   (fallback, only if the pilot says so:  SPDE_MODE <- "full"; SPDE_ME <- 2; SPDE_DAYS <- 183)
## Input : results_spde/inla_input_2023.rds (thinned main-model residuals, 365 x 2214, from spde_prep_thin.R)
## Output: results_spde/inla_pilot.rds + inla_pilot.log      (pilot: time, peak memory, vertex counts; NO scores)
##         results_spde/inla_fit_full.rds + inla_fit_full.log (full: hyperparameter mode, mesh, C/G/A/Q matrices)
## Nothing here computes a forecast score; the Kalman filter and all scores run in the workspace.
## Please close other large programs before the full run (it needs most of the 15.5 GB of RAM).
## =============================================================================
suppressPackageStartupMessages({ library(INLA); library(fmesher); library(Matrix) })
if (!exists("SPDE_MODE")) SPDE_MODE <- "pilot"
stopifnot(SPDE_MODE %in% c("mesh", "pilot", "full"))
dir.create("results_spde", showWarnings = FALSE)
logf <- file.path("results_spde", sprintf("inla_%s.log", switch(SPDE_MODE, mesh = "mesh", pilot = "pilot", full = "fit_full")))
while (sink.number() > 0) sink()
zz <- file(logf, open = "wt"); sink(zz, split = TRUE)   # closed explicitly at the end (and on error below)
cat("spde_inla_fit.R, mode:", SPDE_MODE, "| started", format(Sys.time()), "\n")
cat(R.version.string, "| INLA", as.character(packageVersion("INLA")), "| fmesher", as.character(packageVersion("fmesher")), "\n")

inp <- readRDS(file.path("results_spde", "inla_input_2023.rds"))
N <- ncol(inp$r); stopifnot(N == 2214, nrow(inp$r) == 365)
## local equirectangular projection (km), as in the pre-registration
coords <- cbind(x = inp$lon * 111.32 * cos(48.5 * pi / 180), y = inp$lat * 110.57)
hx <- 0.5 * 111.32 * cos(48.5 * pi / 180); hy <- 0.5 * 110.57; h <- sqrt(hx * hy)      # thinned spacing (km)
W <- max(diff(range(coords[, 1])), diff(range(coords[, 2])))
cat(sprintf("thinned spacing: %.1f km (lon) x %.1f km (lat), h = geometric mean = %.1f km; domain width %.0f km\n", hx, hy, h, W))

`%s%` <- function(a, b) paste0(a, b)
## ---- peak-memory monitor (polls all inla* processes once per second) ----
mon_start <- function(tag) {
  pk <- normalizePath(file.path("results_spde", paste0("peak_", tag, ".txt")), mustWork = FALSE)
  st <- normalizePath(file.path("results_spde", paste0("stop_", tag, ".txt")), mustWork = FALSE)
  if (file.exists(st)) file.remove(st); writeLines("0", pk)
  ps1 <- file.path("results_spde", paste0("mon_", tag, ".ps1"))
  writeLines(c("$m = 0",
               "while ($true) {",
               "  $p = Get-Process | Where-Object { $_.Name -like 'inla*' }",
               "  if ($p) { $s = ($p | Measure-Object WorkingSet64 -Sum).Sum; if ($s -gt $m) { $m = $s; Set-Content -Path '" %s% pk %s% "' -Value $m } }",
               "  if (Test-Path '" %s% st %s% "') { break }",
               "  Start-Sleep -Milliseconds 1000",
               "}"), ps1)
  system2("powershell", c("-NoProfile", "-ExecutionPolicy", "Bypass", "-File", shQuote(normalizePath(ps1))), wait = FALSE)
  list(pk = pk, st = st) }
mon_stop <- function(m) { writeLines("stop", m$st); Sys.sleep(2.5); as.numeric(readLines(m$pk)[1]) / 1024^3 }

## ---- mesh (deviation D1, 2026-12-18: built from the domain, not with a vertex at every data node) ----
make_mesh <- function(me) fm_mesh_2d_inla(loc.domain = coords, max.edge = c(me * h, 5 * h), cutoff = 0.5 * h, offset = c(h, W / 3))
## ---- one fit ----
fit_one <- function(me, days, tag) {
  r <- inp$r[days, , drop = FALSE]; nT <- nrow(r)
  r <- sweep(r, 2, colMeans(r))                     # per-node training means removed (pre-registration, section 2)
  s_r <- sd(as.vector(r))
  mesh <- make_mesh(me)
  nv <- mesh$n
  cat(sprintf("\n[%s] inner max.edge = %.2f x h, days = %d, mesh vertices = %d, latent size = %d, obs = %d, s_r = %.4f\n",
              tag, me, nT, nv, nv * nT, N * nT, s_r))
  spde <- inla.spde2.pcmatern(mesh, alpha = 2, prior.range = c(50, 0.05), prior.sigma = c(3 * s_r, 0.01))
  As <- fm_basis(mesh, loc = coords)                                     # N x nv
  A <- kronecker(Diagonal(nT), As)                                       # day-major observations
  idx <- inla.spde.make.index("s", n.spde = spde$n.spde, n.group = nT)   # s fastest within group
  stk <- inla.stack(data = list(y = as.vector(t(r))), A = list(A), effects = list(idx), tag = "est")
  form <- y ~ -1 + f(s, model = spde, group = s.group,
                     control.group = list(model = "ar1", hyper = list(rho = list(prior = "pc.cor1", param = c(0, 0.9)))))
  mon <- mon_start(tag); invisible(gc(reset = TRUE)); t0 <- Sys.time()
  fit <- tryCatch(inla(form, data = inla.stack.data(stk), family = "gaussian",
                       control.family = list(hyper = list(prec = list(prior = "pc.prec", param = c(s_r, 0.01)))),
                       control.predictor = list(A = inla.stack.A(stk), compute = FALSE),
                       control.inla = list(strategy = "gaussian", int.strategy = "eb", cmin = 0),
                       control.compute = list(config = FALSE, dic = FALSE, waic = FALSE, cpo = FALSE),
                       num.threads = "12:1", verbose = TRUE, keep = TRUE,
                       working.directory = file.path("results_spde", paste0("inla_work_", tag))),
                  error = function(e) e)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs")); peak_inla <- mon_stop(mon)
  g <- gc(); peak_R <- sum(g[, ncol(g)]) / 1024                         # "max used (Mb)" since reset -> GB
  ok <- !inherits(fit, "error") && !is.null(fit$mode) && fit$mode$mode.status == 0
  cat(sprintf("[%s] %s: %.1f min, peak memory inla %.2f GB + R %.2f GB\n", tag, if (ok) "OK" else "FAILED",
              secs / 60, peak_inla, peak_R))
  if (inherits(fit, "error")) cat("error:", conditionMessage(fit), "\n")
  list(me = me, nT = nT, nv = nv, secs = secs, peak_inla = peak_inla, peak_R = peak_R, ok = ok, fit = fit,
       mesh = mesh, spde = spde, As = As, s_r = s_r)
}

if (SPDE_MODE == "mesh") {
  for (me in c(2, 1.5, 1, 0.75)) { mm <- make_mesh(me); cat(sprintf("inner max.edge %.2f x h: %d vertices\n", me, mm$n)) }
} else if (SPDE_MODE == "pilot") {
  ## resource pilot (pre-registration section 9): 60 days, coarsest mesh first; memory and time only
  P <- list()
  for (me in if (exists("SPDE_PILOT_ME")) SPDE_PILOT_ME else c(2, 1.5, 1)) {
    o <- fit_one(me, 1:60, sprintf("pilot_me%.1f", me))
    o$mem365 <- (o$peak_inla + o$peak_R) * 365 / 60; o$hrs365 <- o$secs * 365 / 60 / 3600
    o$pass <- o$ok && o$mem365 < 11 && o$hrs365 < 8
    cat(sprintf("  extrapolated to 365 days: %.1f GB, %.1f h -> %s\n", o$mem365, o$hrs365, if (o$pass) "PASS" else "FAIL"))
    P[[length(P) + 1]] <- o[c("me", "nT", "nv", "secs", "peak_inla", "peak_R", "ok", "mem365", "hrs365", "pass")]
    if (!o$pass) break                                                   # a finer mesh cannot pass if this one fails
    rm(o); invisible(gc())
  }
  tab <- do.call(rbind, lapply(P, as.data.frame)); print(tab, digits = 3)
  passed <- tab$me[tab$pass]
  cat("\nchosen inner max.edge:", if (length(passed)) paste0(min(passed), " x h") else "NONE -> fallback (183 days, coarsest mesh)", "\n")
  saveRDS(list(table = tab, chosen = if (length(passed)) min(passed) else NA, h = h, W = W, when = Sys.time(),
               session = sessionInfo()), file.path("results_spde", "inla_pilot.rds"))
  cat("wrote results_spde/inla_pilot.rds\n")
} else {
  stopifnot(exists("SPDE_ME"))
  days <- if (exists("SPDE_DAYS")) (365 - SPDE_DAYS + 1):365 else 1:365
  o <- fit_one(SPDE_ME, days, sprintf("full_me%.1f", SPDE_ME))
  stopifnot(o$ok)
  hp <- o$fit$summary.hyperpar; print(hp, digits = 4)
  th <- o$fit$mode$theta; cat("internal mode theta:\n"); print(th)
  ## spatial precision of the stationary field at the mode (pcmatern internal theta = log range, log sigma)
  ths <- th[grep("for s", names(th))]; stopifnot(length(ths) == 3)       # log range, log stdev, group rho (internal)
  Qs <- inla.spde2.precision(o$spde, theta = ths[1:2])
  fem <- fm_fem(o$mesh, order = 2)
  saveRDS(list(hyper_mode = setNames(hp[, "mode"], rownames(hp)), hyper_summary = hp, theta_mode = th,
               Qs = Qs, C0 = fem$c0, C1 = fem$c1, G1 = fem$g1, G2 = fem$g2, As = o$As,
               mesh_loc = o$mesh$loc, mesh_tv = o$mesh$graph$tv, nv = o$nv, me = SPDE_ME, days = days, s_r = o$s_r,
               h = h, W = W, coords = coords, secs = o$secs, peak_inla = o$peak_inla, peak_R = o$peak_R,
               cpu_used = o$fit$cpu.used, mode_status = o$fit$mode$mode.status, when = Sys.time(),
               session = sessionInfo()), file.path("results_spde", "inla_fit_full.rds"))
  cat("wrote results_spde/inla_fit_full.rds\n")
}
cat("finished", format(Sys.time()), "\n")
sink(); close(zz)
