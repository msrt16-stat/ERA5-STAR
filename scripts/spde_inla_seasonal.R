## =============================================================================
## spde_inla_seasonal.R -- (2026-12-19) extension E1 (results_check/PREREG_SPDE_2026-12-19_seasonal.md):
## separable AR(1) x Matern (SPDE) INLA fits on three further 60-day windows of 2023. Same mesh, priors and INLA
## settings as the converged winter pilot (spde_inla_fit.R + spde_export_mesh.R). Runs on the supervisor's PC.
##
## Usage (R or RStudio; close other large programs first, each fit needs about 13 GB of RAM and about 3 hours):
##   setwd("C:/Users/Mohsen/Myfolder/STUDENTS/Ansari/ERA5-Project/ERA5-STAR")
##   source("scripts/spde_inla_seasonal.R")                         # all three windows in turn (about 9 h or more)
##   (one window only:  SPDE_WIN <- "summer"; source("scripts/spde_inla_seasonal.R"))
## A window whose output file already exists is skipped, so the script can simply be re-sourced after an interruption.
## Output per window: results_spde/inla_win_<name>.rds (hyperparameter mode, time, memory; NO scores) and .log
## =============================================================================
suppressPackageStartupMessages({ library(INLA); library(fmesher); library(Matrix) })
WINDOWS <- list(spring = 91:150, summer = 182:241, autumn = 274:333)       # day-of-year of 2023 (fixed in E1)
wins <- if (exists("SPDE_WIN")) SPDE_WIN else names(WINDOWS); stopifnot(all(wins %in% names(WINDOWS)))
dir.create("results_spde", showWarnings = FALSE)
inp <- readRDS(file.path("results_spde", "inla_input_2023.rds"))
N <- ncol(inp$r); stopifnot(N == 2214, nrow(inp$r) == 365)
coords <- cbind(x = inp$lon * 111.32 * cos(48.5 * pi / 180), y = inp$lat * 110.57)
hx <- 0.5 * 111.32 * cos(48.5 * pi / 180); hy <- 0.5 * 110.57; h <- sqrt(hx * hy)
W <- max(diff(range(coords[, 1])), diff(range(coords[, 2])))
mesh <- fm_mesh_2d_inla(loc.domain = coords, max.edge = c(2 * h, 5 * h), cutoff = 0.5 * h, offset = c(h, W / 3))
stopifnot(mesh$n == 1912)                                               # the mesh of the winter fit
As <- fm_basis(mesh, loc = coords)

`%s%` <- function(a, b) paste0(a, b)
mon_start <- function(tag) {                                            # peak memory of all inla* processes, 1 s polls
  pk <- normalizePath(file.path("results_spde", paste0("peak_", tag, ".txt")), mustWork = FALSE)
  st <- normalizePath(file.path("results_spde", paste0("stop_", tag, ".txt")), mustWork = FALSE)
  if (file.exists(st)) file.remove(st); writeLines("0", pk)
  ps1 <- file.path("results_spde", paste0("mon_", tag, ".ps1"))
  writeLines(c("$m = 0", "while ($true) {",
               "  $p = Get-Process | Where-Object { $_.Name -like 'inla*' }",
               "  if ($p) { $s = ($p | Measure-Object WorkingSet64 -Sum).Sum; if ($s -gt $m) { $m = $s; Set-Content -Path '" %s% pk %s% "' -Value $m } }",
               "  if (Test-Path '" %s% st %s% "') { break }", "  Start-Sleep -Milliseconds 1000", "}"), ps1)
  system2("powershell", c("-NoProfile", "-ExecutionPolicy", "Bypass", "-File", shQuote(normalizePath(ps1))), wait = FALSE)
  list(pk = pk, st = st) }
mon_stop <- function(m) { writeLines("stop", m$st); Sys.sleep(2.5); as.numeric(readLines(m$pk)[1]) / 1024^3 }

fit_window <- function(name, days, attempt) {
  tag <- sprintf("win_%s_try%d", name, attempt)
  r <- inp$r[days, , drop = FALSE]; nT <- nrow(r); r <- sweep(r, 2, colMeans(r)); s_r <- sd(as.vector(r))
  cat(sprintf("\n[%s] days %d-%d of 2023 (%d days), mesh %d vertices, s_r = %.4f, started %s\n",
              tag, min(days), max(days), nT, mesh$n, s_r, format(Sys.time())))
  spde <- inla.spde2.pcmatern(mesh, alpha = 2, prior.range = c(50, 0.05), prior.sigma = c(3 * s_r, 0.01))
  A <- kronecker(Diagonal(nT), As)
  idx <- inla.spde.make.index("s", n.spde = spde$n.spde, n.group = nT)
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
  g <- gc(); peak_R <- sum(g[, ncol(g)]) / 1024
  ok <- !inherits(fit, "error") && !is.null(fit$mode) && fit$mode$mode.status == 0
  cat(sprintf("[%s] %s: %.1f min, peak memory inla %.2f GB + R %.2f GB\n", tag, if (ok) "OK" else "FAILED",
              secs / 60, peak_inla, peak_R))
  if (inherits(fit, "error")) cat("error:", conditionMessage(fit), "\n")
  out <- list(window = name, days = days, attempt = attempt, ok = ok, secs = secs, peak_inla = peak_inla,
              peak_R = peak_R, s_r = s_r, nv = mesh$n, when = Sys.time())
  if (ok) {
    th <- fit$mode$theta; ths <- th[grep("for s", names(th))]; stopifnot(length(th) == 4, length(ths) == 3)
    out$theta_raw <- th
    out$theta <- c(log_prec_obs = unname(th[1]), log_range = unname(ths[1]), log_sigma = unname(ths[2]),
                   rho_intern = unname(ths[3]))
    out$hyper_summary <- fit$summary.hyperpar; out$mode_status <- fit$mode$mode.status
    print(out$hyper_summary, digits = 4); cat("internal mode theta:\n"); print(out$theta)
  }
  out }

for (nm in wins) {
  outf <- file.path("results_spde", sprintf("inla_win_%s.rds", nm))
  if (file.exists(outf)) { cat("skipping", nm, "(", outf, "exists )\n"); next }
  logf <- file.path("results_spde", sprintf("inla_win_%s.log", nm))
  while (sink.number() > 0) sink()
  zz <- file(logf, open = "wt"); sink(zz, split = TRUE)
  cat("spde_inla_seasonal.R, window:", nm, "|", R.version.string, "| INLA", as.character(packageVersion("INLA")),
      "| fmesher", as.character(packageVersion("fmesher")), "\n")
  o <- fit_window(nm, WINDOWS[[nm]], 1)
  if (!o$ok) { cat("first attempt failed; one unchanged rerun (E1 resource rule)\n"); invisible(gc()); o <- fit_window(nm, WINDOWS[[nm]], 2) }
  o$session <- sessionInfo()
  if (o$ok) saveRDS(o, outf) else saveRDS(o, file.path("results_spde", sprintf("inla_win_%s_FAILED.rds", nm)))
  cat("finished", nm, format(Sys.time()), if (o$ok) "-> wrote" else "-> NOT completed;", outf, "\n")
  sink(); close(zz); rm(o); invisible(gc())
}
