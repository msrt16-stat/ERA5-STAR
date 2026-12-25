## star_benchmark_p.R -- (2026-12-12) the timing benchmark of star_benchmark.R at the size of the final model:
## p = 39 covariates (d = 40 columns incl. y, as in the ERA5 design) on the original (81 x 53) and buffered (108 x 83)
## grids. Synthetic spectral arrays are drawn directly (timing only). The Kalman arrays for T = 1826 need
## T n d doubles (2.5 GB / 5.2 GB) and are not built here; their cost is linear in T (checked at T = 100, 365).
## Usage: Rscript scripts/star_benchmark_p.R -> results_bench/bench_p39.rds
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R")); source(file.path("R", "star_suffstat.R"))
stopifnot(star_use_cpp()); kern <- .star_kernel_env$star_kalman_ss; set.seed(1); p <- 39; sq <- 0.012; TAU2 <- 1e4
tm <- function(f, reps = 3) median(replicate(reps, { k <- 1
  repeat { t <- system.time(for (i in seq_len(k)) f())[["elapsed"]]; if (t >= 0.25) break; k <- k * 4 }; t / k }))
one <- function(m1, m2, TT, kf = TRUE) { n <- m1 * m2; lam <- runif(n, 0.3, 3); phi <- runif(n, 0.3, 0.9)
  Zy <- matrix(rnorm(TT * n), TT, n); acc <- ss_new(n, p + 1)
  t_ss0 <- system.time(for (t in seq_len(TT)) acc <- ss_add(acc, cbind(Zy[t, ], matrix(rnorm(n * p), n, p))))[["elapsed"]]
  t_ss <- tm(function() ss_kernel(acc, seq_len(n), seq_len(p), lam, phi, sq)); t_kf <- NA; err <- NA; mem_kf <- TT * n * (p + 1) * 8 / 2^20
  if (kf) { set.seed(2); Zy <- matrix(rnorm(TT * n), TT, n); Zxc <- array(rnorm(p * TT * n), c(p, TT, n))
    acc2 <- ss_new(n, p + 1); for (t in seq_len(TT)) acc2 <- ss_add(acc2, cbind(Zy[t, ], t(Zxc[, t, ])))
    t_kf <- tm(function() kern(Zy, Zxc, lam, phi, 0, sq, p)); a <- ss_kernel(acc2, seq_len(n), seq_len(p), lam, phi, sq); b <- kern(Zy, Zxc, lam, phi, 0, sq, p)
    err <- abs(a$yy - b$yy) / abs(b$yy); rm(Zxc); invisible(gc()) }
  r <- data.frame(m1, m2, n, T = TT, p, ss_pass = t_ss0, eval_ss = t_ss, eval_kf = t_kf, speedup = t_kf / t_ss,
                  mem_ss_MB = as.numeric(object.size(acc)) / 2^20, mem_kf_MB = mem_kf, rel_err = err)
  print(format(r, digits = 3), row.names = FALSE); r }
g <- list(c(81, 53, 100, 1), c(81, 53, 365, 1), c(81, 53, 1826, 0), c(108, 83, 100, 1), c(108, 83, 365, 1), c(108, 83, 1826, 0))
res <- do.call(rbind, lapply(g, function(v) one(v[1], v[2], v[3], v[4] == 1)))
dir.create("results_bench", showWarnings = FALSE)
saveRDS(list(results = res, cpu = trimws(sub(".*: ", "", grep("model name", readLines("/proc/cpuinfo"), value = TRUE)[1])), R = R.version.string), "results_bench/bench_p39.rds")
