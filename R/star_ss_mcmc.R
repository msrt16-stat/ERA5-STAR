## =============================================================================
## star_ss_mcmc.R -- collapsed blocked Metropolis sampler for the final model (band-wise beta + kappa1,
## sigma_e^2 = 0) on multi-year data, using the per-mode sufficient statistics of R/star_suffstat.R
## (2026-12-06).  The algorithm is that of star_collapsed_mcmc2 (R/star_collapsed.R):
##   block 1 = stencil (m1, m2, a1..a4) + log_sq + log_kap1, one full evaluation per iteration;
##   block 2 = (a0, log_lam0), n_inner0 updates per iteration that change only the constant mode j0 (band B0),
##             the other bands' terms being cached;
##   adaptive random-walk proposals during burn-in (empirical covariance of the second half of the history,
##   scale tuned to acceptance 0.234), frozen afterwards;  beta_b | theta, y drawn exactly per band.
## Optional per-mode means (2026-12-12): a band with fe = TRUE in BL has a mode-specific mean with a flat prior,
## integrated out exactly (needs acc$S); beta_b | theta, y is then drawn from the m-integrated conditional.
## Priors: star_logprior_eta (as in all earlier chains) and log kappa1 ~ N(0, 2^2) (new parameter).
## =============================================================================
## per-group quadratic forms from the (constant-variance) accumulator; F1/FT cached in an environment
ss_quadsum_groups <- function(acc, cache, groups, lam, phi, sq, fe = NULL) {
  if (is.null(cache$FF)) { i <- acc$ij[, 1]; j <- acc$ij[, 2]
    cache$FF <- acc$first[, i, drop = FALSE] * acc$first[, j, drop = FALSE] + acc$last[, i, drop = FALSE] * acc$last[, j, drop = FALSE] }
  q <- sq / lam; ph <- phi; G <- length(groups); ind <- matrix(0, acc$n, G); for (k in seq_len(G)) ind[groups[[k]], k] <- 1
  U <- crossprod(ind * ((1 + ph^2) / q), acc$G) - crossprod(ind * (ph^2 / q), cache$FF) - crossprod(ind * (ph / q), acc$Hs)
  lapply(seq_len(G), function(k) { idx <- groups[[k]]
    S <- ut_to_sym(U[k, ], acc$d, acc$ij); slf <- sum(log(q[idx] / (1 - ph[idx]^2))) + (acc$T - 1) * sum(log(q[idx]))
    if (!is.null(fe) && fe[[k]]) {   # per-mode means m_j with a flat prior, integrated out (see scripts/star_fe_fit.R)
      p <- ph[idx]; A <- (1 - p^2) + (acc$T - 1) * (1 - p)^2
      Bm <- (1 - p) * (p * (acc$first[idx, , drop = FALSE] + acc$last[idx, , drop = FALSE]) + (1 - p) * acc$S[idx, , drop = FALSE])
      S <- S - crossprod(Bm / sqrt(A * q[idx])); slf <- slf - sum(log(2 * pi * q[idx] / A)) }
    list(S = S, slf = slf) })
}
## BL: list of bands (name, idx, cols); B1idx: modes scaled by kappa1; L: star_light_pr
star_ss_mcmc <- function(acc, L, BL, B1idx, init, n_iter = 8000, n_burn = 4000, tau2 = 1e4, n_inner0 = 5,
                         seed = NULL, adapt_from = 200, verbose = 0, init_cov = NULL,
                         log_file = NULL, ckpt_file = NULL, ckpt_every = 1000) {
  ## log_file: progress lines are appended (file opened and closed each time, so they are never buffered);
  ## ckpt_file: the full sampler state is saved every ckpt_every iterations and the run resumes from it if present.
  say <- function(...) { msg <- sprintf(...); if (is.null(log_file)) cat(msg) else cat(msg, file = log_file, append = TRUE) }
  ## init_cov: optional full covariance (named, over nm) for the starting proposals, e.g. the inverse Hessian at
  ## the ML estimate; without it the proposals start at 1e-3 I and rely on adaptation (enough for ERA5, where
  ## the posterior scale is of that order, but not when it is much smaller).
  if (!is.null(seed)) set.seed(seed)
  nm <- c(ETA_NAMES_I, "log_sq", "log_kap1"); b2 <- c("a0", "log_lam0"); b1 <- setdiff(nm, b2); B <- list(b1, b2)
  th <- init[nm]; pn <- star_psi_names(TRUE); N <- acc$n * acc$T; cache <- new.env()
  i0 <- which(sapply(BL, `[[`, "name") == "B0"); stopifnot(length(i0) == 1, identical(BL[[i0]]$idx, L$j0))
  pb <- sapply(BL, function(b) length(b$cols)); bnames <- unlist(lapply(BL, function(b) paste0(b$name, ":", b$cols)))
  lprior <- function(th) star_logprior_eta(th[c(ETA_NAMES_I, "log_sq")]) + dnorm(th[["log_kap1"]], 0, 2, log = TRUE)
  modes <- function(th) { md <- star_modes(star_eta_to_psi(th[ETA_NAMES_I]), L)
    md$lam[B1idx] <- md$lam[B1idx] * exp(-th[["log_kap1"]]); md }
  band_term <- function(r, b) { k <- 1 + b$cols; XX <- r$S[k, k, drop = FALSE] + diag(length(k)) / tau2
    R <- tryCatch(chol(XX), error = function(e) NULL); if (is.null(R)) return(NULL)
    z <- backsolve(R, r$S[k, 1], transpose = TRUE)
    list(lm = -0.5 * (r$slf + r$S[1, 1] - sum(z^2) + 2 * sum(log(diag(R))) + length(k) * log(tau2)), R = R, z = z) }
  ev <- function(th, which = seq_along(BL), keep = NULL) {
    if (abs(th[["log_kap1"]]) > 8) return(list(lp = -Inf)); md <- modes(th); if (!star_psi_ok(md)) return(list(lp = -Inf))
    rs <- ss_quadsum_groups(acc, cache, lapply(BL[which], `[[`, "idx"), md$lam, md$phi, exp(th[["log_sq"]]),
                            fe = lapply(BL[which], function(b) isTRUE(b$fe)))
    T <- if (is.null(keep)) vector("list", length(BL)) else keep
    for (k in seq_along(which)) { T[[which[k]]] <- band_term(rs[[k]], BL[[which[k]]]); if (is.null(T[[which[k]]])) return(list(lp = -Inf)) }
    list(lp = -0.5 * N * log(2 * pi) + sum(sapply(T, `[[`, "lm")) + lprior(th), terms = T)
  }
  cur <- ev(th); stopifnot(is.finite(cur$lp))
  Sig <- if (is.null(init_cov)) lapply(B, function(b) diag(1e-3, length(b))) else lapply(B, function(b) init_cov[b, b, drop = FALSE])
  sc <- sapply(B, function(b) 2.38^2 / length(b))
  acc_ <- c(0, 0); acc_post <- c(0, 0); hist <- matrix(NA, n_iter, length(nm), dimnames = list(NULL, nm))
  h2 <- matrix(NA, n_iter * n_inner0, 2); k2 <- 0
  out <- matrix(NA_real_, n_iter, length(pn) + 2 + sum(pb), dimnames = list(NULL, c(pn, "sigma_q", "kappa1", bnames)))
  lps <- numeric(n_iter); start_it <- 1L
  if (!is.null(ckpt_file) && file.exists(ckpt_file)) { ck <- readRDS(ckpt_file)
    for (v in c("th", "Sig", "sc", "acc_", "acc_post", "hist", "h2", "k2", "out", "lps")) assign(v, ck[[v]])
    assign(".Random.seed", ck$seed, envir = globalenv()); start_it <- ck$it + 1L; cur <- ev(th)
    say("resumed from checkpoint at iteration %d\n", ck$it) }
  for (it in seq.int(start_it, n_iter)) {
    if (it > adapt_from && it <= n_burn && it %% 50 == 0) {
      Sig[[1]] <- cov(hist[(it %/% 2):(it - 1), b1, drop = FALSE]) + diag(1e-10, length(b1))
      Sig[[2]] <- cov(h2[(k2 %/% 2):k2, , drop = FALSE]) + diag(1e-10, 2)
      sc[1] <- sc[1] * exp(acc_[1] / 50 - 0.234); sc[2] <- sc[2] * exp(acc_[2] / (50 * n_inner0) - 0.234); acc_ <- c(0, 0)
    }
    prop <- th; prop[b1] <- th[b1] + drop(t(chol(sc[1] * Sig[[1]])) %*% rnorm(length(b1)))
    new <- ev(prop)
    if (log(runif(1)) < new$lp - cur$lp) { th <- prop; cur <- new; acc_[1] <- acc_[1] + 1; if (it > n_burn) acc_post[1] <- acc_post[1] + 1 }
    L2 <- t(chol(sc[2] * Sig[[2]]))
    for (i in seq_len(n_inner0)) {
      prop <- th; prop[b2] <- th[b2] + drop(L2 %*% rnorm(2))
      new <- ev(prop, which = i0, keep = cur$terms)
      if (log(runif(1)) < new$lp - cur$lp) { th <- prop; cur <- new; acc_[2] <- acc_[2] + 1; if (it > n_burn) acc_post[2] <- acc_post[2] + 1 }
      k2 <- k2 + 1; h2[k2, ] <- th[b2]
    }
    hist[it, ] <- th; lps[it] <- cur$lp
    beta <- unlist(lapply(cur$terms, function(t) drop(backsolve(t$R, t$z + rnorm(length(t$z))))))
    out[it, ] <- c(star_eta_to_psi(th[ETA_NAMES_I]), exp(th[["log_sq"]]), exp(th[["log_kap1"]]), beta)
    if (verbose && it %% verbose == 0) say("%s iter %d  lp %.2f  phi0 %.3f  sq %.5f  kappa1 %.3f\n", format(Sys.time(), "%H:%M"), it, cur$lp,
                                           tanh(th[["a0"]]), exp(th[["log_sq"]]), exp(th[["log_kap1"]]))
    if (!is.null(ckpt_file) && it %% ckpt_every == 0 && it < n_iter) {
      tmp <- paste0(ckpt_file, ".tmp")
      saveRDS(list(th = th, Sig = Sig, sc = sc, acc_ = acc_, acc_post = acc_post, hist = hist, h2 = h2, k2 = k2, out = out, lps = lps,
                   seed = get(".Random.seed", envir = globalenv()), it = it), tmp, compress = FALSE)
      if (file.exists(ckpt_file)) file.remove(ckpt_file); file.rename(tmp, ckpt_file) }
  }
  list(draws = out, theta = hist, lp = lps, burn = n_burn, prop_cov = Map(`*`, sc, Sig),
       acc_rate = acc_post / c(1, n_inner0) / max(1, n_iter - n_burn))
}
