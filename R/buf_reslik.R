## buf_reslik.R -- (2026-12-20; reconstructed 2026-12-23) likelihood of the main model's second stage, as in
## scripts/star_buf_reschain.R: exact per-mode AR(1) likelihood of the spectral residual series r_tj = c_b(j)' a_tj
## from five residual sums per mode; variant "int" integrates each non-constant mode mean under a flat prior,
## variant "fixed" subtracts the time means m. Priors: star_logprior_eta and log kappa1 ~ N(0, 2^2).
## The sums are quadratic in the band coefficients, so a new beta needs no pass over the data (first-stage
## propagation, scripts/star_buf_propagate.R).
## reslik_make(acc, bands, Cb, m, L, B1idx, variant) -> list(ll, lpost, zs)
reslik_sums <- function(acc, bands, Cb, m) { n <- acc$n; TT <- acc$T; G <- H <- f1 <- fT <- sS_all <- numeric(n)
  for (k in seq_along(bands)) { idx <- bands[[k]]; cc <- Cb[[k]]; ij <- acc$ij; wq <- cc[ij[, 1]] * cc[ij[, 2]] * ifelse(ij[, 1] == ij[, 2], 1, 2)
    e1 <- drop(acc$first[idx, , drop = FALSE] %*% cc); eT <- drop(acc$last[idx, , drop = FALSE] %*% cc); sS <- drop(acc$S[idx, , drop = FALSE] %*% cc); mm <- m[idx]
    G[idx] <- drop(acc$G[idx, , drop = FALSE] %*% wq) - 2 * mm * sS + TT * mm^2
    H[idx] <- 0.5 * drop(acc$Hs[idx, , drop = FALSE] %*% wq) - mm * (2 * sS - e1 - eT) + (TT - 1) * mm^2
    f1[idx] <- e1 - mm; fT[idx] <- eT - mm; sS_all[idx] <- sS }
  list(G = G, H = H, f1 = f1, fT = fT, sS = sS_all, T = TT) }
reslik_make <- function(zs, L, B1idx, j0, variant = "int") { TT <- zs$T; fe_mode <- rep(TRUE, length(zs$G)); fe_mode[j0] <- FALSE
  modes_of <- function(th) { md <- star_modes(star_eta_to_psi(th[ETA_NAMES_I]), L); md$lam[B1idx] <- md$lam[B1idx] * exp(-th[["log_kap1"]]); md }
  ll <- function(th) { if (abs(th[["log_kap1"]]) > 8) return(-Inf); md <- modes_of(th); if (!star_psi_ok(md)) return(-Inf)
    q <- exp(th[["log_sq"]]) / md$lam; ph <- md$phi; Q <- (1 + ph^2) * zs$G - ph^2 * (zs$f1^2 + zs$fT^2) - 2 * ph * zs$H
    v <- -0.5 * sum(TT * log(2 * pi) + log(q / (1 - ph^2)) + (TT - 1) * log(q) + Q / q)
    if (variant == "int") { A <- (1 - ph^2) + (TT - 1) * (1 - ph)^2; b <- (1 - ph) * (ph * (zs$f1 + zs$fT) + (1 - ph) * zs$sS)
      v <- v + 0.5 * sum((b^2 / (A * q) + log(2 * pi * q / A))[fe_mode]) }
    if (is.finite(v)) v else -Inf }
  lpost <- function(th) { l <- ll(th); if (!is.finite(l)) return(-Inf); l + star_logprior_eta(th[c(ETA_NAMES_I, "log_sq")]) + dnorm(th[["log_kap1"]], 0, 2, log = TRUE) }
  list(ll = ll, lpost = lpost, modes_of = modes_of) }
## ML for the residual likelihood: BFGS, then the (a0, log_lam0) Nelder-Mead polish of star_fe_buf.R::fit_ml
reslik_ml <- function(ll, th0, nm = names(th0)) { f <- function(t) { v <- ll(setNames(t, nm)); if (is.finite(v)) v else -1e12 }
  o <- optim(th0, function(t) -f(t), method = "BFGS", control = list(maxit = 3000, reltol = 1e-15, ndeps = rep(1e-5, length(nm))))
  th <- setNames(o$par, nm); g0 <- function(v) { t2 <- th; t2[c("a0", "log_lam0")] <- v; -f(t2) }
  o0 <- optim(c(atanh(0.65), th[["log_lam0"]]), g0, method = "Nelder-Mead", control = list(reltol = 1e-12, maxit = 500))
  if (-o0$value > -o$value) { th[c("a0", "log_lam0")] <- o0$par
    o2 <- optim(th, function(t) -f(t), method = "BFGS", control = list(maxit = 2000, reltol = 1e-15, ndeps = rep(1e-5, length(nm))))
    if (-o2$value > -o0$value) th <- setNames(o2$par, nm) }
  for (k in 1:10) { o3 <- optim(th, function(t) -f(t), method = "BFGS", control = list(maxit = 2000, reltol = 1e-15, ndeps = rep(1e-5, length(nm))))
    gain <- -o3$value - f(th); if (gain > 0) th <- setNames(o3$par, nm); if (gain < 1e-9) break }   # polish: restart BFGS until no gain
  th <- reslik_newton(f, th)                                            # final Newton steps (BFGS stops ~1e-4 from the optimum)
  list(theta = th, ll = f(th), conv = o$convergence) }
## Newton polish with central-difference gradient (h = 1e-4) and Hessian (h = 1e-3); a step is taken only if it does
## not lower the log-likelihood; stops when the step is below 1e-9 or after `it` steps
reslik_newton <- function(f, th, it = 30) { k <- length(th); nm <- names(th)
  for (i in seq_len(it)) { f0 <- f(th); E <- diag(k)
    g <- sapply(1:k, function(a) (f(th + 1e-4 * E[a, ]) - f(th - 1e-4 * E[a, ])) / 2e-4); H <- matrix(0, k, k); h <- 1e-3
    for (a in 1:k) for (b in a:k) H[a, b] <- H[b, a] <- (f(th + h * (E[a, ] + E[b, ])) - f(th + h * (E[a, ] - E[b, ])) - f(th - h * (E[a, ] - E[b, ])) + f(th - h * (E[a, ] + E[b, ]))) / (4 * h^2)
    st <- tryCatch(-solve(H, g), error = function(e) NULL); if (is.null(st) || any(!is.finite(st))) break
    t2 <- setNames(th + st, nm); if (f(t2) < f0) break; th <- t2; if (max(abs(st)) < 1e-9) break }
  th }
reslik_psi <- function(th) { p <- star_eta_to_psi(th[ETA_NAMES_I])
  c(p[c("b100", "b010", "b110", "b001", "b011", "b101", "b111")], phi0 = tanh(th[["a0"]]), sigma_q = exp(th[["log_sq"]]), kappa1 = exp(th[["log_kap1"]])) }
