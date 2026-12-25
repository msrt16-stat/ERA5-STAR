## =============================================================================
## spde_export_mesh.R -- (2026-12-19) deviation D4 of results_check/PREREG_SPDE_2026-12-18.md.
## Rebuilds the pilot mesh (inner max.edge 2 x h, same construction as spde_inla_fit.R) and exports the matrices the
## workspace Kalman filter needs, at the hyperparameter mode of the converged 60-day pilot fit. No INLA fit is run;
## this takes a few seconds.
## Usage (working directory = ERA5-STAR folder):  source("scripts/spde_export_mesh.R")
## Output: results_spde/spde_mesh_export.rds
## =============================================================================
suppressPackageStartupMessages({ library(INLA); library(fmesher); library(Matrix) })
inp <- readRDS(file.path("results_spde", "inla_input_2023.rds"))
coords <- cbind(x = inp$lon * 111.32 * cos(48.5 * pi / 180), y = inp$lat * 110.57)
hx <- 0.5 * 111.32 * cos(48.5 * pi / 180); hy <- 0.5 * 110.57; h <- sqrt(hx * hy)
W <- max(diff(range(coords[, 1])), diff(range(coords[, 2])))
mesh <- fm_mesh_2d_inla(loc.domain = coords, max.edge = c(2 * h, 5 * h), cutoff = 0.5 * h, offset = c(h, W / 3))
stopifnot(mesh$n == 1912)                               # the mesh of the converged pilot
theta <- c(log_prec_obs = 2.8640, log_range = 5.9259, log_sigma = 0.2803, rho_intern = 1.9794)   # INLA log, final rerun
r60 <- inp$r[1:60, ]; s_r <- sd(as.vector(sweep(r60, 2, colMeans(r60))))
spde <- inla.spde2.pcmatern(mesh, alpha = 2, prior.range = c(50, 0.05), prior.sigma = c(3 * s_r, 0.01))
Qs <- inla.spde2.precision(spde, theta = theta[c("log_range", "log_sigma")])
fem <- fm_fem(mesh, order = 2); As <- fm_basis(mesh, loc = coords)
saveRDS(list(theta = theta, Qs = Qs, C0 = fem$c0, G1 = fem$g1, G2 = fem$g2, As = As, nv = mesh$n,
             mesh_loc = mesh$loc, mesh_tv = mesh$graph$tv, coords = coords, h = h, W = W, s_r = s_r,
             session = sessionInfo()), file.path("results_spde", "spde_mesh_export.rds"))
cat("mesh vertices:", mesh$n, "| nnz(Qs):", length(Qs@x), "| wrote results_spde/spde_mesh_export.rds\n")
