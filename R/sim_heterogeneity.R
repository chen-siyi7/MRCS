## =====================================================================
## sim_heterogeneity.R  --  controlled test of the real-data failure mode.
##
## CLAIM under test: MRCS's location-shift mixture misclassifies valid
## instruments as "invalid" when valid instruments have HETEROGENEOUS causal
## magnitudes (a spread of true per-instrument beta_j), even with ZERO
## pleiotropy. The simulation isolates this by varying ONLY the dispersion of
## the true slope across instruments, holding pleiotropy at zero throughout.
##
## Design (pleiotropy-free in every cell, pi_invalid = 0):
##   true effect: Gamma_j = beta_j * gamma_j + noise,  beta_j ~ beta0 * exp(N(0, s^2))
##   s = 0    : homogeneous (classical MR assumption) -> MRCS should NOT activate
##   s > 0    : heterogeneous valid effects, still no pleiotropy
##              -> if the claim holds, MRCS activates spuriously and biases down
##
## Outputs (to ./mrcs_results/):
##   heterogeneity_sim.csv  : per-s results, all methods
##   heterogeneity.pdf      : bias + spurious-activation vs heterogeneity
##
## Run:  Rscript sim_heterogeneity.R
## =====================================================================

this_dir <- tryCatch(dirname(rstudioapi::getSourceEditorContext()$path),
                     error = function(e) getwd())
if (!file.exists(file.path(this_dir, "mrcs_core.R"))) this_dir <- getwd()
source(file.path(this_dir, "mrcs_core.R"))
OUTDIR <- file.path(this_dir, "..", "results"); dir.create(OUTDIR, showWarnings = FALSE)

LAMBDA <- qnorm(5e-8 / 2, lower.tail = FALSE)
ETA    <- 1
KAPPA  <- 3
NREP   <- 500
BETA0  <- 0.4

## heterogeneity grid: SD of log per-instrument slope. s=0 is classical MR.
S_GRID <- c(0, 0.1, 0.2, 0.3, 0.4, 0.5)

## build one pleiotropy-free dataset with slope dispersion s
gen_one <- function(s, p = 600, hsq_scale = 0.012, sx = 0.004, sy = 0.005) {
  gamma <- abs(rnorm(p, 0, hsq_scale)) + 0.003
  ghat  <- gamma + rnorm(p, 0, sx)
  sel   <- abs(ghat / sx) > LAMBDA            # genome-wide selection on exposure
  gamma <- gamma[sel]; ghat <- ghat[sel]; n <- length(gamma)
  if (n < 10) return(NULL)
  beta_j <- BETA0 * exp(rnorm(n, 0, s))       # heterogeneous TRUE slope, NO pleiotropy
  Ghat   <- beta_j * gamma + rnorm(n, 0, sy)
  ## RB-correct per SNP (selection on z, cutoff constant on standardized scale)
  u  <- ghat / (sx * ETA); cc <- LAMBDA / ETA
  gRB    <- ghat - (sx / ETA) * zeta_fn(u, cc)
  Vini   <- sx^2 * (1 + ETA^2) / ETA^2
  Sigma2 <- (sx / ETA)^2 * sigma2_tr(u, cc)
  data.frame(ghat = ghat, Ghat = Ghat, sigmaX = sx, sigmaY = sy,
             gRB = gRB, vhatRB = pmax(Vini - Sigma2, 1e-12))
}

run_cell <- function(s) {
  est <- list(IVW = c(), RIVW = c(), MRCS = c(), mixIE = c())
  act <- c(); pis <- c()
  have_mixie <- requireNamespace("mixIE", quietly = TRUE)
  for (r in seq_len(NREP)) {
    d <- gen_one(s); if (is.null(d)) next
    est$IVW  <- c(est$IVW,  est_ivw_naive(d)$beta)
    est$RIVW <- c(est$RIVW, est_rivw(d)$beta)
    fit <- tryCatch(est_mrcs_v2(d, kappa = KAPPA), error = function(e) NULL)
    if (!is.null(fit)) {
      est$MRCS <- c(est$MRCS, fit$beta)
      act <- c(act, isTRUE(fit$activated)); pis <- c(pis, fit$pi)
    }
    if (have_mixie) {
      mx <- tryCatch(est_mixie(d)$beta, error = function(e) NA_real_)
      if (is.finite(mx)) est$mixIE <- c(est$mixIE, mx)
    }
  }
  data.frame(
    s = s,
    bias_IVW  = mean(est$IVW)  - BETA0,
    bias_RIVW = mean(est$RIVW) - BETA0,
    bias_MRCS = mean(est$MRCS) - BETA0,
    bias_mixIE = if (length(est$mixIE)) mean(est$mixIE) - BETA0 else NA_real_,
    relbias_MRCS = (mean(est$MRCS) - BETA0) / BETA0 * 100,
    relbias_mixIE = if (length(est$mixIE)) (mean(est$mixIE) - BETA0)/BETA0*100 else NA_real_,
    activation_rate = mean(act),
    mean_pi = mean(pis))
}

cat("Running heterogeneity sweep (", length(S_GRID), "cells x", NREP, "reps)...\n")
res <- do.call(rbind, lapply(S_GRID, function(s) {
  cat("  s =", s, "\n"); run_cell(s) }))
print(res, row.names = FALSE, digits = 3)
write.csv(res, file.path(OUTDIR, "heterogeneity_sim.csv"), row.names = FALSE)

## ---- figure ----------------------------------------------------------
## The heterogeneity figure is produced by make_all_plots.R (single source of
## truth for all four manuscript figures, one consistent palette). This script
## only generates heterogeneity_sim.csv. To (re)build the figure after this run:
##     Rscript make_all_plots.R
cat("\nwrote heterogeneity_sim.csv to", OUTDIR,
    "\nNow run  Rscript make_all_plots.R  to build heterogeneity.pdf",
    "(and the other three figures).\n")
