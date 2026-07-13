## applications.R
## Two-sample applications on public IEU OpenGWAS data via TwoSampleMR, plus the
## weak-instrument sensitivity (coffee -> CHD). Requires the TwoSampleMR package
## and network access to OpenGWAS. No estimates are hardcoded.

## Harmonize an exposure/outcome pair at a chosen p-value threshold.
harmonize_pair <- function(exposure_id, outcome_id, pval = 5e-8,
                           clump_r2 = 0.001, clump_kb = 10000) {
  stopifnot(requireNamespace("TwoSampleMR", quietly = TRUE))
  inst <- TwoSampleMR::extract_instruments(exposure_id, p1 = pval,
                                           clump = TRUE, r2 = clump_r2,
                                           kb = clump_kb)
  outc <- TwoSampleMR::extract_outcome_data(inst$SNP, outcome_id)
  dat  <- TwoSampleMR::harmonise_data(inst, outc, action = 2)
  dat  <- dat[dat$mr_keep, ]
  list(gamma_hat = dat$beta.exposure, Gamma_hat = dat$beta.outcome,
       sX = dat$se.exposure, sY = dat$se.outcome, dat = dat)
}

## All estimators on one harmonized set. lambda defaults to the p=5e-8 cutoff.
run_application <- function(h, lambda = qnorm(1 - 5e-8 / 2), eta = 1, kappa = 3,
                            B = 500, seed = 1) {
  gh <- h$gamma_hat; Gh <- h$Gamma_hat; sX <- h$sX; sY <- h$sY
  set.seed(seed)
  f_ivw  <- ivw(gh, Gh, sX, sY)
  f_divw <- divw(gh, Gh, sX, sY)
  f_raps <- mr_raps_wrap(gh, Gh, sX, sY)
  f_rivw <- rivw(gh, Gh, sX, sY, lambda, eta)
  ci_rivw <- boot_rivw(gh, Gh, sX, sY,
                       function(a,b,c,d) rivw(a,b,c,d,lambda,eta), B = B)$ci
  f_mrcs  <- mrcs(gh, Gh, sX, sY, lambda, eta, kappa = kappa)
  ci_mrcs <- boot_rivw(gh, Gh, sX, sY,
                       function(a,b,c,d) mrcs(a,b,c,d,lambda,eta,kappa=kappa), B = B)$ci
  mk <- function(nm, b, se, lo, hi) data.frame(estimator = nm, beta = b, se = se,
                                               ci_lo = lo, ci_hi = hi, n = length(gh))
  out <- rbind(
    mk("IVW",     f_ivw$beta,  f_ivw$se,  f_ivw$beta  - 1.96*f_ivw$se,  f_ivw$beta  + 1.96*f_ivw$se),
    mk("dIVW",    f_divw$beta, f_divw$se, f_divw$beta - 1.96*f_divw$se, f_divw$beta + 1.96*f_divw$se),
    mk("MR-RAPS", f_raps$beta, f_raps$se, f_raps$beta - 1.96*f_raps$se, f_raps$beta + 1.96*f_raps$se),
    mk("RIVW",    f_rivw$beta, f_rivw$se, f_rivw$beta - 1.96*f_rivw$se, f_rivw$beta + 1.96*f_rivw$se),
    mk("RIVW-Q",  f_rivw$beta, f_rivw$se_Q, ci_rivw[1], ci_rivw[2]),
    mk("MRCS",    f_mrcs$beta, f_mrcs$se, ci_mrcs[1], ci_mrcs[2]))
  ## diagnostics for the two failure-mode checks in the paper
  diag <- NULL
  if (isTRUE(f_mrcs$activated) && !is.null(f_mrcs$tau)) {
    filt <- f_mrcs$filt; invset <- which(filt)[f_mrcs$tau > 0.5]
    strength <- abs(gh) / sX
    wald <- Gh / gh
    diag <- list(
      n_flagged = length(invset),
      median_strength_flagged = median(strength[invset]),
      median_strength_rest = median(strength[setdiff(which(filt), invset)]),
      median_wald_flagged = median(wald[invset]),
      median_wald_rest = median(wald[setdiff(which(filt), invset)]),
      ## refit IVW after deleting flagged: near-equality with MRCS => "only deleting"
      ivw_drop_flagged = ivw(gh[-invset], Gh[-invset], sX[-invset], sY[-invset])$beta)
  }
  list(table = out, mrcs_diag = diag, mrcs_fit = f_mrcs)
}

## Weak-instrument sensitivity: relax the exposure threshold and watch IVW attenuate.
run_weak_instrument <- function(exposure_id = "ukb-b-3957", outcome_id = "ieu-a-798",
                                thresholds = c(5e-8, 1e-6, 1e-5, 1e-4), eta = 1) {
  rows <- list()
  for (pv in thresholds) {
    h <- try(harmonize_pair(exposure_id, outcome_id, pval = pv), silent = TRUE)
    if (inherits(h, "try-error")) next
    lambda <- qnorm(1 - pv / 2)
    Fbar <- mean((h$gamma_hat / h$sX)^2)
    rows[[as.character(pv)]] <- data.frame(
      threshold = pv, K = length(h$gamma_hat), mean_F = Fbar,
      IVW = ivw(h$gamma_hat, h$Gamma_hat, h$sX, h$sY)$beta,
      RIVW = rivw(h$gamma_hat, h$Gamma_hat, h$sX, h$sY, lambda, eta)$beta)
  }
  do.call(rbind, rows)
}
