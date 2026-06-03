## =====================================================================
## diagnose_activation.R  --  why does the MRCS guard activate, and is the
## "invalid" component absorbing genuine causal signal or real pleiotropy?
##
## Run AFTER you can fetch from OpenGWAS (token set). It re-pulls the two
## analyses, fits MRCS, recomputes per-instrument responsibilities tau_j from
## the fitted (beta, mu, pi), and runs three discriminating diagnostics:
##
##   (D1) Responsibility distribution: is the invalid set a clean subset or is
##        tau smeared across many instruments?
##   (D2) PROPORTIONALITY TEST (the key one): for the flagged-invalid
##        instruments, is the outcome effect still proportional to the exposure
##        effect (Gamma ~ gamma through the origin)?  If invalid-set
##        Gamma/gamma ratios cluster near the SAME slope as the valid set, the
##        mixture is misreading genuine causal heterogeneity as pleiotropy.
##        If the invalid set shows a roughly CONSTANT outcome shift independent
##        of gamma, that is the signature of true directional pleiotropy.
##   (D3) Leverage: are the reclassified-invalid SNPs the strong instruments
##        (high |gamma|/se)?  Removing strong instruments is what collapses the
##        slope toward the null.
##
## Prints a verdict per analysis. Writes nothing.
## =====================================================================

this_dir <- tryCatch(dirname(rstudioapi::getSourceEditorContext()$path),
                     error = function(e) getwd())
if (!file.exists(file.path(this_dir, "mrcs_core.R"))) this_dir <- getwd()
options(MRCS_APP_NORUN = TRUE)                       # source funcs only, do not run
source(file.path(this_dir, "run_application.R"))   # gives fetch_from_opengwas, build_mr_df, etc.

## recompute per-instrument responsibilities from the fitted mixture
responsibilities <- function(dat, beta, mu, pi, sigma_alpha2 = 0) {
  s  <- sign(dat$gRB); gt <- abs(dat$gRB); Gt <- s * dat$Ghat
  v  <- dat$vhatRB; sY <- dat$sigmaY
  s0 <- sqrt(sY^2 + beta^2 * v)
  s1 <- sqrt(sY^2 + sigma_alpha2 + beta^2 * v)
  f0 <- dnorm(Gt, beta * gt, s0)
  f1 <- dnorm(Gt, mu + beta * gt, s1)
  tau <- pi * f1 / pmax((1 - pi) * f0 + pi * f1, 1e-300)
  list(tau = tau, gt = gt, Gt = Gt, v = v, sY = sY)
}

diagnose <- function(exposure_id, outcome_id, tag) {
  cat("\n=====================================================\n")
  cat(tag, "\n=====================================================\n")
  tab <- fetch_from_opengwas(exposure_id, outcome_id)
  if (is.null(tab)) { cat("fetch failed; set OPENGWAS_JWT and retry.\n"); return(invisible()) }
  d  <- build_mr_df(tab)
  df <- apply_filter(d, KAPPA)
  fit <- est_mrcs_v2(d, kappa = KAPPA)
  cat(sprintf("instruments: %d ; MRCS beta=%.3f (RIVW=%.3f, IVW=%.3f)\n",
              nrow(df), fit$beta, est_rivw(d)$beta, est_ivw_naive(d)$beta))
  cat(sprintf("guard activated=%s  mu_alpha=%.4f  pi=%.3f\n",
              isTRUE(fit$activated), fit$mu_alpha, fit$pi))
  if (!isTRUE(fit$activated) || fit$pi == 0) {
    cat("guard did not activate; nothing to dissect.\n"); return(invisible())
  }

  R <- responsibilities(df, fit$beta, fit$mu_alpha, fit$pi)
  tau <- R$tau; gt <- R$gt; Gt <- R$Gt
  invalid <- tau > 0.5
  cat(sprintf("\n(D1) responsibilities: %d/%d flagged invalid (tau>0.5); ",
              sum(invalid), length(tau)))
  cat(sprintf("tau quartiles %.2f/%.2f/%.2f\n",
              quantile(tau,.25), median(tau), quantile(tau,.75)))

  ## (D2) PROPORTIONALITY TEST -------------------------------------------
  ## Wald ratios Gamma/gamma per instrument. Under pure causal effect they
  ## scatter around beta. Under directional pleiotropy the INVALID set has a
  ## constant additive shift mu, so Gamma = beta*gamma + mu and the ratio
  ## Gamma/gamma INCREASES as gamma -> 0 (the shift dominates weak instruments).
  ## Under misread causal heterogeneity the invalid set ratios stay near a
  ## common slope (no systematic dependence on gamma).
  wald <- Gt / gt
  cat("\n(D2) proportionality test (Wald ratio Gamma/gamma):\n")
  cat(sprintf("   valid set   : median ratio %.3f (IQR %.3f-%.3f), n=%d\n",
              median(wald[!invalid]), quantile(wald[!invalid],.25),
              quantile(wald[!invalid],.75), sum(!invalid)))
  cat(sprintf("   invalid set : median ratio %.3f (IQR %.3f-%.3f), n=%d\n",
              median(wald[invalid]), quantile(wald[invalid],.25),
              quantile(wald[invalid],.75), sum(invalid)))
  ## does the invalid-set ratio depend on instrument strength gamma?
  ## regress wald ~ 1/gt on the invalid set: a strong positive slope means the
  ## additive-shift (pleiotropy) signature; ~0 slope means misread heterogeneity
  if (sum(invalid) >= 5) {
    fit_inv <- lm(wald[invalid] ~ I(1/gt[invalid]))
    sl <- coef(fit_inv)[2]; pv <- summary(fit_inv)$coefficients[2,4]
    cat(sprintf("   invalid ratio vs 1/gamma slope = %.4f (p=%.3f)\n", sl, pv))
    cat(sprintf("   -> %s\n",
        if (!is.na(pv) && pv < 0.05 && sl > 0)
          "ratio rises as gamma shrinks: ADDITIVE-SHIFT (pleiotropy) signature"
        else
          "ratio ~flat in gamma: looks like MISREAD CAUSAL HETEROGENEITY"))
  }

  ## (D3) leverage: are invalid SNPs the strong instruments? ---------------
  strength <- gt / sqrt(R$v)
  cat("\n(D3) instrument strength of flagged sets (|gamma_RB|/sd):\n")
  cat(sprintf("   valid set   : median strength %.2f\n", median(strength[!invalid])))
  cat(sprintf("   invalid set : median strength %.2f\n", median(strength[invalid])))
  cat(sprintf("   -> invalid set is %s the valid set\n",
      if (median(strength[invalid]) > median(strength[!invalid])) "STRONGER than" else "weaker than"))

  ## slope if we DROP the invalid set entirely (IVW on valid-only)
  dv <- df[!invalid, , drop = FALSE]
  if (nrow(dv) >= 5) {
    b_valid_only <- est_ivw_naive(dv)$beta
    cat(sprintf("\n   IVW on valid-only set: beta=%.3f (vs full IVW %.3f, MRCS %.3f)\n",
                b_valid_only, est_ivw_naive(d)$beta, fit$beta))
  }
  invisible()
}

diagnose("ieu-a-300", "ieu-a-798",        "LDL -> CHD")
diagnose("ieu-b-40",  "ebi-a-GCST006867", "BMI -> T2D")
