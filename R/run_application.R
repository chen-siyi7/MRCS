## =====================================================================
## run_application.R  --  MRCS on real two-sample GWAS summary statistics.
##
## Two analyses, mirroring the Applications section:
##   PRIMARY:  LDL cholesterol (exposure)  ->  coronary heart disease (outcome)
##   CONTRAST: body mass index   (exposure)  ->  type 2 diabetes        (outcome)
##
## For each analysis the script reports, for IVW-naive, RIVW, RIVW-Q
## (heterogeneity-robust, the recommended default), mixIE, and MRCS:
##   point estimate, SE, 95% CI, number of instruments, and (MRCS) the guard
##   decision and the residual-symmetry diagnostic.  Results are written to
##   ../results/application_<tag>.csv  and printed.
##
## You provide a harmonized instrument table per analysis (see DATA FORMAT).
## Nothing here is fabricated: if a file is missing the analysis is skipped
## with a message; replace the file paths with your harmonized data.
##
## Run:  source mrcs_core.R is automatic; then source this file.
## =====================================================================

this_dir <- tryCatch(dirname(rstudioapi::getSourceEditorContext()$path),
                     error = function(e) getwd())
if (!file.exists(file.path(this_dir, "mrcs_core.R"))) this_dir <- getwd()
source(file.path(this_dir, "mrcs_core.R"))
OUTDIR <- file.path(this_dir, "..", "results"); dir.create(OUTDIR, showWarnings = FALSE)

## ---------------------------------------------------------------------
## DATA FORMAT  (one CSV per analysis, already harmonized + LD-clumped)
## Required columns, one row per instrument SNP:
##   SNP        rsID (character, optional but recommended)
##   beta_exp   SNP-exposure effect estimate (gamma-hat), on the SAME allele
##   se_exp     standard error of beta_exp
##   beta_out   SNP-outcome effect estimate (Gamma-hat), SAME effect allele
##   se_out     standard error of beta_out
## Harmonization you must do BEFORE this script (standard TwoSampleMR steps):
##   - effect alleles aligned between exposure and outcome GWAS
##   - palindromic SNPs resolved or dropped
##   - LD clumping (e.g. r^2 < 0.001, 10 Mb) so instruments are independent
##   - selection at genome-wide significance in the EXPOSURE GWAS
##     (this is the winner's-curse-inducing step MRCS corrects)
## ---------------------------------------------------------------------

## selection threshold actually used, on the z scale.
## Genome-wide significance p < 5e-8  <=>  |z| > LAMBDA.
LAMBDA <- qnorm(5e-8 / 2, lower.tail = FALSE)   # = 5.4513...
ETA    <- 1                                     # rerandomization scale (paper default)
KAPPA  <- 3                                     # weak-instrument filter (paper default)
NBOOT  <- 1000                                  # bootstrap reps for MRCS CI

## ---------------------------------------------------------------------
## OpenGWAS access token (REQUIRED for the OpenGWAS fetch path).
## Get a free token at https://api.opengwas.io, then UNCOMMENT the line
## below and paste your token. Run this BEFORE the analyses execute.
## Do NOT commit your real token (this repo's .gitignore excludes *token*
## and .Renviron for that reason).
## ---------------------------------------------------------------------
# Sys.setenv(OPENGWAS_JWT = "paste_your_jwt_here")

## ---------------------------------------------------------------------
## OPTION 1: fetch directly from IEU OpenGWAS via TwoSampleMR.
## Both analyses use OpenGWAS. Dataset IDs:
##   LDL cholesterol (exposure, GLGC/Willer 2013)  : "ieu-a-300"
##   coronary heart disease (outcome, Nikpay 2015) : "ieu-a-798"
##   body mass index (exposure, Yengo 2018 GIANT)  : "ieu-b-40"
##   type 2 diabetes (outcome, Mahajan 2018 EUR)   : "ebi-a-GCST006867"
## A local CSV of the same name is used as a fallback if the API is unreachable.
## OpenGWAS now requires a free token (jwt). Get one at https://api.opengwas.io
## and set it with:  Sys.setenv(OPENGWAS_JWT = "your_token")  before sourcing,
## or ieugwasr will prompt. Install once:
##   install.packages("remotes")
##   remotes::install_github("MRCIEU/TwoSampleMR")
##
## fetch_from_opengwas() returns a data.frame with columns
## SNP, beta_exp, se_exp, beta_out, se_out  (already harmonized + clumped),
## i.e. exactly what build_mr_df() consumes. Returns NULL on any failure so
## the script can fall back to a local CSV.
## ---------------------------------------------------------------------
fetch_from_opengwas <- function(exposure_id, outcome_id,
                                 p_thresh = 5e-8, clump = TRUE) {
  if (!requireNamespace("TwoSampleMR", quietly = TRUE)) {
    message("  TwoSampleMR not installed; cannot fetch from OpenGWAS.")
    return(NULL)
  }
  out <- tryCatch({
    ## genome-wide-significant, LD-clumped instruments from the EXPOSURE GWAS
    exp_dat <- TwoSampleMR::extract_instruments(
      outcomes = exposure_id, p1 = p_thresh, clump = clump)
    if (is.null(exp_dat) || nrow(exp_dat) < 5) stop("too few instruments")
    ## those SNPs' effects in the OUTCOME GWAS
    out_dat <- TwoSampleMR::extract_outcome_data(
      snps = exp_dat$SNP, outcomes = outcome_id)
    ## allele-harmonize exposure and outcome (action=2: align, drop ambiguous)
    har <- TwoSampleMR::harmonise_data(exp_dat, out_dat, action = 2)
    har <- har[har$mr_keep, , drop = FALSE]
    data.frame(SNP      = har$SNP,
               beta_exp = har$beta.exposure,
               se_exp   = har$se.exposure,
               beta_out = har$beta.outcome,
               se_out   = har$se.outcome,
               stringsAsFactors = FALSE)
  }, error = function(e) { message("  OpenGWAS fetch failed: ", conditionMessage(e)); NULL })
  out
}

## ---------------------------------------------------------------------
## Build the internal data.frame the estimators expect, from a harmonized
## instrument table. Adds the rerandomized columns gRB, vhatRB per SNP.
## Key point: selection is on the z-statistic ghat/sigmaX, so on the
## standardized scale the truncation cutoff is the constant LAMBDA, and the
## RB correction can be applied per SNP with each SNP's own sigmaX.
## ---------------------------------------------------------------------
build_mr_df <- function(tab) {
  stopifnot(all(c("beta_exp","se_exp","beta_out","se_out") %in% names(tab)))
  ghat   <- tab$beta_exp
  sigmaX <- tab$se_exp
  Ghat   <- tab$beta_out
  sigmaY <- tab$se_out
  ## per-SNP rerandomized estimator and its variance.
  ## standardized signal u_j = ghat_j/(sigmaX_j*eta); cutoff c = LAMBDA/eta.
  u  <- ghat / (sigmaX * ETA)
  cc <- LAMBDA / ETA
  z      <- zeta_fn(u, cc)
  gRB    <- ghat - (sigmaX / ETA) * z
  Vini   <- sigmaX^2 * (1 + ETA^2) / ETA^2
  Sigma2 <- (sigmaX / ETA)^2 * sigma2_tr(u, cc)
  vhatRB <- pmax(Vini - Sigma2, 1e-12)
  data.frame(SNP = if ("SNP" %in% names(tab)) tab$SNP else seq_along(ghat),
             ghat = ghat, Ghat = Ghat, sigmaX = sigmaX, sigmaY = sigmaY,
             gRB = gRB, vhatRB = vhatRB)
}

ci <- function(b, se) sprintf("[%.3f, %.3f]", b - 1.96*se, b + 1.96*se)

## ---------------------------------------------------------------------
## Parametric bootstrap CI for MRCS (resamples summary stats, reruns the
## whole filter/guard/mixture pipeline). This is the interval recommended
## in the paper; the plug-in SE is reported too as a check.
## ---------------------------------------------------------------------
mrcs_bootstrap <- function(tab, nboot = NBOOT, seed = 1) {
  set.seed(seed)
  bs <- numeric(nboot); act <- logical(nboot)
  for (b in seq_len(nboot)) {
    rb_exp <- rnorm(nrow(tab), tab$beta_exp, tab$se_exp)
    rb_out <- rnorm(nrow(tab), tab$beta_out, tab$se_out)
    tb <- tab; tb$beta_exp <- rb_exp; tb$beta_out <- rb_out
    ## re-select at genome-wide significance in the resampled EXPOSURE sample
    keep <- abs(tb$beta_exp / tb$se_exp) > LAMBDA
    if (sum(keep) < 5) { bs[b] <- NA; act[b] <- NA; next }
    d <- build_mr_df(tb[keep, , drop = FALSE])
    fit <- tryCatch(est_mrcs_v2(d, kappa = KAPPA), error = function(e) NULL)
    bs[b]  <- if (is.null(fit)) NA else fit$beta
    act[b] <- if (is.null(fit)) NA else isTRUE(fit$activated)
  }
  ok <- is.finite(bs)
  c(se = sd(bs[ok]), lo = quantile(bs[ok], 0.025, names = FALSE),
    hi = quantile(bs[ok], 0.975, names = FALSE), nboot = sum(ok),
    act_rate = mean(act[ok], na.rm = TRUE))
}

## ---------------------------------------------------------------------
## Run all four estimators on one analysis and assemble a results table.
## ---------------------------------------------------------------------
run_analysis <- function(file = NULL, tag, exposure, outcome,
                         exposure_id = NULL, outcome_id = NULL) {
  tab <- NULL
  ## prefer a direct OpenGWAS pull if IDs are given
  if (!is.null(exposure_id) && !is.null(outcome_id)) {
    cat(sprintf("\n[%s] fetching from OpenGWAS: %s -> %s ...\n",
                tag, exposure_id, outcome_id))
    tab <- fetch_from_opengwas(exposure_id, outcome_id)
  }
  ## fall back to a local harmonized CSV
  if (is.null(tab)) {
    if (is.null(file) || !file.exists(file)) {
      cat(sprintf("[skip] %s: no OpenGWAS data and no local file (%s).\n",
                  tag, if (is.null(file)) "none given" else file))
      return(invisible(NULL))
    }
    tab <- read.csv(file)
  }
  d   <- build_mr_df(tab)
  df  <- apply_filter(d, KAPPA)
  cat(sprintf("\n==== %s: %s -> %s ====\n", tag, exposure, outcome))
  cat(sprintf("selected instruments: %d ; after kappa=%g filter: %d\n",
              nrow(d), KAPPA, nrow(df)))

  ivw  <- est_ivw_naive(d)
  rivw <- est_rivw(d)
  rivwQ <- est_rivw_Q(d)                       # recommended default (het-robust)
  mr   <- est_mrcs_v2(d, kappa = KAPPA)
  mix  <- tryCatch(est_mixie(d), error = function(e) list(beta = NA_real_, se = NA_real_))
  bse  <- mrcs_bootstrap(tab)

  ## residual-symmetry diagnostic / guard decision
  gate <- tryCatch(
    gate_diagnostic(df, mr$beta, mr$mu_alpha, mr$pi),
    error = function(e) NULL)

  res <- data.frame(
    Method   = c("IVW-naive","RIVW","RIVW-Q","mixIE","MRCS"),
    Estimate = c(ivw$beta, rivw$beta, rivwQ$beta, mix$beta, mr$beta),
    SE       = c(ivw$se, rivw$se, rivwQ$se, mix$se,
                 ifelse(is.finite(bse["se"]), bse["se"], mr$se)),
    n_instr  = c(nrow(d), nrow(d), nrow(d), nrow(d), nrow(df)),
    stringsAsFactors = FALSE)
  res$CI95 <- ci(res$Estimate, res$SE)

  print(res, row.names = FALSE, digits = 3)
  cat(sprintf("RIVW-Q overdispersion phi=%.2f (Q/df); SE inflation x%.2f\n",
              rivwQ$phi, sqrt(rivwQ$phi)))
  cat(sprintf("MRCS guard: %s  (mu_alpha=%.4f, pi=%.3f)\n",
              ifelse(isTRUE(mr$activated), "ACTIVATED (mixture)",
                     "reverted to RIVW"), mr$mu_alpha, mr$pi))
  cat(sprintf("MRCS bootstrap 95%% CI [%.3f, %.3f] (%d reps; guard activated in %.0f%% of resamples)\n",
              bse["lo"], bse["hi"], bse["nboot"], 100 * bse["act_rate"]))
  if (!is.null(gate) && is.finite(gate$q))
    cat(sprintf("residual-symmetry diagnostic: q=%.2f, p_binom=%.3f, p_skew=%.3f -> MRCS %s\n",
                gate$q, gate$p_binom, gate$p_skew,
                ifelse(isTRUE(gate$outside),
                       "OUTSIDE operating envelope (prefer RIVW)",
                       "inside operating envelope")))

  res$exposure <- exposure; res$outcome <- outcome; res$analysis <- tag
  res$guard <- ifelse(isTRUE(mr$activated), "activated", "reverted")
  out <- file.path(OUTDIR, sprintf("application_%s.csv", tag))
  write.csv(res, out, row.names = FALSE)
  cat("wrote", out, "\n")
  invisible(res)
}

## ---------------------------------------------------------------------
## THE TWO ANALYSES.
## Each tries OpenGWAS first (needs internet + a free OPENGWAS_JWT token),
## then falls back to a local harmonized CSV of the same name.
## ---------------------------------------------------------------------
## PRIMARY: LDL -> CHD.  Exposure LDL (GLGC/Willer 2013, ieu-a-300); outcome
##          CHD (CARDIoGRAMplusC4D / Nikpay 2015, ieu-a-798). Directional
##          pleiotropy expected (lipid pathways), so the guard should ACTIVATE.
## Execute the analyses unless this file is being sourced only for its
## functions (set MRCS_APP_NORUN <- TRUE before source() to skip).
if (!isTRUE(getOption("MRCS_APP_NORUN")) &&
    !identical(Sys.getenv("MRCS_APP_NORUN"), "TRUE")) {
run_analysis(exposure_id = "ieu-a-300", outcome_id = "ieu-a-798",
             file = file.path(this_dir, "ldl_chd_instruments.csv"),
             tag = "LDL_CHD", exposure = "LDL cholesterol",
             outcome = "coronary heart disease")

## CONTRAST: BMI -> T2D. Fully OpenGWAS-based.
##   exposure BMI : "ieu-b-40"          (Yengo 2018, GIANT, ~681k EUR)
##   outcome  T2D : "ebi-a-GCST006867"  (Mahajan 2018, DIAMANTE EUR,
##                                        BMI-UNADJUSTED; 74,124 ca / 824,006 co)
## Near-zero Egger intercept expected, so the guard should DEFER to RIVW.
run_analysis(exposure_id = "ieu-b-40", outcome_id = "ebi-a-GCST006867",
             file = file.path(this_dir, "bmi_t2d_instruments.csv"),
             tag = "BMI_T2D", exposure = "body mass index",
             outcome = "type 2 diabetes")

cat("\nDone. Each analysis used OpenGWAS if reachable, else a local CSV with\n",
    "columns SNP, beta_exp, se_exp, beta_out, se_out (harmonized + LD-clumped).\n",
    sep="")
}
