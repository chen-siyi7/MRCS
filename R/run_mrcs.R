## =====================================================================
## run_mrcs.R  --  MRCS simulation driver (run this in RStudio)
##
## HOW TO USE
##   1. Put mrcs_core.R in the same folder as this file.
##   2. Open this file in RStudio and click "Source" (or run line by line).
##   3. Results print to the console and are written to ./mrcs_results/.
##
## mixIE  (Lin, Deng & Pan 2021 -- the closest mixture precursor)
##   This is a REAL package and is called directly (no placeholder). Install:
##       install.packages("remotes")
##       remotes::install_github("ZhaotongL/mixIE")
##   Then set INCLUDE_MIXIE <- TRUE below. The mixIE-vs-MRCS contrast is the
##   key novelty check: mixIE has the valid/invalid mixture but NOT the
##   winner's-curse / weak-instrument corrections, so MRCS should win in the
##   many-weak-instrument regime (scenarios W1-W3 below) and roughly tie when
##   instruments are strong (scenario STR).
##
## SPEED
##   NREP and the scenario list below control runtime. 500 reps over the main
##   scenarios is a few minutes single-core. Drop NREP to 100 for a quick look,
##   or set RUN_PARALLEL <- TRUE to use multiple cores (needs future.apply).
## =====================================================================

## ---- locate and source the core --------------------------------------
this_dir <- tryCatch(dirname(rstudioapi::getSourceEditorContext()$path),
                     error = function(e) getwd())
if (!file.exists(file.path(this_dir, "mrcs_core.R")))
  this_dir <- getwd()
source(file.path(this_dir, "mrcs_core.R"))

## ---- settings ---------------------------------------------------------
NREP         <- 500          # Monte Carlo replicates per scenario
SEED         <- 20240601
RUN_PARALLEL <- FALSE        # TRUE -> use future.apply across cores
INCLUDE_MIXIE <- FALSE       # include mixIE column (needs the mixIE package)
OUTDIR       <- file.path(this_dir, "..", "results")
dir.create(OUTDIR, showWarnings = FALSE)

## GWAS-scale design (matches the manuscript simulation)
DESIGN <- list(p = 50000, frac_causal = 0.01, h2 = 2e-4,
               nX = 1e5, nY = 1e5, eta = 1, lambda = 4.42)
BETA0 <- 0.3

## scenario constructor
mk <- function(label, pi_inv, mu, bal = FALSE, ov = 0, kappa = 3)
  list(label = label, pi_inv = pi_inv, mu_alpha = mu, balanced = bal,
       overlap = ov, kappa = kappa, beta0 = BETA0)

## main scenarios: S0 = no pleiotropy; P1-P7 directional; P8 weak-signal
MAIN <- list(
  mk("S0", 0.0, 0.000),
  mk("P1", 0.2, 0.010), mk("P2", 0.3, 0.010), mk("P3", 0.4, 0.010),
  mk("P4", 0.5, 0.010), mk("P5", 0.6, 0.010),
  mk("P6", 0.3, 0.015), mk("P7", 0.4, 0.015),
  mk("P8", 0.2, 0.005)
)
## sensitivity scenarios (optional; RIVW vs MRCS only by default)
SENS <- list(
  mk("B1", 0.4, 0.010, bal = TRUE), mk("B2", 0.3, 0.015, bal = TRUE),
  mk("O1", 0.3, 0.010, ov = 0.3),   mk("O2", 0.4, 0.010, ov = 0.5),
  mk("H1", 0.7, 0.010, kappa = 0),  mk("H2", 0.8, 0.010, kappa = 0),
  mk("F1", 0.6, 0.010),             mk("F2", 0.7, 0.010)
)

## mixIE-discriminating scenarios: directional pleiotropy held fixed (30% invalid,
## mu_alpha=0.010) while instrument strength (h2) is swept from weak to strong by
## varying the per-SNP effect h2. mixIE uses RAW estimates -> should bias toward
## null as instruments weaken; MRCS's RB corrections should hold. STR = strong
## instruments where the two should roughly agree.
mkh <- function(label, h2) {
  s <- mk(label, 0.3, 0.010); s$h2_override <- h2; s
}
DISC <- list(
  mkh("W1", 1.0e-4),   # weak
  mkh("W2", 1.5e-4),
  mkh("W3", 2.0e-4),   # = main design
  mkh("STR", 6.0e-4)   # strong
)

## ---- one replicate: returns a named vector of (beta, se) per method ---
one_rep <- function(scn, methods) {
  design <- DESIGN
  if (!is.null(scn$h2_override)) design$h2 <- scn$h2_override
  d0 <- generate_data(scn, design)
  if (is.null(d0)) return(NULL)
  out <- list()
  ## --- Instrument set for the baseline estimators (IVW/RIVW/mixIE) --------
  ## FAIR_UNFILTERED = TRUE  : IVW/RIVW/mixIE see the same UNFILTERED selected
  ##   set that MRCS sees (MRCS reverts to unfiltered RIVW and applies kappa
  ##   only internally for its guard). This is the fair, like-for-like
  ##   comparison and the recommended setting: pre-filtering RIVW would discard
  ##   the near-threshold weak instruments that the rerandomized correction is
  ##   designed to rescue.
  ## FAIR_UNFILTERED = FALSE : legacy behavior (baseline estimators on the
  ##   kappa-filtered set). Kept only for reproducing the older tables.
  FAIR_UNFILTERED <- TRUE
  dbase <- if (FAIR_UNFILTERED) d0 else apply_filter(d0, scn$kappa)
  if (nrow(dbase) < 5) return(NULL)
  if ("IVW"  %in% methods) { f <- est_ivw_naive(dbase); out$IVW  <- c(f$beta, f$se) }
  if ("RIVW" %in% methods) { f <- est_rivw(dbase);      out$RIVW <- c(f$beta, f$se) }
  ## mixIE uses RAW estimates (its own design) on the same set
  if ("mixIE" %in% methods) { f <- est_mixie(dbase, n_out = design$nY)
                              out$mixIE <- c(f$beta, f$se) }
  ## MRCS (v2) takes the UNFILTERED selected set and filters internally
  if ("MRCS" %in% methods) {
    f <- est_mrcs_v2(d0, kappa = scn$kappa)
    out$MRCS <- c(f$beta, f$se)
    attr(out, "diag") <- c(act = as.numeric(f$activated),
                           stable = ifelse(is.na(f$stable), 1, f$stable))
  }
  out
}

## ---- run a block of scenarios ----------------------------------------
run_block <- function(scenarios, methods) {
  rows <- list()
  for (scn in scenarios) {
    set.seed(SEED)
    if (RUN_PARALLEL && requireNamespace("future.apply", quietly = TRUE)) {
      reps <- future.apply::future_lapply(seq_len(NREP),
                function(i) one_rep(scn, methods),
                future.seed = TRUE)
    } else {
      reps <- lapply(seq_len(NREP), function(i) one_rep(scn, methods))
    }
    reps <- Filter(Negate(is.null), reps)
    for (m in methods) {
      M <- do.call(rbind, lapply(reps, function(x) x[[m]]))
      if (is.null(M)) next
      b <- M[, 1]; se <- M[, 2]
      rows[[length(rows) + 1L]] <- data.frame(
        Scenario = scn$label, Method = m,
        Bias     = mean(b - scn$beta0, na.rm = TRUE),
        EmpSD    = sd(b, na.rm = TRUE),
        Coverage = mean(abs(b - scn$beta0) <= 1.96 * se, na.rm = TRUE),
        RMSE     = sqrt(mean((b - scn$beta0)^2, na.rm = TRUE))
      )
    }
    cat(sprintf("  done %s (%d usable reps)\n", scn$label, length(reps)))
  }
  do.call(rbind, rows)
}

## ---- run -------------------------------------------------------------
main_methods <- c("IVW", "RIVW",
                  if (INCLUDE_MIXIE) "mixIE",
                  "MRCS")

cat("Running MAIN scenarios (", NREP, "reps each ) ...\n", sep = "")
main_res <- run_block(MAIN, main_methods)

cat("Running SENSITIVITY scenarios ...\n")
sens_res <- run_block(SENS, c("RIVW", "MRCS"))

## mixIE-discriminating block: only meaningful with mixIE present
disc_res <- NULL
if (INCLUDE_MIXIE) {
  cat("Running mixIE-DISCRIMINATING scenarios (weak->strong instruments) ...\n")
  disc_res <- run_block(DISC, c("RIVW", "mixIE", "MRCS"))
}

## ---- pretty print + save ---------------------------------------------
fmt <- function(df) {
  df$Bias     <- sprintf("% .4f", df$Bias)
  df$EmpSD    <- sprintf("%.4f",  df$EmpSD)
  df$Coverage <- sprintf("%.3f",  df$Coverage)
  df$RMSE     <- sprintf("%.4f",  df$RMSE)
  df
}
cat("\n================  MAIN RESULTS  ================\n")
print(fmt(main_res), row.names = FALSE)
cat("\n=============  SENSITIVITY RESULTS  ============\n")
print(fmt(sens_res), row.names = FALSE)
if (!is.null(disc_res)) {
  cat("\n====  mixIE vs MRCS: WEAK->STRONG INSTRUMENTS  ====\n")
  cat("(W1 weakest .. STR strongest; same 30% directional pleiotropy)\n")
  print(fmt(disc_res), row.names = FALSE)
}

write.csv(main_res, file.path(OUTDIR, "main_results.csv"), row.names = FALSE)
write.csv(sens_res, file.path(OUTDIR, "sensitivity_results.csv"), row.names = FALSE)
if (!is.null(disc_res))
  write.csv(disc_res, file.path(OUTDIR, "mixie_discriminating_results.csv"), row.names = FALSE)
cat("\nSaved CSVs to", OUTDIR, "\n")

## ---- single real-data-style call (template) --------------------------
## To run MRCS on your own harmonized summary stats, build a data.frame with
## columns ghat, Ghat, sigmaX, sigmaY (and gamma,k if known) then:
##   d  <- your_data_frame
##   d  <- cbind(d, do.call(cbind, rb_step(d$ghat, d$sigmaX[1], 1, 4.42)))  # adds gRB,vhatRB
##   fit <- est_mrcs_v2(d, kappa = 3)
##   gate <- gate_diagnostic(apply_filter(d,3), fit$beta, fit$mu_alpha, fit$pi)
##   c(beta = fit$beta, se = fit$se, activated = fit$activated, outside = gate$outside)
