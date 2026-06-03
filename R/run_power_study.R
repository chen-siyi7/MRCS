## =====================================================================
## run_power_study.R  --  power / type-I-error study for the power plots.
##
## Computes rejection rate of H0: beta = 0 (Wald test at 5%) across a grid of
## TRUE beta0, for IVW / RIVW / mixIE / MRCS, in three scenarios
## (S0 no pleiotropy, P2 moderate directional, P7 strong directional).
##
## Output: ./mrcs_results/power_all_methods.csv  with columns
##   Scenario, Method, beta0, Reject   (Reject in percent)
## -> feed this straight into the power plotting script.
##
## SETTINGS mirror run_mrcs.R. mixIE controlled by the same switch.
## Run AFTER you have mixIE installed if you want the mixIE curve:
##   remotes::install_github("ZhaotongL/mixIE")  ; INCLUDE_MIXIE <- TRUE
## =====================================================================

this_dir <- tryCatch(dirname(rstudioapi::getSourceEditorContext()$path),
                     error = function(e) getwd())
if (!file.exists(file.path(this_dir, "mrcs_core.R"))) this_dir <- getwd()
source(file.path(this_dir, "mrcs_core.R"))

## ---- settings --------------------------------------------------------
NREP_POWER   <- 500          # reps per (scenario, beta0) cell
SEED         <- 4040
INCLUDE_MIXIE<- FALSE        # set TRUE once mixIE is installed
USE_FILTER   <- TRUE         # TRUE = filtered/guarded (manuscript primary)
OUTDIR       <- file.path(this_dir, "..", "results")
dir.create(OUTDIR, showWarnings = FALSE)

DESIGN <- list(p = 50000, frac_causal = 0.01, h2 = 2e-4,
               nX = 1e5, nY = 1e5, eta = 1, lambda = 4.42)
BETA_GRID <- c(-0.10, -0.05, -0.02, 0, 0.02, 0.05, 0.10)

## scenario templates (beta0 is overwritten per grid point)
templates <- list(
  S0 = list(pi_inv = 0.0, mu_alpha = 0.000),
  P2 = list(pi_inv = 0.3, mu_alpha = 0.010),
  P7 = list(pi_inv = 0.4, mu_alpha = 0.015)
)
KAPPA <- if (USE_FILTER) 3 else 0

methods <- c("IVW", "RIVW",
             if (INCLUDE_MIXIE) "mixIE",
             "MRCS")

reject_at <- function(beta_hat, se) {
  if (is.na(beta_hat) || is.na(se) || se <= 0) return(NA)
  abs(beta_hat / se) > 1.96
}

rows <- list()
for (sc in names(templates)) {
  tpl <- templates[[sc]]
  for (b0 in BETA_GRID) {
    set.seed(SEED)
    scn <- list(label = sc, pi_inv = tpl$pi_inv, mu_alpha = tpl$mu_alpha,
                balanced = FALSE, overlap = 0, kappa = KAPPA, beta0 = b0)
    rej <- setNames(vector("list", length(methods)), methods)
    for (i in seq_len(NREP_POWER)) {
      d0 <- generate_data(scn, DESIGN); if (is.null(d0)) next
      ## Baseline estimators see the same UNFILTERED set as MRCS (see the
      ## note in run_mrcs.R); MRCS applies kappa only internally for its guard.
      if (nrow(d0) < 5) next
      if ("IVW"  %in% methods){f<-est_ivw_naive(d0); rej$IVW <-c(rej$IVW ,reject_at(f$beta,f$se))}
      if ("RIVW" %in% methods){f<-est_rivw(d0);      rej$RIVW<-c(rej$RIVW,reject_at(f$beta,f$se))}
      if ("mixIE"%in% methods){f<-est_mixie(d0,n_out=DESIGN$nY); rej$mixIE<-c(rej$mixIE,reject_at(f$beta,f$se))}
      if ("MRCS" %in% methods){f<-est_mrcs_v2(d0,kappa=KAPPA); rej$MRCS<-c(rej$MRCS,reject_at(f$beta,f$se))}
    }
    for (m in methods)
      rows[[length(rows)+1L]] <- data.frame(
        Scenario = sc, Method = m, beta0 = b0,
        Reject = 100 * mean(rej[[m]], na.rm = TRUE))
  }
  cat("done", sc, "\n")
}
power_df <- do.call(rbind, rows)
f <- file.path(OUTDIR, "power_all_methods.csv")
write.csv(power_df, f, row.names = FALSE)
cat("wrote", f, "\n")
print(power_df, row.names = FALSE)

if (!INCLUDE_MIXIE)
  cat("NOTE: mixIE curve omitted (set INCLUDE_MIXIE <- TRUE after installing mixIE).\n")
