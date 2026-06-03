## =====================================================================
## run_winners_curse.R  --  how well is WINNER'S CURSE corrected?
##
## Isolates winner's curse (+ weak-instrument attenuation) by removing
## pleiotropy (pi_inv = 0), then sweeps instrument strength so that the
## fraction of selected instruments sitting NEAR the selection threshold
## (where truncation bias is worst) varies from large (weak h2) to small
## (strong h2). This mirrors the bias-vs-IV-proportion experiment in the
## RIVW paper (Ma, Wang & Wu 2023, Fig. 1).
##
## Methods compared:
##   IVW-naive      -- full winner's curse + attenuation (lower bound)
##   3-sample IVW   -- selection on an INDEPENDENT sample; winner's-curse-FREE
##                     reference (the "correctly corrected" target)
##   RIVW           -- rerandomization correction
##   mixIE          -- mixture, but on RAW estimates (no WC correction)  [optional]
##   MRCS           -- inherits RIVW's RB correction inside the mixture
##
## Metric: relative bias of beta-hat (bias / beta0), |bias|, and the mean
## winner's-curse inflation of the selected exposure estimates,
##   WC = mean( ghat_sel / gamma_sel )  over truly-nonnull selected SNPs,
## which is the direct measure of how inflated the selected gamma's are.
##
## Output: ./mrcs_results/winners_curse.csv
## =====================================================================

this_dir <- tryCatch(dirname(rstudioapi::getSourceEditorContext()$path),
                     error = function(e) getwd())
if (!file.exists(file.path(this_dir, "mrcs_core.R"))) this_dir <- getwd()
source(file.path(this_dir, "mrcs_core.R"))

## ---- settings --------------------------------------------------------
NREP          <- 500
SEED          <- 7070
INCLUDE_MIXIE <- FALSE      # set TRUE once mixIE is installed
BETA0         <- 0.3
OUTDIR        <- file.path(this_dir, "..", "results")
dir.create(OUTDIR, showWarnings = FALSE)

## Base design; we sweep h2 (per-SNP effect size). Smaller h2 -> more
## instruments near the cutoff -> stronger winner's curse.
BASE <- list(p = 50000, frac_causal = 0.01,
             nX = 1e5, nY = 1e5, eta = 1, lambda = 4.42)
H2_GRID <- c(6e-5, 1.0e-4, 1.5e-4, 2.5e-4, 5e-4)   # weak -> strong

## ---- three-sample IVW: winner's-curse-free reference -----------------
## Selection uses an INDEPENDENT exposure sample (fresh noise), estimation
## uses the original ghat. Because selection is independent of the estimate
## entering the IVW numerator/denominator, there is no winner's curse.
## We subtract sigmaX^2 in the denominator (dIVW-style) so the reference is
## also free of weak-instrument attenuation -- i.e. the ideal target.
gen_three_sample <- function(scn, design) {
  p <- design$p; nX <- design$nX; nY <- design$nY
  sigmaX <- 1/sqrt(nX); sigmaY <- 1/sqrt(nY)
  lambda <- design$lambda
  n_causal <- round(design$frac_causal * p)
  gamma <- numeric(p)
  idx <- sample.int(p, n_causal)
  gamma[idx] <- sqrt(design$h2) * sample(c(-1,1), n_causal, replace = TRUE)
  ghat  <- gamma + rnorm(p, 0, sigmaX)     # estimation-sample exposure est.
  ghat2 <- gamma + rnorm(p, 0, sigmaX)     # INDEPENDENT selection sample
  sel <- which(abs(ghat2 / sigmaX) > lambda)
  if (length(sel) < 5) return(NULL)
  Ghat <- BETA0 * gamma[sel] + rnorm(length(sel), 0, sigmaY)
  list(g = ghat[sel], G = Ghat, sx = sigmaX, sy = sigmaY,
       gamma = gamma[sel])
}
est_three_sample <- function(d) {
  w <- 1/d$sy^2
  D <- sum(w * (d$g^2 - d$sx^2))           # attenuation-corrected denominator
  beta <- sum(w * d$g * d$G) / D
  psi <- w * ((d$G - beta*d$g)*d$g + beta*d$sx^2)
  se <- sqrt(sum(psi^2)) / abs(D)
  list(beta = beta, se = se)
}

reject <- function(b, se) if (is.na(b)||is.na(se)||se<=0) NA else abs(b/se)>1.96

methods <- c("IVW", "3-sample", "RIVW", if (INCLUDE_MIXIE) "mixIE", "MRCS")

rows <- list()
for (h2 in H2_GRID) {
  design <- modifyList(BASE, list(h2 = h2))
  scn <- list(label="WC", pi_inv=0, mu_alpha=0, balanced=FALSE,
              overlap=0, kappa=3, beta0=BETA0)
  est <- setNames(lapply(methods, function(x) c()), methods)
  rej <- setNames(lapply(methods, function(x) c()), methods)
  wc_infl <- c()                            # winner's-curse inflation of ghat
  mrcs_act <- c()                           # MRCS guard activation rate (diagnostic)
  set.seed(SEED)
  for (i in seq_len(NREP)) {
    d0 <- generate_data(scn, design); if (is.null(d0)) next
    ## winner's-curse inflation on the selected nonnull set (pre-correction)
    nz <- which(d0$gamma != 0)
    if (length(nz)) wc_infl <- c(wc_infl,
        mean(abs(d0$ghat[nz]) / abs(d0$gamma[nz])))
    ## All point estimators see the SAME (unfiltered) instrument set. Winner's
    ## curse lives in the near-threshold weak instruments; filtering them out
    ## before RIVW would discard exactly what the rerandomized correction
    ## rescues, and would not be a fair comparison against MRCS (which reverts
    ## to unfiltered RIVW and applies kappa only internally for its guard).
    if (nrow(d0) < 5) next
    if ("IVW"   %in% methods){f<-est_ivw_naive(d0); est$IVW<-c(est$IVW,f$beta);   rej$IVW<-c(rej$IVW,reject(f$beta,f$se))}
    if ("RIVW"  %in% methods){f<-est_rivw(d0);      est$RIVW<-c(est$RIVW,f$beta); rej$RIVW<-c(rej$RIVW,reject(f$beta,f$se))}
    if ("mixIE" %in% methods){f<-est_mixie(d0,n_out=design$nY); est$mixIE<-c(est$mixIE,f$beta); rej$mixIE<-c(rej$mixIE,reject(f$beta,f$se))}
    if ("MRCS"  %in% methods){f<-est_mrcs_v2(d0,kappa=scn$kappa); est$MRCS<-c(est$MRCS,f$beta); rej$MRCS<-c(rej$MRCS,reject(f$beta,f$se)); mrcs_act<-c(mrcs_act,isTRUE(f$activated))}
    if ("3-sample" %in% methods){d3<-gen_three_sample(scn,design)
      if(!is.null(d3)){f<-est_three_sample(d3); est[["3-sample"]]<-c(est[["3-sample"]],f$beta)}}
  }
  for (m in methods) {
    b <- est[[m]]
    rows[[length(rows)+1L]] <- data.frame(
      h2 = h2, Method = m,
      RelBias = 100*(mean(b,na.rm=TRUE)-BETA0)/BETA0,
      AbsBias = abs(mean(b,na.rm=TRUE)-BETA0),
      RMSE = sqrt(mean((b-BETA0)^2,na.rm=TRUE)),
      WCinflation = mean(wc_infl, na.rm=TRUE),
      MRCSactivation = if (m=="MRCS") mean(mrcs_act, na.rm=TRUE) else NA_real_)
  }
  cat(sprintf("h2=%.1e  WC inflation=%.3f  MRCS activation=%.1f%%\n",
              h2, mean(wc_infl,na.rm=TRUE), 100*mean(mrcs_act,na.rm=TRUE)))
}
wc_df <- do.call(rbind, rows)
f <- file.path(OUTDIR, "winners_curse.csv")
write.csv(wc_df, f, row.names = FALSE)
cat("\nwrote", f, "\n\n")
print(wc_df, row.names = FALSE, digits = 3)

if (!INCLUDE_MIXIE)
  cat("\nNOTE: mixIE omitted (set INCLUDE_MIXIE <- TRUE after installing mixIE).\n")
