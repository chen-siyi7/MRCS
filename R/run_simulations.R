## run_simulations.R  (parallelized)
## Drivers that reproduce every simulation table/figure. Replicate loops are
## forked with parallel::mclapply; set MRCS_CORES to override (default = all but
## one core). Every replicate seeds itself, so parallel output is identical to
## serial output regardless of core count. Applications stay serial.

suppressWarnings(suppressMessages(library(parallel)))

mrcs_cores <- function() {
  n <- suppressWarnings(as.integer(Sys.getenv("MRCS_CORES", "")))
  if (is.na(n) || n < 1L) n <- max(1L, parallel::detectCores() - 1L)
  n
}

## Choose a parallel backend. Forking (mclapply) is fast but UNSAFE inside RStudio
## on macOS -- workers "did not deliver results" and everything comes back NA. So we
## use a PSOCK cluster (separate R processes) under RStudio and on Windows, and
## forking only in a plain Terminal R session. Override with
## MRCS_BACKEND = "fork" | "psock" | "serial".
mrcs_backend <- function() {
  b <- tolower(Sys.getenv("MRCS_BACKEND", ""))
  if (b %in% c("fork", "psock", "serial")) return(b)
  if (.Platform$OS.type != "unix") return("psock")     # Windows
  if (nzchar(Sys.getenv("RSTUDIO"))) return("psock")    # RStudio: forking unsafe
  "fork"                                                # Terminal on mac/linux
}

.mrcs_env <- new.env(parent = emptyenv())
.mrcs_env$cl <- NULL

## Build (once) a PSOCK cluster whose workers have sourced the compute files.
mrcs_get_cluster <- function(cores) {
  if (!is.null(.mrcs_env$cl)) return(.mrcs_env$cl)
  codedir <- getOption("mrcs_codedir", file.path(getwd(), "R"))
  cl <- parallel::makePSOCKcluster(cores)
  parallel::clusterExport(cl, "codedir", envir = environment())
  parallel::clusterEvalQ(cl, suppressWarnings(suppressMessages({
    options(mrcs_codedir = codedir)
    for (f in c("estimators.R","se_bootstrap.R","simulate.R","run_simulations.R"))
      source(file.path(codedir, f))
  })))
  .mrcs_env$cl <- cl
  cl
}

mrcs_stop_cluster <- function() {
  if (!is.null(.mrcs_env$cl)) {
    try(parallel::stopCluster(.mrcs_env$cl), silent = TRUE)
    .mrcs_env$cl <- NULL
  }
}

## parallel lapply over the chosen backend; every task seeds itself, so results are
## identical to serial regardless of backend or core count.
plapply <- function(X, FUN, cores = mrcs_cores()) {
  if (cores <= 1L) return(lapply(X, FUN))
  backend <- mrcs_backend()
  if (backend == "serial") return(lapply(X, FUN))
  if (backend == "fork")
    return(parallel::mclapply(X, FUN, mc.cores = cores, mc.preschedule = TRUE))
  cl <- tryCatch(mrcs_get_cluster(cores), error = function(e) NULL)
  if (is.null(cl)) return(lapply(X, FUN))
  parallel::parLapplyLB(cl, X, FUN)
}

message("[MRCS] backend: ", mrcs_backend(), "   cores: ", mrcs_cores())

## ---- one replicate on a scenario, returning per-method beta and interval info ----
one_rep <- function(dat, lambda, eta = 1, kappa = 3,
                    methods = c("IVW","dIVW","MR-RAPS","RIVW","MRCS"),
                    do_boot = FALSE, B = 200) {
  gh <- dat$gamma_hat; Gh <- dat$Gamma_hat; sX <- dat$sX; sY <- dat$sY
  rr  <- rerandomize(gh, sX, lambda, eta)
  sel <- rr$sel
  res <- list()
  ghs <- gh[sel]; Ghs <- Gh[sel]; sXs <- sX[sel]; sYs <- sY[sel]
  if ("IVW" %in% methods)     { f <- ivw(ghs, Ghs, sXs, sYs);     res$IVW <- c(beta = f$beta, se = f$se) }
  if ("dIVW" %in% methods)    { f <- divw(ghs, Ghs, sXs, sYs);    res$dIVW <- c(beta = f$beta, se = f$se) }
  if ("MR-RAPS" %in% methods) { f <- mr_raps_wrap(ghs, Ghs, sXs, sYs); res$`MR-RAPS` <- c(beta = f$beta, se = f$se) }
  if ("RIVW" %in% methods) {
    f <- rivw(gh, Gh, sX, sY, lambda, eta, rr = rr)
    ## RIVW interval from the corrected sandwich (valid, closed form) -- no bootstrap
    res$RIVW <- c(beta = f$beta, se = f$se, se_naive = f$se_naive, se_Q = f$se_Q,
                  ci_lo = NA, ci_hi = NA)
  }
  if ("MRCS" %in% methods) {
    f <- mrcs(gh, Gh, sX, sY, lambda, eta, kappa = kappa)
    ## MRCS coverage needs the bootstrap (guard + multi-start + membership variance);
    ## the sandwich undercovers, so bootstrap MRCS when do_boot = TRUE.
    ci <- if (do_boot) boot_rivw(gh, Gh, sX, sY,
                                 function(a,b,c,d) mrcs(a,b,c,d,lambda,eta,kappa=kappa), B = B)$ci else NULL
    res$MRCS <- c(beta = f$beta, se = f$se, activated = as.numeric(isTRUE(f$activated)),
                  ci_lo = if (is.null(ci)) NA else ci[1], ci_hi = if (is.null(ci)) NA else ci[2])
  }
  res
}

## ---- summarize replicates for one scenario into bias/SD/coverage/RMSE ----
summarize_scn <- function(reps, beta0, methods) {
  do.call(rbind, lapply(methods, function(mth) {
    betas <- vapply(reps, function(r) if (is.null(r[[mth]])) NA_real_ else r[[mth]]["beta"], numeric(1))
    ses   <- vapply(reps, function(r) if (is.null(r[[mth]])) NA_real_ else r[[mth]]["se"],   numeric(1))
    lo <- vapply(reps, function(r) if (!is.null(r[[mth]]) && !is.na(r[[mth]]["ci_lo"])) r[[mth]]["ci_lo"]
                 else if (!is.null(r[[mth]])) r[[mth]]["beta"] - 1.96*r[[mth]]["se"] else NA_real_, numeric(1))
    hi <- vapply(reps, function(r) if (!is.null(r[[mth]]) && !is.na(r[[mth]]["ci_hi"])) r[[mth]]["ci_hi"]
                 else if (!is.null(r[[mth]])) r[[mth]]["beta"] + 1.96*r[[mth]]["se"] else NA_real_, numeric(1))
    ok <- is.finite(betas)
    data.frame(method = mth, bias = mean(betas[ok]) - beta0, emp_sd = sd(betas[ok]),
               coverage = mean(lo[ok] <= beta0 & beta0 <= hi[ok]),
               rmse = sqrt(mean((betas[ok] - beta0)^2)), nrep = sum(ok))
  }))
}

## ---- Table 2: directional scenarios S0, P1-P8 ----
## do_boot = FALSE by default: coverage is taken from the corrected sandwich (and,
## for RIVW, se_Q is also available), which avoids a 200-resample MRCS bootstrap in
## every replicate. The bootstrap-vs-sandwich comparison lives in run_coverage().
run_directional <- function(nrep = 500, seed0 = 1, do_boot = FALSE, B = 200,
                            methods = c("IVW","dIVW","MR-RAPS","RIVW","MRCS")) {
  force(nrep); force(seed0); force(do_boot); force(B); force(methods)
  lambda <- 4.42; beta0 <- 0.3
  scn <- list(S0=list(pi_inv=0.00,mu=0.000), P1=list(pi_inv=0.20,mu=0.010),
              P2=list(pi_inv=0.30,mu=0.010), P3=list(pi_inv=0.40,mu=0.010),
              P4=list(pi_inv=0.50,mu=0.010), P5=list(pi_inv=0.60,mu=0.010),
              P6=list(pi_inv=0.30,mu=0.015), P7=list(pi_inv=0.40,mu=0.015),
              P8=list(pi_inv=0.20,mu=0.005))
  all <- list()
  for (nm in names(scn)) {
    s <- scn[[nm]]; km <- match(nm, names(scn))
    reps <- plapply(seq_len(nrep), function(i) {
      dat <- simulate_gwas(beta0 = beta0, pi_inv = s$pi_inv, mu_alpha = s$mu,
                           seed = seed0 + i + 1000 * km)
      one_rep(dat, lambda, methods = methods, do_boot = do_boot, B = B)
    })
    tab <- summarize_scn(reps, beta0, methods); tab$scenario <- nm
    all[[nm]] <- tab; message(sprintf("[directional] %s done", nm))
  }
  do.call(rbind, all)
}

## ---- Table 4: winner's-curse sweep over instrument strength ----
run_winners <- function(nrep = 500, seed0 = 2,
                        h2_grid = c(6e-5, 1.0e-4, 1.5e-4, 2.5e-4, 5.0e-4)) {
  force(nrep); force(seed0); force(h2_grid)
  lambda <- 4.42; beta0 <- 0.3
  meths <- c("IVW","dIVW","MR-RAPS","3-sample","RIVW","MRCS")
  rows <- list()
  for (h2 in h2_grid) {
    reps <- plapply(seq_len(nrep), function(i) {
      dat <- simulate_gwas(h2_per = h2, beta0 = beta0, pi_inv = 0, mu_alpha = 0,
                           three_sample = TRUE, seed = seed0 + i + 7e5 * h2)
      rr <- rerandomize(dat$gamma_hat, dat$sX, lambda); sel <- rr$sel
      nn <- sel & dat$gamma != 0
      ghs <- dat$gamma_hat[sel]; Ghs <- dat$Gamma_hat[sel]; sXs <- dat$sX[sel]; sYs <- dat$sY[sel]
      c(wc = mean(abs(dat$gamma_hat[nn] / dat$gamma[nn])),
        IVW        = ivw(ghs, Ghs, sXs, sYs)$beta,
        dIVW       = divw(ghs, Ghs, sXs, sYs)$beta,
        `MR-RAPS`  = mr_raps_wrap(ghs, Ghs, sXs, sYs)$beta,
        `3-sample` = three_sample_ivw(dat$gamma_hat_est, dat$Gamma_hat, dat$sX, dat$sY, sel)$beta,
        RIVW       = rivw(dat$gamma_hat, dat$Gamma_hat, dat$sX, dat$sY, lambda, rr = rr)$beta,
        MRCS       = mrcs(dat$gamma_hat, dat$Gamma_hat, dat$sX, dat$sY, lambda)$beta)
    })
    M <- do.call(rbind, reps)
    relbias <- sapply(meths, function(m) {
      b <- M[, m]; 100 * (mean(b[is.finite(b)]) - beta0) / beta0
    })
    rows[[as.character(h2)]] <- data.frame(h2 = h2, WC = mean(M[, "wc"]),
                                           t(relbias), check.names = FALSE)
    message(sprintf("[winners] h2=%.1e done", h2))
  }
  do.call(rbind, rows)
}

## ---- Table 3: coverage of the four RIVW intervals ----
run_coverage <- function(nrep = 500, seed0 = 3, B = 200) {
  force(nrep); force(seed0); force(B)
  lambda <- 4.42; beta0 <- 0.3
  do_cell <- function(het_s) {
    reps <- plapply(seq_len(nrep), function(i) {
      dat <- simulate_gwas(beta0 = beta0, het_s = het_s, seed = seed0 + i + round(1e4 * het_s))
      f <- rivw(dat$gamma_hat, dat$Gamma_hat, dat$sX, dat$sY, lambda)
      bb <- boot_rivw(dat$gamma_hat, dat$Gamma_hat, dat$sX, dat$sY,
                      function(a,b,c,d) rivw(a,b,c,d,lambda), B = B)$ci
      c(cn = (f$beta-1.96*f$se_naive <= beta0) & (beta0 <= f$beta+1.96*f$se_naive),
        cc = (f$beta-1.96*f$se       <= beta0) & (beta0 <= f$beta+1.96*f$se),
        cq = (f$beta-1.96*f$se_Q     <= beta0) & (beta0 <= f$beta+1.96*f$se_Q),
        cb = (bb[1] <= beta0) & (beta0 <= bb[2]),
        wn = 2*1.96*f$se_naive, wc = 2*1.96*f$se, wq = 2*1.96*f$se_Q, wb = bb[2]-bb[1])
    })
    M <- do.call(rbind, reps)
    data.frame(scenario = if (het_s == 0) "homogeneous" else "heterogeneous",
               interval = c("naive sandwich","corrected sandwich","bootstrap","Cochran-Q"),
               coverage = c(mean(M[,"cn"]), mean(M[,"cc"]), mean(M[,"cb"]), mean(M[,"cq"])),
               mean_width = c(mean(M[,"wn"]), mean(M[,"wc"]), mean(M[,"wb"]), mean(M[,"wq"])))
  }
  rbind(do_cell(0), do_cell(0.3))
}

## ---- Table S4: filter sensitivity over kappa (RIVW on the FILTERED set) ----
run_filter_sens <- function(nrep = 500, seed0 = 4, kappa_grid = c(2, 2.5, 3, 3.5, 4)) {
  force(nrep); force(seed0); force(kappa_grid)
  lambda <- 4.42; beta0 <- 0.3
  rows <- list()
  for (kap in kappa_grid) {
    reps <- plapply(seq_len(nrep), function(i) {
      dat <- simulate_gwas(beta0 = beta0, pi_inv = 0, mu_alpha = 0, seed = seed0 + i + round(100 * kap))
      rr <- rerandomize(dat$gamma_hat, dat$sX, lambda); sel <- rr$sel
      keep <- sel & rr$v_rb > 0
      g <- rep(FALSE, length(sel))
      g[keep] <- abs(rr$gamma_rb[keep]) / sqrt(rr$v_rb[keep]) > kap
      filt <- keep & g; w <- 1 / dat$sY^2
      Psi_full <- sum((w * (rr$gamma_rb^2 - rr$v_rb))[sel])
      Psi_filt <- sum((w * (rr$gamma_rb^2 - rr$v_rb))[filt])
      b <- cov <- NA_real_
      if (sum(filt) >= 3) {
        b <- sum((w * dat$Gamma_hat * rr$gamma_rb)[filt]) / Psi_filt
        se <- se_rivw((1/dat$sY[filt]^2), rr$gamma_rb[filt], rr$v_rb[filt],
                      dat$Gamma_hat[filt], dat$sY[filt], b, Psi_filt)$corrected
        cov <- (b - 1.96*se <= beta0) & (beta0 <= b + 1.96*se)
      }
      c(retained = sum(filt),
        nullfrac = if (sum(filt) > 0) mean(dat$gamma[filt] == 0) else NA,
        denomratio = Psi_filt / Psi_full, beta = b, cover = cov)
    })
    M <- do.call(rbind, reps); ok <- is.finite(M[,"beta"])
    rows[[as.character(kap)]] <- data.frame(
      kappa = kap, retained = mean(M[,"retained"]),
      null_frac = mean(M[,"nullfrac"], na.rm = TRUE),
      denom_ratio = mean(M[,"denomratio"], na.rm = TRUE),
      bias = mean(M[ok,"beta"]) - beta0, coverage = mean(M[ok,"cover"]),
      rmse = sqrt(mean((M[ok,"beta"] - beta0)^2)))
    message(sprintf("[filter] kappa=%.1f retained=%.1f", kap, mean(M[,"retained"])))
  }
  do.call(rbind, rows)
}

## ---- Table S-eta: eta^2 sensitivity for RIVW ----
run_eta_sens <- function(nrep = 500, seed0 = 5, eta2_grid = c(0.25, 0.5, 1, 2)) {
  force(nrep); force(seed0); force(eta2_grid)
  lambda <- 4.42; beta0 <- 0.3
  rows <- list()
  for (e2 in eta2_grid) {
    eta <- sqrt(e2)
    reps <- plapply(seq_len(nrep), function(i) {
      dat <- simulate_gwas(beta0 = beta0, seed = seed0 + i + round(1000 * e2))
      f <- rivw(dat$gamma_hat, dat$Gamma_hat, dat$sX, dat$sY, lambda, eta = eta)
      c(n = f$n, beta = f$beta, se = f$se,
        cover = (f$beta-1.96*f$se <= beta0) & (beta0 <= f$beta+1.96*f$se))
    })
    M <- do.call(rbind, reps); ok <- is.finite(M[,"beta"])
    rows[[as.character(e2)]] <- data.frame(
      eta2 = e2, n_selected = mean(M[,"n"]), bias = mean(M[ok,"beta"]) - beta0,
      emp_sd = sd(M[ok,"beta"]), coverage = mean(M[ok,"cover"]),
      rmse = sqrt(mean((M[ok,"beta"] - beta0)^2)))
    message(sprintf("[eta2] %.2f done", e2))
  }
  do.call(rbind, rows)
}

## ---- Fig S1: identifiability experiment (spurious activation vs heterogeneity) ----
run_identifiability <- function(nrep = 500, seed0 = 6, s_grid = seq(0, 0.5, by = 0.1)) {
  force(nrep); force(seed0); force(s_grid)
  lambda <- 4.42; beta0 <- 0.3
  rows <- list()
  for (s in s_grid) {
    reps <- plapply(seq_len(nrep), function(i) {
      dat <- simulate_gwas(beta0 = beta0, het_s = s, pi_inv = 0, mu_alpha = 0,
                           seed = seed0 + i + round(1e4 * s))
      rr <- rerandomize(dat$gamma_hat, dat$sX, lambda); sel <- rr$sel
      f <- mrcs(dat$gamma_hat, dat$Gamma_hat, dat$sX, dat$sY, lambda)
      c(act = as.numeric(isTRUE(f$activated)),
        pi = if (!is.null(f$pi)) f$pi else 0,
        b_ivw  = ivw(dat$gamma_hat[sel], dat$Gamma_hat[sel], dat$sX[sel], dat$sY[sel])$beta,
        b_rivw = rivw(dat$gamma_hat, dat$Gamma_hat, dat$sX, dat$sY, lambda, rr = rr)$beta,
        b_mrcs = f$beta)
    })
    M <- do.call(rbind, reps)
    rows[[as.character(s)]] <- data.frame(
      s = s, activation = mean(M[,"act"]), pi_hat = mean(M[,"pi"]),
      relbias_ivw  = 100 * (mean(M[,"b_ivw"])  - beta0) / beta0,
      relbias_rivw = 100 * (mean(M[,"b_rivw"]) - beta0) / beta0,
      relbias_mrcs = 100 * (mean(M[is.finite(M[,"b_mrcs"]),"b_mrcs"]) - beta0) / beta0)
    message(sprintf("[ident] s=%.2f activation=%.2f", s, mean(M[,"act"])))
  }
  do.call(rbind, rows)
}

## ---- Table S3: operating-envelope / sensitivity (B, O, H, F) ----
run_sensitivity <- function(nrep = 500, seed0 = 7, do_boot = TRUE, B = 200) {
  force(nrep); force(seed0); force(do_boot); force(B)
  lambda <- 4.42; beta0 <- 0.3
  cells <- list(
    B1=list(balanced=TRUE, pi_inv=0.40,mu=0.010,kappa=3), B2=list(balanced=TRUE, pi_inv=0.30,mu=0.015,kappa=3),
    O1=list(balanced=FALSE,pi_inv=0.30,mu=0.010,kappa=3,overlap=0.3),
    O2=list(balanced=FALSE,pi_inv=0.40,mu=0.010,kappa=3,overlap=0.5),
    H1=list(balanced=FALSE,pi_inv=0.70,mu=0.010,kappa=0), H2=list(balanced=FALSE,pi_inv=0.80,mu=0.010,kappa=0),
    F1=list(balanced=FALSE,pi_inv=0.60,mu=0.010,kappa=3), F2=list(balanced=FALSE,pi_inv=0.70,mu=0.010,kappa=3))
  all <- list()
  for (nm in names(cells)) {
    cc <- cells[[nm]]; km <- match(nm, names(cells))
    reps <- plapply(seq_len(nrep), function(i) {
      dat <- simulate_gwas(beta0 = beta0, pi_inv = cc$pi_inv, mu_alpha = cc$mu,
                           balanced = isTRUE(cc$balanced),
                           overlap = ifelse(is.null(cc$overlap), 0, cc$overlap),
                           seed = seed0 + i + 1000 * km)
      kap <- if (is.null(cc$kappa)) 3 else cc$kappa
      rr <- rerandomize(dat$gamma_hat, dat$sX, lambda)
      fr <- rivw(dat$gamma_hat, dat$Gamma_hat, dat$sX, dat$sY, lambda, rr = rr)
      fm <- mrcs(dat$gamma_hat, dat$Gamma_hat, dat$sX, dat$sY, lambda, kappa = kap)
      list(RIVW = c(beta = fr$beta, se = fr$se), MRCS = c(beta = fm$beta, se = fm$se))
    })
    tab <- summarize_scn(reps, beta0, c("RIVW","MRCS")); tab$scenario <- nm
    all[[nm]] <- tab; message(sprintf("[sensitivity] %s done", nm))
  }
  do.call(rbind, all)
}

## ---- Table S5: power / type-I error ----
run_power <- function(nrep = 500, seed0 = 8, beta_grid = seq(-0.10, 0.10, by = 0.025)) {
  force(nrep); force(seed0); force(beta_grid)
  lambda <- 4.42
  scn <- list(S0=list(pi_inv=0,mu=0), P2=list(pi_inv=0.30,mu=0.010), P7=list(pi_inv=0.40,mu=0.015))
  meths <- c("IVW","dIVW","MR-RAPS","RIVW","MRCS")
  rows <- list()
  for (nm in names(scn)) {
    s <- scn[[nm]]; km <- match(nm, names(scn))
    for (b0 in beta_grid) {
      reps <- plapply(seq_len(nrep), function(i) {
        dat <- simulate_gwas(beta0 = b0, pi_inv = s$pi_inv, mu_alpha = s$mu,
                             seed = seed0 + i + 999 * km + round(1e4 * b0))
        rr <- rerandomize(dat$gamma_hat, dat$sX, lambda); sel <- rr$sel
        ghs <- dat$gamma_hat[sel]; Ghs <- dat$Gamma_hat[sel]
        sXs <- dat$sX[sel];        sYs <- dat$sY[sel]
        est <- list(
          IVW       = ivw(ghs, Ghs, sXs, sYs),
          dIVW      = divw(ghs, Ghs, sXs, sYs),
          `MR-RAPS` = mr_raps_wrap(ghs, Ghs, sXs, sYs),
          RIVW      = rivw(dat$gamma_hat, dat$Gamma_hat, dat$sX, dat$sY, lambda, rr = rr),
          MRCS      = mrcs(dat$gamma_hat, dat$Gamma_hat, dat$sX, dat$sY, lambda))
        out <- numeric(0)
        for (m in meths) {
          b <- est[[m]]$beta; se <- est[[m]]$se
          fin <- is.finite(b) && is.finite(se) && se > 0
          rej <- fin && (abs(b / se) > qnorm(0.975))
          out <- c(out, setNames(c(fin, rej), c(paste0(m, ".fin"), paste0(m, ".rej"))))
        }
        out
      })
      M <- do.call(rbind, reps)
      rej_rate <- sapply(meths, function(m)
        sum(M[, paste0(m, ".rej")]) / max(sum(M[, paste0(m, ".fin")]), 1))
      rows[[paste(nm, b0)]] <- data.frame(scenario = nm, beta0 = b0,
                                          method = meths, reject = as.numeric(rej_rate))
      message(sprintf("[power] %s beta0=%.3f done", nm, b0))
    }
  }
  do.call(rbind, rows)
}