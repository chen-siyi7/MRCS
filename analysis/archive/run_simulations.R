suppressWarnings(suppressMessages(library(parallel)))

mrcs_cores <- function() {
  n <- suppressWarnings(as.integer(Sys.getenv("MRCS_CORES", "")))
  if (is.na(n) || n < 1L) {
    n <- max(1L, parallel::detectCores() - 1L)
  }
  n
}
mrcs_backend <- function() {
  b <- tolower(Sys.getenv("MRCS_BACKEND", ""))
  if (b %in% c("fork", "psock", "serial")) {
    return(b)
  }
  if (.Platform$OS.type != "unix") {
    return("psock")
  }
  if (nzchar(Sys.getenv("RSTUDIO"))) {
    return("psock")
  }
  "fork"
}
.mrcs_env <- new.env(parent = emptyenv())
.mrcs_env$cl <- NULL
mrcs_get_cluster <- function(cores) {
  if (!is.null(.mrcs_env$cl)) {
    return(.mrcs_env$cl)
  }
  codedir <- getOption("mrcs_codedir", file.path(getwd(), "R"))
  cl <- parallel::makePSOCKcluster(cores)
  parallel::clusterExport(cl, "codedir", envir = environment())
  parallel::clusterEvalQ(
    cl,
    suppressWarnings(suppressMessages({
      options(mrcs_codedir = codedir)
      RNGkind("Mersenne-Twister", "Inversion", "Rejection")
      source(file.path(dirname(codedir), "simulate.R"))
      for (f in c("estimators.R", "se_bootstrap.R", "run_simulations.R")) {
        source(file.path(codedir, f))
      }
    }))
  )
  .mrcs_env$cl <- cl
  cl
}
mrcs_stop_cluster <- function() {
  if (!is.null(.mrcs_env$cl)) {
    try(parallel::stopCluster(.mrcs_env$cl), silent = TRUE)
    .mrcs_env$cl <- NULL
  }
}
plapply <- function(X, FUN, cores = mrcs_cores()) {
  parent_kind <- RNGkind()
  parent_seed <- .Random.seed
  on.exit({
    suppressWarnings(do.call(RNGkind, as.list(parent_kind)))
    assign(".Random.seed", parent_seed, envir = .GlobalEnv)
  })
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  if (cores <= 1L) {
    return(lapply(X, FUN))
  }
  backend <- mrcs_backend()
  if (backend == "serial") {
    return(lapply(X, FUN))
  }
  if (backend == "fork") {
    return(parallel::mclapply(X, FUN, mc.cores = cores, mc.preschedule = TRUE))
  }
  cl <- tryCatch(mrcs_get_cluster(cores), error = function(e) NULL)
  if (is.null(cl)) {
    return(lapply(X, FUN))
  }
  parallel::parLapplyLB(cl, X, FUN)
}
message("[MRCS] backend: ", mrcs_backend(), "   cores: ", mrcs_cores())

comparator_registry <- function() {
  reg <- list(
    IVW = function(g, G, x, y) ivw(g, G, x, y),
    dIVW = function(g, G, x, y) divw(g, G, x, y, use_pkg = FALSE),
    `MR-RAPS` = function(g, G, x, y) mr_raps_wrap(g, G, x, y),
    mixIE = function(g, G, x, y) {
      if (exists("mixie_wrap")) {
        out <- try(mixie_wrap(g, G, x, y), silent = TRUE)
        if (!inherits(out, "try-error") && !is.null(out$beta)) {
          return(list(
            beta = out$beta,
            se = if (is.null(out$se)) NA_real_ else out$se
          ))
        }
      }
      list(beta = NA_real_, se = NA_real_)
    },

    REgger = function(g, G, x, y) list(beta = NA_real_, se = NA_real_),
    MRlap = function(g, G, x, y) list(beta = NA_real_, se = NA_real_)
  )
  reg
}

one_rep <- function(
  dat,
  lambda,
  eta = 1,
  kappa = 3,
  methods = c("IVW", "dIVW", "MR-RAPS", "RIVW", "MRCS"),
  comparators = comparator_registry()
) {
  gh <- dat$gamma_hat
  Gh <- dat$Gamma_hat
  sX <- dat$sX
  sY <- dat$sY
  rr <- rerandomize(gh, sX, lambda, eta)
  sel <- rr$sel
  ghs <- gh[sel]
  Ghs <- Gh[sel]
  sXs <- sX[sel]
  sYs <- sY[sel]
  z <- qnorm(0.975)
  res <- list()
  for (mth in methods) {
    if (mth == "RIVW") {
      f <- rivw(gh, Gh, sX, sY, lambda, eta, rr = rr)
      se <- if (is.finite(f$se_naive)) f$se_naive else f$se
      res$RIVW <- c(
        beta = f$beta,
        se = se,
        se_super = f$se,
        se_Q = f$se_Q,
        ci_lo = f$beta - z * se,
        ci_hi = f$beta + z * se
      )
    } else if (mth == "MRCS") {
      f <- mrcs(gh, Gh, sX, sY, lambda, eta, kappa = kappa, rr = rr)
      res$MRCS <- c(
        beta = f$beta,
        se = f$se,
        ci_lo = f$beta - z * f$se,
        ci_hi = f$beta + z * f$se,
        activated = as.numeric(isTRUE(f$activated)),
        flagged_strong = if (is.null(f$flagged_are_strongest)) {
          NA_real_
        } else {
          f$flagged_are_strongest
        }
      )
    } else if (!is.null(comparators[[mth]])) {
      f <- comparators[[mth]](ghs, Ghs, sXs, sYs)
      b <- f$beta
      se <- if (is.null(f$se)) NA_real_ else f$se
      res[[mth]] <- c(beta = b, se = se, ci_lo = b - z * se, ci_hi = b + z * se)
    }
  }

  attr(res, "target") <- beta_star_of(dat$gamma, dat$beta_j, dat$w, which(sel))
  res
}

summarize_scn <- function(reps, methods) {
  get <- function(r, mth, key) {
    if (is.null(r[[mth]])) NA_real_ else unname(r[[mth]][key])
  }
  tg <- vapply(reps, function(r) attr(r, "target"), numeric(1))
  do.call(
    rbind,
    lapply(methods, function(mth) {
      b <- vapply(reps, get, numeric(1), mth = mth, key = "beta")
      lo <- vapply(reps, get, numeric(1), mth = mth, key = "ci_lo")
      hi <- vapply(reps, get, numeric(1), mth = mth, key = "ci_hi")
      ok <- is.finite(b) & is.finite(tg)
      K <- sum(ok)
      mt <- mean(tg[ok])
      if (K < 2L) {
        return(data.frame(
          method = mth,
          target = mt,
          bias = NA,
          bias_mcse = NA,
          emp_sd = NA,
          emp_sd_mcse = NA,
          coverage = NA,
          coverage_mcse = NA,
          rmse = NA,
          rmse_mcse = NA,
          nrep = K,
          fit_rate = K / length(reps)
        ))
      }
      d <- b[ok] - tg[ok]
      bias <- mean(d)
      emp <- sd(b[ok])
      covv <- mean(lo[ok] <= tg[ok] & tg[ok] <= hi[ok])
      se2 <- d^2
      rmse <- sqrt(mean(se2))
      data.frame(
        method = mth,
        target = mt,
        bias = bias,
        bias_mcse = sd(d) / sqrt(K),
        emp_sd = emp,
        emp_sd_mcse = emp / sqrt(2 * (K - 1)),
        coverage = covv,
        coverage_mcse = sqrt(covv * (1 - covv) / K),
        rmse = rmse,
        rmse_mcse = (sd(se2) / sqrt(K)) / (2 * rmse),
        nrep = K,
        fit_rate = K / length(reps)
      )
    })
  )
}

run_scenario <- function(
  arch,
  label,
  nrep,
  seed0,
  lambda,
  eta = 1,
  kappa = 3,
  methods = c("IVW", "dIVW", "MR-RAPS", "RIVW", "MRCS"),
  overlap = 0
) {
  reps <- plapply(seq_len(nrep), function(i) {
    one_rep(
      draw_sample(arch, overlap = overlap, seed = seed0 + i),
      lambda,
      eta,
      kappa,
      methods = methods
    )
  })
  tab <- summarize_scn(reps, methods)
  tab$scenario <- label
  message(sprintf(
    "[scn %s] target(sel)=%.4f pop beta_star=%.4f done (nrep=%d)",
    label,
    tab$target[1],
    arch$beta_star,
    nrep
  ))
  tab
}

run_directional <- function(
  nrep = 5000,
  seed0 = 1,
  methods = c("IVW", "dIVW", "MR-RAPS", "RIVW", "MRCS")
) {
  lambda <- 4.42
  beta0 <- 0.3
  het <- list(het_s = 0.35, strength_s = 0.6, bg_cor = 0.5)
  scn <- list(
    S0 = list(pi_inv = 0.00, mu = 0.000),
    P1 = list(pi_inv = 0.20, mu = 0.010),
    P2 = list(pi_inv = 0.30, mu = 0.010),
    P3 = list(pi_inv = 0.40, mu = 0.010),
    P4 = list(pi_inv = 0.50, mu = 0.010),
    P5 = list(pi_inv = 0.60, mu = 0.010),
    P6 = list(pi_inv = 0.30, mu = 0.015),
    P7 = list(pi_inv = 0.40, mu = 0.015),
    P8 = list(pi_inv = 0.20, mu = 0.005)
  )
  out <- list()
  for (nm in names(scn)) {
    km <- match(nm, names(scn))
    s <- scn[[nm]]
    arch <- make_architecture(
      beta0 = beta0,
      het_s = het$het_s,
      strength_s = het$strength_s,
      bg_cor = het$bg_cor,
      pi_inv = s$pi_inv,
      mu_alpha = s$mu,
      seed = 10000 + km
    )
    out[[nm]] <- run_scenario(
      arch,
      nm,
      nrep,
      seed0 + 1000 * km,
      lambda,
      methods = methods
    )
  }
  do.call(rbind, out)
}

run_winners <- function(
  nrep = 5000,
  seed0 = 2,
  h2_grid = c(6e-5, 1.0e-4, 1.5e-4, 2.5e-4, 5.0e-4)
) {
  lambda <- 4.42
  beta0 <- 0.3
  meths <- c("IVW", "dIVW", "MR-RAPS", "3-sample", "RIVW", "MRCS")
  rows <- list()
  for (h2 in h2_grid) {
    arch <- make_architecture(
      h2_per = h2,
      beta0 = beta0,
      pi_inv = 0,
      mu_alpha = 0,
      seed = 20000 + round(1e6 * h2)
    )
    reps <- plapply(seq_len(nrep), function(i) {
      dat <- draw_sample(
        arch,
        three_sample = TRUE,
        seed = seed0 + i + round(7e5 * h2)
      )
      rr <- rerandomize(dat$gamma_hat, dat$sX, lambda)
      sel <- rr$sel
      nn <- sel & dat$gamma != 0
      ghs <- dat$gamma_hat[sel]
      Ghs <- dat$Gamma_hat[sel]
      sXs <- dat$sX[sel]
      sYs <- dat$sY[sel]
      c(
        wc = mean(abs(dat$gamma_hat[nn] / dat$gamma[nn])),
        IVW = ivw(ghs, Ghs, sXs, sYs)$beta,
        dIVW = divw(ghs, Ghs, sXs, sYs, use_pkg = FALSE)$beta,
        `MR-RAPS` = mr_raps_wrap(ghs, Ghs, sXs, sYs)$beta,
        `3-sample` = three_sample_ivw(
          dat$gamma_hat_est,
          dat$Gamma_hat,
          dat$sX,
          dat$sY,
          sel
        )$beta,
        RIVW = rivw(
          dat$gamma_hat,
          dat$Gamma_hat,
          dat$sX,
          dat$sY,
          lambda,
          rr = rr
        )$beta,
        MRCS = mrcs(
          dat$gamma_hat,
          dat$Gamma_hat,
          dat$sX,
          dat$sY,
          lambda,
          rr = rr
        )$beta,
        tgt = beta_star_of(dat$gamma, dat$beta_j, dat$w, which(sel))
      )
    })
    M <- do.call(rbind, reps)
    mt <- mean(M[, "tgt"], na.rm = TRUE)
    relbias <- function(col) {
      keep <- is.finite(M[, col]) & is.finite(M[, "tgt"])
      d <- M[keep, col] - M[keep, "tgt"]
      c(
        rb = 100 * mean(d) / mt,
        mcse = 100 * (sd(d) / sqrt(sum(keep))) / abs(mt)
      )
    }
    est_cols <- c("IVW", "dIVW", "MR-RAPS", "3-sample", "RIVW", "MRCS")
    r <- t(vapply(est_cols, relbias, numeric(2)))
    rows[[as.character(h2)]] <- data.frame(
      h2_per = h2,
      wc = mean(M[, "wc"], na.rm = TRUE),
      method = est_cols,
      relbias_pct = r[, "rb"],
      relbias_mcse = r[, "mcse"]
    )
    message(sprintf("[winners] h2=%.1e done", h2))
  }
  do.call(rbind, rows)
}

run_coverage <- function(nrep = 5000, seed0 = 3) {
  lambda <- 4.42
  beta0 <- 0.3
  z <- qnorm(0.975)
  cells <- list(
    homog = list(het_s = 0.0, strength_s = 0.0),
    het = list(het_s = 0.4, strength_s = 0.6)
  )
  rows <- list()
  for (nm in names(cells)) {
    cc <- cells[[nm]]
    km <- match(nm, names(cells))
    arch <- make_architecture(
      beta0 = beta0,
      het_s = cc$het_s,
      strength_s = cc$strength_s,
      bg_cor = 0.5,
      pi_inv = 0,
      mu_alpha = 0,
      seed = 30000 + km
    )
    reps <- plapply(seq_len(nrep), function(i) {
      dat <- draw_sample(arch, seed = seed0 + i + 1000 * km)
      rr <- rerandomize(dat$gamma_hat, dat$sX, lambda)
      sel <- rr$sel
      f <- rivw(dat$gamma_hat, dat$Gamma_hat, dat$sX, dat$sY, lambda, rr = rr)
      c(
        beta = f$beta,
        se_naive = f$se_naive,
        se_full = f$se_full,
        se_corr = f$se,
        se_Q = f$se_Q,
        tgt = beta_star_of(dat$gamma, dat$beta_j, dat$w, which(sel))
      )
    })
    M <- do.call(rbind, reps)

    if (!"se_full" %in% colnames(M)) {
      stop(
        "run_coverage(): rivw() returned no `se_full`, so the balanced-design full ",
        "conditional interval cannot be scored and the coverage table would silently ",
        "report only three intervals. R/se_bootstrap.R is out of date: se_rivw() must ",
        "return `full` = V0 + Delta_het. Sync R/se_bootstrap.R and rerun.",
        call. = FALSE
      )
    }
    ok <- is.finite(M[, "beta"]) & is.finite(M[, "tgt"])
    K <- sum(ok)
    mt <- mean(M[ok, "tgt"])
    covr <- function(se_col) {
      lo <- M[ok, "beta"] - z * M[ok, se_col]
      hi <- M[ok, "beta"] + z * M[ok, se_col]
      tg <- M[ok, "tgt"]
      cv <- mean(lo <= tg & tg <= hi)
      c(cov = cv, mcse = sqrt(cv * (1 - cv) / K))
    }
    for (se_col in c("se_naive", "se_full", "se_corr", "se_Q")) {
      cvr <- covr(se_col)
      rows[[paste(nm, se_col)]] <- data.frame(
        regime = nm,
        target = mt,
        interval = se_col,
        coverage = cvr["cov"],
        coverage_mcse = cvr["mcse"],
        nrep = K
      )
    }
    message(sprintf("[coverage] %s target(sel)=%.4f done", nm, mt))
  }
  do.call(rbind, rows)
}

run_identifiability <- function(
  nrep = 5000,
  seed0 = 6,
  s_grid = seq(0, 0.5, by = 0.1)
) {
  lambda <- 4.42
  beta0 <- 0.3
  rows <- list()
  decomposition <- vector("list", length(s_grid))
  for (k in seq_along(s_grid)) {
    s <- s_grid[k]
    arch <- make_architecture(
      beta0 = beta0,
      het_s = s,
      strength_s = 0.6,
      bg_cor = 0.5,
      pi_inv = 0,
      mu_alpha = 0,
      seed = 60000 + round(1e3 * s)
    )
    truth <- arch$beta_star
    reps <- plapply(seq_len(nrep), function(i) {
      dat <- draw_sample(arch, seed = seed0 + i + round(1e4 * s))
      rr <- rerandomize(dat$gamma_hat, dat$sX, lambda)
      sel <- rr$sel
      tgt <- beta_star_of(dat$gamma, dat$beta_j, dat$w, which(sel))
      f <- mrcs(dat$gamma_hat, dat$Gamma_hat, dat$sX, dat$sY, lambda, rr = rr)

      target_filtered <- rivw_filtered <- NA_real_
      if (length(f$filt)) {
        rr_filtered <- rr
        rr_filtered$sel <- f$filt
        target_filtered <- beta_star_of(
          dat$gamma,
          dat$beta_j,
          dat$w,
          which(f$filt)
        )
        rivw_filtered <- rivw(
          dat$gamma_hat,
          dat$Gamma_hat,
          dat$sX,
          dat$sY,
          lambda,
          rr = rr_filtered
        )$beta
      }
      c(
        act = as.numeric(isTRUE(f$activated)),
        tgt = tgt,
        b_ivw = ivw(
          dat$gamma_hat[sel],
          dat$Gamma_hat[sel],
          dat$sX[sel],
          dat$sY[sel]
        )$beta,
        b_rivw = rivw(
          dat$gamma_hat,
          dat$Gamma_hat,
          dat$sX,
          dat$sY,
          lambda,
          rr = rr
        )$beta,
        b_mrcs = f$beta,
        tgt_filtered = target_filtered,
        b_rivw_filtered = rivw_filtered
      )
    })
    M <- do.call(rbind, reps)
    mt <- mean(M[, "tgt"], na.rm = TRUE)
    rb <- function(col) {
      keep <- is.finite(M[, col]) & is.finite(M[, "tgt"])
      d <- M[keep, col] - M[keep, "tgt"]
      c(
        rb = 100 * mean(d) / mt,
        mcse = 100 * (sd(d) / sqrt(sum(keep))) / abs(mt)
      )
    }
    a <- mean(M[, "act"])
    K <- nrow(M)
    ri <- rb("b_ivw")
    rr2 <- rb("b_rivw")
    rm2 <- rb("b_mrcs")
    rows[[as.character(s)]] <- data.frame(
      het_s = s,
      target = mt,
      activation = a,
      activation_mcse = sqrt(a * (1 - a) / K),
      relbias_ivw = ri["rb"],
      relbias_ivw_mcse = ri["mcse"],
      relbias_rivw = rr2["rb"],
      relbias_rivw_mcse = rr2["mcse"],
      relbias_mrcs = rm2["rb"],
      relbias_mrcs_mcse = rm2["mcse"]
    )
    paired <- M[complete.cases(M), , drop = FALSE]
    means <- colMeans(paired)

    decomposition[[k]] <- data.frame(
      het_s = s,
      nrep = nrow(paired),
      rivw_unfiltered = 100 * (means[["b_rivw"]] / means[["tgt"]] - 1),
      rivw_filtered = 100 *
        (means[["b_rivw_filtered"]] / means[["tgt_filtered"]] - 1),
      rivw_filtered_vs_unfiltered = 100 *
        (means[["b_rivw_filtered"]] / means[["tgt"]] - 1),
      mrcs_filtered = 100 * (means[["b_mrcs"]] / means[["tgt_filtered"]] - 1),
      mrcs_vs_unfiltered = 100 * (means[["b_mrcs"]] / means[["tgt"]] - 1),
      target_change = 100 * (means[["tgt_filtered"]] / means[["tgt"]] - 1)
    )
    message(sprintf("[ident] s=%.2f activation=%.2f", s, a))
  }
  result <- do.call(rbind, rows)
  attr(result, "filter_decomposition") <- do.call(rbind, decomposition)
  result
}

run_filter_sens <- function(
  nrep = 5000,
  seed0 = 4,
  kappa_grid = c(2, 2.5, 3, 3.5, 4)
) {
  lambda <- 4.42
  beta0 <- 0.3
  z <- qnorm(0.975)
  arch <- make_architecture(
    beta0 = beta0,
    het_s = 0.35,
    strength_s = 0.6,
    bg_cor = 0.5,
    pi_inv = 0,
    mu_alpha = 0,
    seed = 40000
  )
  truth <- arch$beta_star
  rows <- list()
  for (kap in kappa_grid) {
    reps <- plapply(seq_len(nrep), function(i) {
      dat <- draw_sample(arch, seed = seed0 + i + round(100 * kap))
      rr <- rerandomize(dat$gamma_hat, dat$sX, lambda)
      sel <- rr$sel
      w <- dat$w
      keep <- sel & rr$v_rb > 0
      g <- rep(FALSE, length(sel))
      g[keep] <- abs(rr$gamma_rb[keep]) / sqrt(rr$v_rb[keep]) > kap
      filt <- keep & g
      tgt <- beta_star_of(dat$gamma, dat$beta_j, dat$w, which(filt))
      Psi_unfilt <- sum((w * (rr$gamma_rb^2 - rr$v_rb))[sel])
      Psi_filt <- sum((w * (rr$gamma_rb^2 - rr$v_rb))[filt])
      b <- cov <- NA_real_
      if (sum(filt) >= 3) {
        b <- sum((w * dat$Gamma_hat * rr$gamma_rb)[filt]) / Psi_filt
        se <- se_rivw(
          (1 / dat$sY[filt]^2),
          rr$gamma_rb[filt],
          rr$v_rb[filt],
          dat$Gamma_hat[filt],
          dat$sY[filt],
          b,
          Psi_filt
        )$corrected
        cov <- (b - z * se <= tgt) & (tgt <= b + z * se)
      }
      c(
        retained = sum(filt),
        null_frac = if (sum(filt) > 0) mean(dat$gamma[filt] == 0) else NA,
        Psi_ratio = Psi_filt / Psi_unfilt,
        beta = b,
        cover = cov,
        tgt = tgt
      )
    })
    M <- do.call(rbind, reps)
    ok <- is.finite(M[, "beta"]) & is.finite(M[, "tgt"])
    K <- sum(ok)
    cv <- mean(M[ok, "cover"])
    d <- M[ok, "beta"] - M[ok, "tgt"]
    se2 <- d^2
    rows[[as.character(kap)]] <- data.frame(
      kappa = kap,
      target = mean(M[ok, "tgt"]),
      retained = mean(M[, "retained"]),
      null_frac = mean(M[, "null_frac"], na.rm = TRUE),
      Psi_filt_over_unfilt = mean(M[, "Psi_ratio"], na.rm = TRUE),
      bias = mean(d),
      bias_mcse = sd(d) / sqrt(K),
      coverage = cv,
      coverage_mcse = sqrt(cv * (1 - cv) / K),
      rmse = sqrt(mean(se2))
    )
    message(sprintf(
      "[filter] kappa=%.1f Psi_ratio=%.3f",
      kap,
      mean(M[, "Psi_ratio"], na.rm = TRUE)
    ))
  }
  do.call(rbind, rows)
}

run_robustness <- function(
  nrep = 5000,
  seed0 = 7,
  methods = c("IVW", "dIVW", "MR-RAPS", "RIVW", "MRCS")
) {
  lambda <- 4.42
  beta0 <- 0.3
  het <- list(het_s = 0.35, strength_s = 0.6, bg_cor = 0.5)
  cells <- list(
    C1 = list(pi_inv = 0.30, mu = 0.010, corr_pleio = TRUE),
    C2 = list(pi_inv = 0.40, mu = 0.015, corr_pleio = TRUE),

    B1 = list(pi_inv = 0.40, mu = 0.010, balanced = TRUE),
    B2 = list(pi_inv = 0.30, mu = 0.015, balanced = TRUE),

    O1 = list(pi_inv = 0.30, mu = 0.010, overlap = 0.3),
    O2 = list(pi_inv = 0.40, mu = 0.010, overlap = 0.5)
  )

  out <- list()
  for (nm in names(cells)) {
    cc <- cells[[nm]]
    km <- match(nm, names(cells))
    arch <- make_architecture(
      beta0 = beta0,
      het_s = het$het_s,
      strength_s = het$strength_s,
      bg_cor = het$bg_cor,
      pi_inv = cc$pi_inv,
      mu_alpha = cc$mu,
      balanced = isTRUE(cc$balanced),
      corr_pleio = isTRUE(cc$corr_pleio),
      seed = 70000 + km
    )
    out[[nm]] <- run_scenario(
      arch,
      nm,
      nrep,
      seed0 + 1000 * km,
      lambda,
      methods = methods,
      overlap = if (is.null(cc$overlap)) 0 else cc$overlap
    )
  }
  do.call(rbind, out)
}

run_power <- function(
  nrep = 5000,
  seed0 = 8,
  beta_grid = seq(-0.10, 0.10, by = 0.025)
) {
  lambda <- 4.42
  meths <- c("IVW", "dIVW", "MR-RAPS", "RIVW", "MRCS")
  scn <- list(
    S0 = list(pi_inv = 0, mu = 0, het_s = 0.35),
    P2 = list(pi_inv = 0.30, mu = 0.010, het_s = 0.35),
    P7 = list(pi_inv = 0.40, mu = 0.015, het_s = 0.35)
  )
  rows <- list()
  for (nm in names(scn)) {
    s <- scn[[nm]]
    km <- match(nm, names(scn))
    for (b0 in beta_grid) {
      arch <- make_architecture(
        beta0 = b0,
        het_s = s$het_s,
        strength_s = 0.6,
        bg_cor = 0.5,
        pi_inv = s$pi_inv,
        mu_alpha = s$mu,
        seed = 80000 + km * 100 + round(1e3 * b0)
      )
      reps <- plapply(seq_len(nrep), function(i) {
        dat <- draw_sample(arch, seed = seed0 + i + 999 * km + round(1e4 * b0))
        r <- one_rep(dat, lambda, methods = meths)
        vapply(
          meths,
          function(m) {
            v <- r[[m]]
            if (is.null(v)) {
              return(0)
            }
            b <- unname(v["beta"])
            se <- unname(v["se"])
            as.numeric(
              is.finite(b) &&
                is.finite(se) &&
                se > 0 &&
                abs(b / se) > qnorm(0.975)
            )
          },
          numeric(1)
        )
      })
      M <- do.call(rbind, reps)
      K <- nrow(M)
      rej <- colMeans(M)
      rows[[paste(nm, b0)]] <- data.frame(
        scenario = nm,
        beta0 = b0,
        target = arch$beta_star,
        method = meths,
        reject = as.numeric(rej),
        reject_mcse = as.numeric(sqrt(rej * (1 - rej) / K))
      )
      message(sprintf("[power] %s beta0=%.3f done", nm, b0))
    }
  }
  do.call(rbind, rows)
}
