harmonize_pair <- function(
  exposure_id,
  outcome_id,
  pval = 5e-8,
  clump_r2 = 0.001,
  clump_kb = 10000
) {
  stopifnot(requireNamespace("TwoSampleMR", quietly = TRUE))
  inst <- TwoSampleMR::extract_instruments(
    exposure_id,
    p1 = pval,
    clump = TRUE,
    r2 = clump_r2,
    kb = clump_kb
  )
  if (is.null(inst) || nrow(inst) < 3L) {
    stop("fewer than 3 instruments extracted for ", exposure_id)
  }
  outc <- TwoSampleMR::extract_outcome_data(inst$SNP, outcome_id)
  dat <- TwoSampleMR::harmonise_data(inst, outc, action = 2)
  dat <- dat[dat$mr_keep, ]

  strip <- function(x) trimws(sub("\\|\\|.*$", "", as.character(x)[1]))
  list(
    gamma_hat = dat$beta.exposure,
    Gamma_hat = dat$beta.outcome,
    sX = dat$se.exposure,
    sY = dat$se.outcome,
    dat = dat,
    exposure_trait = strip(dat$exposure),
    outcome_trait = strip(dat$outcome)
  )
}

.rivw_se_full <- function(f, Gamma_hat, sY) {
  if (
    is.null(f$sel) ||
      is.null(f$rr) ||
      is.null(f$Psi) ||
      is.null(f$beta) ||
      !is.finite(f$beta)
  ) {
    return(NA_real_)
  }
  sel <- f$sel
  w <- 1 / sY[sel]^2
  grb <- f$rr$gamma_rb[sel]
  vrb <- f$rr$v_rb[sel]
  G <- Gamma_hat[sel]
  sYs <- sY[sel]
  b <- f$beta
  Psi_d <- max(f$Psi, 0.05 * sum(w * grb^2))
  Vn <- sum(w^2 * grb^2 * (sYs^2 + b^2 * vrb))
  r <- G - b * grb
  h <- r^2 - sYs^2 - b^2 * vrb
  Delta_het <- max(sum(w^2 * vrb * h), 0)
  sqrt(max(Vn, 0) + Delta_het) / Psi_d
}

run_application <- function(
  h,
  lambda = qnorm(1 - 5e-8 / 2),
  eta = 1,
  kappa = 3,
  B = 500,
  seed = 1
) {
  gh <- h$gamma_hat
  Gh <- h$Gamma_hat
  sX <- h$sX
  sY <- h$sY
  set.seed(seed)
  f_ivw <- ivw(gh, Gh, sX, sY)
  f_divw <- divw(gh, Gh, sX, sY)
  f_raps <- mr_raps_wrap(gh, Gh, sX, sY)

  rr_shared <- rerandomize(gh, sX, lambda, eta)
  f_rivw <- rivw(gh, Gh, sX, sY, lambda, eta, rr = rr_shared)
  f_mrcs <- mrcs(gh, Gh, sX, sY, lambda, eta, kappa = kappa, rr = rr_shared)
  ci_mrcs <- boot_rivw(
    gh,
    Gh,
    sX,
    sY,
    function(a, b, c, d) mrcs(a, b, c, d, lambda, eta, kappa = kappa),
    B = B
  )$ci
  phi <- if (is.finite(f_rivw$se) && f_rivw$se > 0) {
    (f_rivw$se_Q / f_rivw$se)^2
  } else {
    NA_real_
  }

  n_all <- length(gh)
  n_rivw <- if (!is.null(f_rivw$n)) f_rivw$n else NA_integer_
  n_mrcs <- if (!is.null(f_mrcs$n)) f_mrcs$n else NA_integer_

  se0_rivw <- if (!is.null(f_rivw$se_naive)) f_rivw$se_naive else f_rivw$se

  seF_rivw <- if (!is.null(f_rivw$se_full)) {
    f_rivw$se_full
  } else {
    .rivw_se_full(f_rivw, Gh, sY)
  }
  Dhet_rivw <- if (is.finite(seF_rivw) && is.finite(se0_rivw)) {
    seF_rivw^2 - se0_rivw^2
  } else {
    NA_real_
  }

  mk <- function(
    nm,
    b,
    se,
    lo,
    hi,
    n,
    ph = NA_real_,
    se0 = NA_real_,
    dhet = NA_real_,
    sefull = NA_real_
  ) {
    data.frame(
      estimator = nm,
      beta = b,
      se = se,
      ci_lo = lo,
      ci_hi = hi,
      n = n,
      phi = ph,
      se_0 = se0,
      Delta_het = dhet,
      se_full = sefull,
      stringsAsFactors = FALSE
    )
  }
  rows <- list(
    mk(
      "IVW",
      f_ivw$beta,
      f_ivw$se,
      f_ivw$beta - 1.96 * f_ivw$se,
      f_ivw$beta + 1.96 * f_ivw$se,
      n_all
    ),
    mk(
      "dIVW",
      f_divw$beta,
      f_divw$se,
      f_divw$beta - 1.96 * f_divw$se,
      f_divw$beta + 1.96 * f_divw$se,
      n_all
    ),
    mk(
      "MR-RAPS",
      f_raps$beta,
      f_raps$se,
      f_raps$beta - 1.96 * f_raps$se,
      f_raps$beta + 1.96 * f_raps$se,
      n_all
    ),

    mk(
      "RIVW",
      f_rivw$beta,
      se0_rivw,
      f_rivw$beta - 1.96 * se0_rivw,
      f_rivw$beta + 1.96 * se0_rivw,
      n_rivw,
      phi,
      se0_rivw,
      Dhet_rivw,
      seF_rivw
    ),
    mk(
      "RIVW-full",
      f_rivw$beta,
      seF_rivw,
      f_rivw$beta - 1.96 * seF_rivw,
      f_rivw$beta + 1.96 * seF_rivw,
      n_rivw,
      phi,
      se0_rivw,
      Dhet_rivw,
      seF_rivw
    ),
    mk(
      "RIVW-emp",
      f_rivw$beta,
      f_rivw$se,
      f_rivw$beta - 1.96 * f_rivw$se,
      f_rivw$beta + 1.96 * f_rivw$se,
      n_rivw
    ),
    mk(
      "RIVW-Q",
      f_rivw$beta,
      f_rivw$se_Q,
      f_rivw$beta - 1.96 * f_rivw$se_Q,
      f_rivw$beta + 1.96 * f_rivw$se_Q,
      n_rivw,
      phi
    )
  )
  if (requireNamespace("mixIE", quietly = TRUE)) {
    f_mix <- try(mixie_wrap(gh, Gh, sX, sY), silent = TRUE)
    if (
      !inherits(f_mix, "try-error") &&
        length(f_mix$beta) == 1L &&
        is.finite(f_mix$beta)
    ) {
      rows <- c(
        rows,
        list(mk(
          "mixIE",
          f_mix$beta,
          f_mix$se,
          f_mix$beta - 1.96 * f_mix$se,
          f_mix$beta + 1.96 * f_mix$se,
          n_all
        ))
      )
    }
  }
  rows <- c(
    rows,
    list(mk("MRCS", f_mrcs$beta, f_mrcs$se, ci_mrcs[1], ci_mrcs[2], n_mrcs))
  )
  out <- do.call(rbind, rows)
  diag <- NULL
  if (isTRUE(f_mrcs$activated) && !is.null(f_mrcs$tau)) {
    idxf <- which(f_mrcs$filt)
    invset <- idxf[f_mrcs$tau > 0.5]
    strength <- abs(gh) / sX
    wald <- Gh / gh
    rest <- setdiff(idxf, invset)
    diag <- data.frame(
      n_flagged = length(invset),
      n_analyzed = length(idxf),
      frac_flagged = length(invset) / length(idxf),
      median_strength_flagged = median(strength[invset]),
      median_strength_rest = median(strength[rest]),
      median_wald_flagged = median(wald[invset]),
      median_wald_rest = median(wald[rest]),
      ivw_drop_flagged = if (length(invset)) {
        ivw(gh[-invset], Gh[-invset], sX[-invset], sY[-invset])$beta
      } else {
        NA_real_
      },
      mrcs_beta = f_mrcs$beta
    )
  }
  list(table = out, phi = phi, mrcs_diag = diag, mrcs_fit = f_mrcs)
}

run_weak_instrument <- function(
  exposure_id = "ukb-b-3957",
  outcome_id = "ieu-a-7",
  thresholds = c(5e-8, 1e-6, 1e-5, 1e-4),
  eta = 1,
  seed = 1
) {
  rows <- list()
  for (pv in thresholds) {
    h <- try(harmonize_pair(exposure_id, outcome_id, pval = pv), silent = TRUE)
    if (inherits(h, "try-error")) {
      message("  skipped threshold ", pv)
      next
    }

    set.seed(seed)
    lambda <- qnorm(1 - pv / 2)
    Fbar <- mean((h$gamma_hat / h$sX)^2)
    f_ivw <- ivw(h$gamma_hat, h$Gamma_hat, h$sX, h$sY)
    f_rivw <- rivw(h$gamma_hat, h$Gamma_hat, h$sX, h$sY, lambda, eta)

    se0 <- if (!is.null(f_rivw$se_naive)) f_rivw$se_naive else NA_real_
    seF <- if (!is.null(f_rivw$se_full)) {
      f_rivw$se_full
    } else {
      .rivw_se_full(f_rivw, h$Gamma_hat, h$sY)
    }
    rows[[as.character(pv)]] <- data.frame(
      exposure_trait = h$exposure_trait,
      outcome_trait = h$outcome_trait,
      threshold = pv,
      K = length(h$gamma_hat),
      K_rivw = f_rivw$n,
      mean_F = Fbar,
      IVW = f_ivw$beta,
      IVW_se = f_ivw$se,
      RIVW = f_rivw$beta,
      RIVW_se_0 = se0,
      RIVW_se_full = seF,
      RIVW_se_emp = f_rivw$se,
      RIVW_se_Q = f_rivw$se_Q,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}
