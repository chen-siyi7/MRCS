.zeta <- function(mu, c) {
  num <- dnorm(c - mu) - dnorm(-c - mu)
  den <- 1 - pnorm(c - mu) + pnorm(-c - mu)
  den <- pmax(den, 1e-300)
  num / den
}

.sigma2_tr <- function(mu, c) {
  rho <- 1 - pnorm(c - mu) + pnorm(-c - mu)
  rho <- pmax(rho, 1e-300)
  z <- .zeta(mu, c)
  1 -
    2 * mu * z -
    z^2 +
    ((c + mu) * dnorm(c - mu) + (c - mu) * dnorm(-c - mu)) / rho
}

.mrcs_cpp_ok <- FALSE
if (requireNamespace("Rcpp", quietly = TRUE)) {
  .mrcs_cpp_ok <- tryCatch(
    {
      Rcpp::cppFunction(
        includes = r"---(
static inline double dens1(double x, double mean, double var) {
  if (var < 1e-300)
    var = 1e-300;
  return R::dnorm(x, mean, std::sqrt(var), 0);
}
)---",
        code = r"---(
List mrcs_em_cpp(NumericVector gt, NumericVector Gt, NumericVector vrb, NumericVector sY2,
                 NumericVector w, double Psi_d, double sigma_alpha2, double M,
                 double mua_init, NumericVector b_starts, NumericVector pi_starts,
                 double pi_min, int max_it, double tol) {
  const int n = gt.size();
  const int S = b_starts.size();

  double best_ll = R_NegInf, best_b = 0, best_mua = 0, best_pi = 0;
  NumericVector best_tau(n);
  NumericVector tau(n);

  for (int s = 0; s < S; ++s) {
    double b = b_starts[s], pival = pi_starts[s], mua = mua_init;
    double ll_old = R_NegInf, ll_estep = R_NegInf;

    for (int it = 0; it < max_it; ++it) {
      long double ll_acc = 0.0L;
      for (int j = 0; j < n; ++j) {
        double bb = b * b * vrb[j];
        double f0 = dens1(Gt[j], b * gt[j], sY2[j] + bb);
        double f1 = dens1(Gt[j], mua + b * gt[j], sY2[j] + sigma_alpha2 + bb);
        double m = (1.0 - pival) * f0 + pival * f1;
        if (m < 1e-300)
          m = 1e-300;
        tau[j] = pival * f1 / m;
        ll_acc += std::log((long double)m);
      }

      ll_estep = (double)ll_acc;
      long double num_mu = 0.0L, den_mu = 0.0L;
      for (int j = 0; j < n; ++j) {
        num_mu += w[j] * tau[j] * (Gt[j] - b * gt[j]);
        den_mu += w[j] * tau[j];
      }
      double num_mu_d = (double)num_mu, den_mu_d = (double)den_mu;
      mua = (den_mu_d > 0.0) ? num_mu_d / den_mu_d : 0.0;
      if (mua < 0.0)
        mua = 0.0;
      else if (mua > M)
        mua = M;

      long double Np = 0.0L;
      for (int j = 0; j < n; ++j)
        Np += w[j] * (Gt[j] - tau[j] * mua) * gt[j];
      b = (double)Np / Psi_d;

      long double sp = 0.0L;
      for (int j = 0; j < n; ++j)
        sp += tau[j];
      pival = (double)sp / (double)n;
      if (pival < pi_min)
        pival = pi_min;
      else if (pival > 1.0 - pi_min)
        pival = 1.0 - pi_min;

      if (R_finite(ll_estep) && std::fabs(ll_estep - ll_old) < tol)
        break;
      ll_old = ll_estep;
    }

    long double ll_final = 0.0L;
    for (int j = 0; j < n; ++j) {
      double bb = b * b * vrb[j];
      double f0 = dens1(Gt[j], b * gt[j], sY2[j] + bb);
      double f1 = dens1(Gt[j], mua + b * gt[j], sY2[j] + sigma_alpha2 + bb);
      double m = (1.0 - pival) * f0 + pival * f1;
      if (m < 1e-300)
        m = 1e-300;
      tau[j] = pival * f1 / m;
      ll_final += std::log((long double)m);
    }

    double ll_final_d = (double)ll_final;
    if (R_finite(ll_final_d) && ll_final_d > best_ll) {
      best_ll = ll_final_d;
      best_b = b;
      best_mua = mua;
      best_pi = pival;
      for (int j = 0; j < n; ++j)
        best_tau[j] = tau[j];
    }
  }

  return List::create(_["beta"] = best_b, _["mu_alpha"] = best_mua, _["pi"] = best_pi,
                      _["tau"] = best_tau, _["loglik"] = best_ll);
}
)---",
        env = environment()
      )
      TRUE
    },
    error = function(e) FALSE
  )
}

ivw <- function(gamma_hat, Gamma_hat, sX, sY) {
  w <- 1 / sY^2
  num <- sum(w * Gamma_hat * gamma_hat)
  den <- sum(w * gamma_hat^2)
  b <- num / den
  se <- sqrt(sum(w^2 * gamma_hat^2 * (sY^2 + b^2 * sX^2))) / den
  list(beta = b, se = se, n = length(gamma_hat))
}

divw <- function(gamma_hat, Gamma_hat, sX, sY, use_pkg = TRUE) {
  if (use_pkg && requireNamespace("mr.divw", quietly = TRUE)) {
    fit <- try(mr.divw::mr.divw(gamma_hat, Gamma_hat, sX, sY), silent = TRUE)
    if (!inherits(fit, "try-error")) {
      return(list(beta = fit$beta.hat, se = fit$beta.se, n = length(gamma_hat)))
    }
  }
  w <- 1 / sY^2
  num <- sum(w * Gamma_hat * gamma_hat)
  den <- sum(w * (gamma_hat^2 - sX^2))
  den <- ifelse(abs(den) < .Machine$double.eps, sign(den) * 1e-8 + 1e-8, den)
  b <- num / den

  V <- sum(
    w^2 *
      ((sY^2 + b^2 * sX^2) *
        (gamma_hat^2 - sX^2) +
        (b * sX^2)^2 +
        b^2 * sX^2 * (gamma_hat^2 - sX^2))
  )
  se <- sqrt(max(V, 0)) / abs(den)
  list(beta = b, se = se, n = length(gamma_hat))
}

mr_raps_wrap <- function(
  gamma_hat,
  Gamma_hat,
  sX,
  sY,
  over.dispersion = TRUE,
  loss.function = "tukey"
) {
  if (!requireNamespace("mr.raps", quietly = TRUE)) {
    return(list(
      beta = NA_real_,
      se = NA_real_,
      n = length(gamma_hat),
      note = "install mr.raps"
    ))
  }
  fit <- try(
    mr.raps::mr.raps.mle(
      gamma_hat,
      Gamma_hat,
      sX,
      sY,
      over.dispersion = over.dispersion
    ),
    silent = TRUE
  )
  if (inherits(fit, "try-error")) {
    return(list(
      beta = NA_real_,
      se = NA_real_,
      n = length(gamma_hat),
      note = "mr.raps failed"
    ))
  }
  list(beta = fit$beta.hat, se = fit$beta.se, n = length(gamma_hat))
}

mixie_wrap <- function(gamma_hat, Gamma_hat, sX, sY) {
  if (!requireNamespace("mixIE", quietly = TRUE)) {
    return(list(
      beta = NA_real_,
      se = NA_real_,
      n = length(gamma_hat),
      note = "install mixIE"
    ))
  }
  fit <- try(
    suppressWarnings(
      mixIE::mixIE_MA(gamma_hat, Gamma_hat, sX, sY, n = length(gamma_hat))
    ),
    silent = TRUE
  )
  if (inherits(fit, "try-error") || is.null(fit$theta_BIC_MA)) {
    return(list(
      beta = NA_real_,
      se = NA_real_,
      n = length(gamma_hat),
      note = "mixIE_MA call failed; check str(fit)"
    ))
  }
  list(
    beta = as.numeric(fit$theta_BIC_MA[1]),
    se = as.numeric(fit$se_BIC_MA[1]),
    tau = fit$tau_BIC_MA,
    n = length(gamma_hat)
  )
}

rerandomize <- function(gamma_hat, sX, lambda, eta = 1) {
  p <- length(gamma_hat)
  Z <- rnorm(p, 0, eta)
  Tstat <- gamma_hat / sX + Z
  sel <- abs(Tstat) > lambda
  Vini <- sX^2 * (1 + eta^2) / eta^2

  gamma_rb <- rep(NA_real_, p)
  v_rb <- rep(NA_real_, p)
  if (any(sel)) {
    idx <- which(sel)
    u <- gamma_hat[idx] / (sX[idx] * eta)
    cc <- lambda / eta
    gamma_rb[idx] <- gamma_hat[idx] - (sX[idx] / eta) * .zeta(u, cc)
    Sigma2 <- (sX[idx] / eta)^2 * .sigma2_tr(u, cc)
    v_rb[idx] <- Vini[idx] - Sigma2
  }
  list(sel = sel, Tstat = Tstat, gamma_rb = gamma_rb, v_rb = v_rb, Vini = Vini)
}

rivw <- function(gamma_hat, Gamma_hat, sX, sY, lambda, eta = 1, rr = NULL) {
  if (is.null(rr)) {
    rr <- rerandomize(gamma_hat, sX, lambda, eta)
  }
  sel <- rr$sel
  if (sum(sel) < 3L) {
    return(list(beta = NA_real_, se = NA_real_, n = sum(sel)))
  }
  w <- 1 / sY[sel]^2
  grb <- rr$gamma_rb[sel]
  vrb <- rr$v_rb[sel]
  G <- Gamma_hat[sel]
  Np <- sum(w * G * grb)
  Psi <- sum(w * (grb^2 - vrb))
  delta <- 0.05 * sum(w * grb^2)
  Psi_d <- max(Psi, delta)
  b <- Np / Psi_d
  se <- se_rivw(w, grb, vrb, G, sY[sel], b, Psi_d)
  list(
    beta = b,
    se = se$corrected,
    se_naive = se$naive,
    se_Q = se$Q,
    se_full = se$full,
    phi = se$phi,
    n = sum(sel),
    sel = sel,
    rr = rr,
    Psi = Psi
  )
}

three_sample_ivw <- function(gamma_hat_est, Gamma_hat, sX, sY, sel) {
  divw(gamma_hat_est[sel], Gamma_hat[sel], sX[sel], sY[sel], use_pkg = FALSE)
}

mrcs <- function(
  gamma_hat,
  Gamma_hat,
  sX,
  sY,
  lambda,
  eta = 1,
  kappa = 3,
  sigma_alpha2 = 0,
  cM = 3,
  pi_min = 0.02,
  gate_level = 0.10,
  verbose = FALSE,
  rr = NULL
) {
  if (is.null(rr)) {
    rr <- rerandomize(gamma_hat, sX, lambda, eta)
  }
  sel <- rr$sel

  fit_rivw <- rivw(gamma_hat, Gamma_hat, sX, sY, lambda, eta, rr = rr)
  if (sum(sel) < 5L) {
    return(list(
      beta = NA_real_,
      se = NA_real_,
      n = sum(sel),
      source = "mrcs-nofit",
      activated = FALSE
    ))
  }

  grb_all <- rr$gamma_rb
  vrb_all <- rr$v_rb
  keep <- sel & (vrb_all > 0)
  ghat_g <- rep(FALSE, length(sel))
  ghat_g[keep] <- abs(grb_all[keep]) / sqrt(vrb_all[keep]) > kappa
  filt <- keep & ghat_g
  n <- sum(filt)
  if (n < 5L) {
    return(list(
      beta = NA_real_,
      se = NA_real_,
      n = n,
      source = "mrcs-nofit",
      activated = FALSE
    ))
  }

  grb <- grb_all[filt]
  vrb <- vrb_all[filt]
  sY_f <- sY[filt]
  w <- 1 / sY_f^2
  s <- sign(grb)
  gt <- abs(grb)
  Gt <- s * Gamma_hat[filt]
  M <- cM * sd(Gt)
  delta <- 0.05 * sum(w * gt^2)
  Psi_hat <- sum(w * (gt^2 - vrb))
  Psi_d <- max(Psi_hat, delta)

  dens <- function(x, mean, var) dnorm(x, mean, sqrt(pmax(var, 1e-300)))
  loglik_single <- function(b) {
    sum(log(dens(Gt, b * gt, sY_f^2 + b^2 * vrb)))
  }

  b_rivw_f <- sum(w * Gt * gt) / Psi_d
  ll_rivw <- loglik_single(b_rivw_f)

  em_once <- function(b0, pi0, max_it = 300, tol = 1e-7) {
    b <- b0
    pival <- pi0
    mua <- 0.01 * sd(Gt)
    ll_old <- -Inf
    for (it in seq_len(max_it)) {
      f0 <- dens(Gt, b * gt, sY_f^2 + b^2 * vrb)
      f1 <- dens(Gt, mua + b * gt, sY_f^2 + sigma_alpha2 + b^2 * vrb)
      m <- (1 - pival) * f0 + pival * f1
      m <- pmax(m, 1e-300)
      tau <- pival * f1 / m

      num_mu <- sum(w * tau * (Gt - b * gt))
      den_mu <- sum(w * tau)
      mua <- min(max(ifelse(den_mu > 0, num_mu / den_mu, 0), 0), M)
      Np <- sum(w * (Gt - tau * mua) * gt)
      b <- Np / Psi_d
      pival <- mean(tau)
      pival <- min(max(pival, pi_min), 1 - pi_min)
      ll <- sum(log(m))
      if (is.finite(ll) && abs(ll - ll_old) < tol) {
        break
      }
      ll_old <- ll
    }
    f0 <- dens(Gt, b * gt, sY_f^2 + b^2 * vrb)
    f1 <- dens(Gt, mua + b * gt, sY_f^2 + sigma_alpha2 + b^2 * vrb)
    m <- pmax((1 - pival) * f0 + pival * f1, 1e-300)
    tau <- pival * f1 / m
    list(beta = b, mu_alpha = mua, pi = pival, tau = tau, loglik = sum(log(m)))
  }

  wald <- Gt / gt
  b_starts <- unique(c(
    as.numeric(quantile(
      wald,
      c(.1, .25, .5, .75, .9),
      names = FALSE,
      na.rm = TRUE
    )),
    fit_rivw$beta
  ))
  if (isTRUE(.mrcs_cpp_ok)) {
    bs <- rep(b_starts, each = 2L)
    ps <- rep(c(0.25, 0.50), times = length(b_starts))
    best <- mrcs_em_cpp(
      gt,
      Gt,
      vrb,
      sY_f^2,
      w,
      Psi_d,
      sigma_alpha2,
      M,
      0.01 * sd(Gt),
      bs,
      ps,
      pi_min,
      300L,
      1e-7
    )
  } else {
    fits <- list()
    k <- 0
    for (b0 in b_starts) {
      for (p0 in c(0.25, 0.50)) {
        k <- k + 1
        fits[[k]] <- em_once(b0, p0)
      }
    }
    lls <- vapply(fits, function(f) f$loglik, numeric(1))
    best <- fits[[which.max(lls)]]
  }

  ll_mix <- best$loglik
  Dl <- ll_mix - ll_rivw

  b <- best$beta
  se <- se_rivw(w, gt, vrb, Gt, sY_f, b, Psi_d)$corrected

  activated <- is.finite(best$mu_alpha) &&
    best$mu_alpha > 1e-8 &&
    best$pi > pi_min + 1e-8

  r <- Gt - b * gt
  inv <- best$tau > 0.5
  qhat <- NA_real_
  binom_p <- NA_real_
  skew_p <- NA_real_
  if (sum(inv) >= 3L) {
    Pp <- sum(r[inv] > 0)
    Pm <- sum(r[inv] < 0)
    qhat <- if ((Pp + Pm) > 0) Pp / (Pp + Pm) else 0.5
    binom_p <- binom.test(Pp, Pp + Pm, 0.5)$p.value
    skew_p <- dagostino_skew_p(r[inv])
  }

  g_strength <- abs(grb) / sqrt(vrb)
  flagged_are_strongest <- if (sum(inv) >= 1L && sum(!inv) >= 1L) {
    median(g_strength[inv]) / median(g_strength[!inv])
  } else {
    NA_real_
  }
  symmetric_residuals <- isTRUE(
    (!is.na(qhat) && qhat >= 0.35 && qhat <= 0.65) ||
      (!is.na(binom_p) && binom_p > gate_level) ||
      (!is.na(skew_p) && skew_p > gate_level)
  )

  if (verbose) {
    cat(sprintf(
      "MRCS counterexample: n=%d mu_a=%.4f pi=%.3f act=%s Dl=%.1f\n",
      n,
      best$mu_alpha,
      best$pi,
      activated,
      Dl
    ))
  }
  list(
    beta = b,
    se = se,
    n = n,
    source = "mrcs",
    activated = activated,
    Dl = Dl,
    qhat = qhat,
    binom_p = binom_p,
    skew_p = skew_p,
    symmetric_residuals = symmetric_residuals,
    flagged_are_strongest = flagged_are_strongest,
    mu_alpha = best$mu_alpha,
    pi = best$pi,
    tau = best$tau,
    filt = filt
  )
}
