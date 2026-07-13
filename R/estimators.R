## estimators.R
## Estimators for the rerandomized-MR / MRCS study.
## Implements, from the manuscript equations (no table values are hardcoded):
##   ivw()            uncorrected inverse-variance weighting
##   divw()           debiased IVW (Ye, Shao, Kang 2021); manual + optional mr.divw
##   mr_raps_wrap()   MR-RAPS (Zhao et al. 2020) via the mr.raps package
##   rerandomize()    Ma et al. (2023) rerandomized selection + Rao-Blackwell step
##   rivw()           Ma et al. (2023) rerandomized corrected score (recommended)
##   mrcs()           optional valid/invalid mixture on the rerandomized statistics
##   mixie_wrap()     mixIE (Lin et al. 2021) via the mixIE package
##   three_sample_ivw() winner's-curse-free oracle using an independent estimation sample
##
## Conventions: gamma_hat = SNP-exposure estimate, Gamma_hat = SNP-outcome estimate,
## sX = SE(gamma_hat), sY = SE(Gamma_hat), weights w = 1/sY^2.

## ---------- truncated-normal helpers (Ma et al. 2023, closed forms) ----------

## zeta(mu, c) = [phi(c-mu) - phi(-c-mu)] / [1 - Phi(c-mu) + Phi(-c-mu)]
.zeta <- function(mu, c) {
  num <- dnorm(c - mu) - dnorm(-c - mu)
  den <- 1 - pnorm(c - mu) + pnorm(-c - mu)
  den <- pmax(den, 1e-300)
  num / den
}

## sigma^2_tr(mu, c) = Var(W | |W|>c),  W ~ N(mu, 1)
## = 1 - 2 mu zeta - zeta^2 + [(c+mu) phi(c-mu) + (c-mu) phi(-c-mu)] / rho
.sigma2_tr <- function(mu, c) {
  rho <- 1 - pnorm(c - mu) + pnorm(-c - mu)
  rho <- pmax(rho, 1e-300)
  z <- .zeta(mu, c)
  1 - 2 * mu * z - z^2 +
    ((c + mu) * dnorm(c - mu) + (c - mu) * dnorm(-c - mu)) / rho
}

## ---- optional Rcpp acceleration of the MRCS multi-start EM ------------------
## Compiles R/mrcs_em.cpp once (per R process) if Rcpp and a C++ compiler are
## available. If anything is missing or the compile fails, .mrcs_cpp_ok stays
## FALSE and mrcs() transparently uses the pure-R em_once(). Requires, on macOS,
## the Xcode command-line tools (xcode-select --install) and the Rcpp package.
.mrcs_cpp_ok <- FALSE
## The MRCS EM is written in C++ and embedded here as a string, compiled once per
## R process via Rcpp::sourceCpp(code=). No separate .cpp file is needed. It is a
## bit-exact reimplementation of em_once() below; if Rcpp or a C++ compiler is
## unavailable the compile fails quietly and mrcs() uses the pure-R em_once().
.mrcs_em_code <- r"---(
// mrcs_em.cpp -- Rcpp port of the MRCS multi-start EM (the inner hot loop).
// Mirrors the pure-R em_once() in estimators.R exactly:
//  * E-step densities use R's dnorm (identical numerics to the R path);
//  * convergence is checked on the E-step log-likelihood (pre-M-step m), as in R;
//  * after the loop, tau and the returned log-likelihood are recomputed at the
//    final parameters; the best start is the one with the largest final loglik.
// Falls back to pure R (estimators.R) automatically if this file will not compile.
#include <Rcpp.h>
using namespace Rcpp;

static inline double dens1(double x, double mean, double var) {
  if (var < 1e-300) var = 1e-300;
  return R::dnorm(x, mean, std::sqrt(var), 0);
}

// [[Rcpp::export]]
List mrcs_em_cpp(NumericVector gt, NumericVector Gt, NumericVector vrb,
                 NumericVector sY2, NumericVector w, double Psi_d,
                 double sigma_alpha2, double M, double mua_init,
                 NumericVector b_starts, NumericVector pi_starts,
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
      // ---- E-step: densities and responsibilities at current (b, mua, pival) ----
      long double ll_acc = 0.0L;
      for (int j = 0; j < n; ++j) {
        double bb = b * b * vrb[j];
        double f0 = dens1(Gt[j], b * gt[j],       sY2[j] + bb);
        double f1 = dens1(Gt[j], mua + b * gt[j],  sY2[j] + sigma_alpha2 + bb);
        double m  = (1.0 - pival) * f0 + pival * f1;
        if (m < 1e-300) m = 1e-300;
        tau[j]    = pival * f1 / m;
        ll_acc += std::log((long double)m);
      }

      ll_estep = (double)ll_acc;
      // ---- M-step: mu_alpha before beta (clamped to [0, M]) ----
      long double num_mu = 0.0L, den_mu = 0.0L;
      for (int j = 0; j < n; ++j) { num_mu += w[j]*tau[j]*(Gt[j]-b*gt[j]); den_mu += w[j]*tau[j]; }
      double num_mu_d = (double)num_mu, den_mu_d = (double)den_mu;
      mua = (den_mu_d > 0.0) ? num_mu_d / den_mu_d : 0.0;
      if (mua < 0.0) mua = 0.0; else if (mua > M) mua = M;

      long double Np = 0.0L;
      for (int j = 0; j < n; ++j) Np += w[j] * (Gt[j] - tau[j]*mua) * gt[j];
      b = (double)Np / Psi_d;

      long double sp = 0.0L; for (int j = 0; j < n; ++j) sp += tau[j];
      pival = (double)sp / (double)n;
      if (pival < pi_min) pival = pi_min; else if (pival > 1.0 - pi_min) pival = 1.0 - pi_min;

      if (R_finite(ll_estep) && std::fabs(ll_estep - ll_old) < tol) break;
      ll_old = ll_estep;
    }

    // ---- final recompute at converged parameters ----
    long double ll_final = 0.0L;
    for (int j = 0; j < n; ++j) {
      double bb = b * b * vrb[j];
      double f0 = dens1(Gt[j], b * gt[j],      sY2[j] + bb);
      double f1 = dens1(Gt[j], mua + b * gt[j], sY2[j] + sigma_alpha2 + bb);
      double m  = (1.0 - pival) * f0 + pival * f1;
      if (m < 1e-300) m = 1e-300;
      tau[j]    = pival * f1 / m;
      ll_final += std::log((long double)m);
    }

    double ll_final_d = (double)ll_final;
    if (R_finite(ll_final_d) && ll_final_d > best_ll) {
      best_ll = ll_final_d; best_b = b; best_mua = mua; best_pi = pival;
      for (int j = 0; j < n; ++j) best_tau[j] = tau[j];
    }
  }

  return List::create(_["beta"] = best_b, _["mu_alpha"] = best_mua,
                      _["pi"] = best_pi, _["tau"] = best_tau, _["loglik"] = best_ll);
}
)---"
local({
  if (!requireNamespace("Rcpp", quietly = TRUE)) return(invisible())
  ok <- tryCatch({ Rcpp::sourceCpp(code = .mrcs_em_code); TRUE },
                 error = function(e) FALSE)
  assign(".mrcs_cpp_ok", ok, envir = .GlobalEnv)
})

## ---------- plain estimators on a supplied instrument set ----------

ivw <- function(gamma_hat, Gamma_hat, sX, sY) {
  w <- 1 / sY^2
  num <- sum(w * Gamma_hat * gamma_hat)
  den <- sum(w * gamma_hat^2)
  b <- num / den
  se <- sqrt(sum(w^2 * gamma_hat^2 * (sY^2 + b^2 * sX^2)) ) / den
  list(beta = b, se = se, n = length(gamma_hat))
}

## Debiased IVW (Ye, Shao, Kang 2021): subtract sX^2 in the denominator.
## Uses mr.divw if available, else the closed form.
divw <- function(gamma_hat, Gamma_hat, sX, sY, use_pkg = TRUE) {
  if (use_pkg && requireNamespace("mr.divw", quietly = TRUE)) {
    fit <- try(mr.divw::mr.divw(gamma_hat, Gamma_hat, sX, sY), silent = TRUE)
    if (!inherits(fit, "try-error"))
      return(list(beta = fit$beta.hat, se = fit$beta.se, n = length(gamma_hat)))
  }
  w <- 1 / sY^2
  num <- sum(w * Gamma_hat * gamma_hat)
  den <- sum(w * (gamma_hat^2 - sX^2))
  den <- ifelse(abs(den) < .Machine$double.eps, sign(den) * 1e-8 + 1e-8, den)
  b <- num / den
  ## first-order SE (Ye et al. 2021, eq. for the variance estimator)
  V <- sum(w^2 * ((sY^2 + b^2 * sX^2) * (gamma_hat^2 - sX^2) +
                    (b * sX^2)^2 + b^2 * sX^2 * (gamma_hat^2 - sX^2)))
  se <- sqrt(max(V, 0)) / abs(den)
  list(beta = b, se = se, n = length(gamma_hat))
}

## MR-RAPS (Zhao et al. 2020) via the mr.raps package (robust adjusted profile score).
mr_raps_wrap <- function(gamma_hat, Gamma_hat, sX, sY,
                         over.dispersion = TRUE, loss.function = "tukey") {
  if (!requireNamespace("mr.raps", quietly = TRUE))
    return(list(beta = NA_real_, se = NA_real_, n = length(gamma_hat),
                note = "install mr.raps"))
  fit <- try(mr.raps::mr.raps.mle(gamma_hat, Gamma_hat, sX, sY,
                                  over.dispersion = over.dispersion),
             silent = TRUE)
  if (inherits(fit, "try-error"))
    return(list(beta = NA_real_, se = NA_real_, n = length(gamma_hat),
                note = "mr.raps failed"))
  list(beta = fit$beta.hat, se = fit$beta.se, n = length(gamma_hat))
}

## mixIE (Lin, Deng, Pan 2021), package github ZhaotongL/mixIE. The main estimator
## is mixIE_MA(b_exp, b_out, se_exp, se_out, n, ...) where n is the number of
## instruments; the BIC-selected causal slope is theta_BIC_MA and its SE se_BIC_MA.
## The optimizer emits convergence warnings that are harmless when the estimate is
## finite, so we suppress them.
mixie_wrap <- function(gamma_hat, Gamma_hat, sX, sY) {
  if (!requireNamespace("mixIE", quietly = TRUE))
    return(list(beta = NA_real_, se = NA_real_, n = length(gamma_hat),
                note = "install mixIE"))
  fit <- try(suppressWarnings(
    mixIE::mixIE_MA(gamma_hat, Gamma_hat, sX, sY, n = length(gamma_hat))),
    silent = TRUE)
  if (inherits(fit, "try-error") || is.null(fit$theta_BIC_MA))
    return(list(beta = NA_real_, se = NA_real_, n = length(gamma_hat),
                note = "mixIE_MA call failed; check str(fit)"))
  list(beta = as.numeric(fit$theta_BIC_MA[1]),
       se   = as.numeric(fit$se_BIC_MA[1]),
       tau  = fit$tau_BIC_MA,
       n = length(gamma_hat))
}

## ---------- rerandomized selection and Rao-Blackwell step (Ma et al. 2023) ----

## Draws rerandomization noise, selects |T|>lambda, returns RB estimates and
## per-instrument variances on the full candidate set (sel marks the selected).
rerandomize <- function(gamma_hat, sX, lambda, eta = 1) {
  p <- length(gamma_hat)
  Z <- rnorm(p, 0, eta)
  Tstat <- gamma_hat / sX + Z
  sel <- abs(Tstat) > lambda
  Vini <- sX^2 * (1 + eta^2) / eta^2
  ## The bias-reduced quantities are only ever read on the selected set downstream,
  ## so compute the (expensive) truncated-normal corrections on selected only.
  gamma_rb <- rep(NA_real_, p)
  v_rb     <- rep(NA_real_, p)
  if (any(sel)) {
    idx <- which(sel)
    u   <- gamma_hat[idx] / (sX[idx] * eta)
    cc  <- lambda / eta
    gamma_rb[idx] <- gamma_hat[idx] - (sX[idx] / eta) * .zeta(u, cc)
    Sigma2        <- (sX[idx] / eta)^2 * .sigma2_tr(u, cc)
    v_rb[idx]     <- Vini[idx] - Sigma2
  }
  list(sel = sel, Tstat = Tstat, gamma_rb = gamma_rb, v_rb = v_rb, Vini = Vini)
}

## Recommended estimator: rerandomized corrected score (Ma et al. 2023), reported
## on the UNFILTERED selected set. Orientation is immaterial here, so the oriented
## products reduce to gamma_rb * Gamma_hat and gamma_rb^2 directly.
rivw <- function(gamma_hat, Gamma_hat, sX, sY, lambda, eta = 1, rr = NULL) {
  if (is.null(rr)) rr <- rerandomize(gamma_hat, sX, lambda, eta)
  sel <- rr$sel
  if (sum(sel) < 3L) return(list(beta = NA_real_, se = NA_real_, n = sum(sel)))
  w   <- 1 / sY[sel]^2
  grb <- rr$gamma_rb[sel]; vrb <- rr$v_rb[sel]; G <- Gamma_hat[sel]
  Np  <- sum(w * G * grb)
  Psi <- sum(w * (grb^2 - vrb))
  delta <- 0.05 * sum(w * grb^2)                     # asymptotically inactive floor
  Psi_d <- max(Psi, delta)
  b <- Np / Psi_d
  se <- se_rivw(w, grb, vrb, G, sY[sel], b, Psi_d)   # from se_bootstrap.R
  list(beta = b, se = se$corrected, se_naive = se$naive, se_Q = se$Q,
       phi = se$phi, n = sum(sel), sel = sel, rr = rr, Psi = Psi)
}

## Winner's-curse-free oracle: same selected set, but an independent estimation-
## sample exposure estimate (gamma_hat_est) makes the ratio unbiased by selection.
## Uses the debiased denominator (subtract sX^2) so the reference is also free of
## weak-instrument attenuation; this is the ideal target RIVW is meant to track.
three_sample_ivw <- function(gamma_hat_est, Gamma_hat, sX, sY, sel) {
  divw(gamma_hat_est[sel], Gamma_hat[sel], sX[sel], sY[sel], use_pkg = FALSE)
}

## ---------- MRCS: optional valid/invalid mixture on rerandomized statistics ----

## Fixed invalid-component dispersion (tuning constant; default 0 = pure shift).
## Returns the recommended estimate: MRCS beta if the guard activates and the
## residual-symmetry gate is passed, otherwise unfiltered RIVW.
mrcs <- function(gamma_hat, Gamma_hat, sX, sY, lambda, eta = 1,
                 kappa = 3, sigma_alpha2 = 0, cM = 3,
                 pi_min = 0.02, gate_level = 0.10, verbose = FALSE) {
  rr <- rerandomize(gamma_hat, sX, lambda, eta)
  sel <- rr$sel
  ## unfiltered RIVW (the fallback / reversion target)
  fit_rivw <- rivw(gamma_hat, Gamma_hat, sX, sY, lambda, eta, rr = rr)
  if (sum(sel) < 5L)
    return(c(fit_rivw, list(activated = FALSE, gated_out = NA, source = "rivw")))

  ## strength filter on the bias-reduced estimate; drop v_rb<=0 (nulls)
  grb_all <- rr$gamma_rb; vrb_all <- rr$v_rb
  keep <- sel & (vrb_all > 0)
  ghat_g <- rep(FALSE, length(sel))
  ghat_g[keep] <- abs(grb_all[keep]) / sqrt(vrb_all[keep]) > kappa
  filt <- keep & ghat_g
  n <- sum(filt)
  if (n < 5L)
    return(c(fit_rivw, list(activated = FALSE, gated_out = NA, source = "rivw")))

  ## orient on the filtered set
  grb <- grb_all[filt]; vrb <- vrb_all[filt]
  sY_f <- sY[filt]; w <- 1 / sY_f^2
  s  <- sign(grb)
  gt <- abs(grb)                 # oriented exposure (>0)
  Gt <- s * Gamma_hat[filt]      # oriented outcome
  M  <- cM * sd(Gt)
  delta <- 0.05 * sum(w * gt^2)
  Psi_hat <- sum(w * (gt^2 - vrb))
  Psi_d <- max(Psi_hat, delta)

  dens <- function(x, mean, var) dnorm(x, mean, sqrt(pmax(var, 1e-300)))
  loglik_single <- function(b) {
    sum(log(dens(Gt, b * gt, sY_f^2 + b^2 * vrb)))
  }
  ## single-component (RIVW submodel) fit on the filtered set for the guard
  b_rivw_f <- sum(w * Gt * gt) / Psi_d
  ll_rivw <- loglik_single(b_rivw_f)

  em_once <- function(b0, pi0, max_it = 300, tol = 1e-7) {
    b <- b0; pival <- pi0; mua <- 0.01 * sd(Gt); ll_old <- -Inf
    for (it in seq_len(max_it)) {
      f0 <- dens(Gt, b * gt,        sY_f^2 + b^2 * vrb)
      f1 <- dens(Gt, mua + b * gt,  sY_f^2 + sigma_alpha2 + b^2 * vrb)
      m  <- (1 - pival) * f0 + pival * f1
      m  <- pmax(m, 1e-300)
      tau <- pival * f1 / m
      ## M-step: mu_alpha before beta (prevents aliasing), clamp to [0, M]
      num_mu <- sum(w * tau * (Gt - b * gt)); den_mu <- sum(w * tau)
      mua <- min(max(ifelse(den_mu > 0, num_mu / den_mu, 0), 0), M)
      Np  <- sum(w * (Gt - tau * mua) * gt)
      b   <- Np / Psi_d
      pival <- mean(tau); pival <- min(max(pival, pi_min), 1 - pi_min)
      ll <- sum(log(m))
      if (is.finite(ll) && abs(ll - ll_old) < tol) break
      ll_old <- ll
    }
    f0 <- dens(Gt, b * gt,       sY_f^2 + b^2 * vrb)
    f1 <- dens(Gt, mua + b * gt, sY_f^2 + sigma_alpha2 + b^2 * vrb)
    m  <- pmax((1 - pival) * f0 + pival * f1, 1e-300)
    tau <- pival * f1 / m
    list(beta = b, mu_alpha = mua, pi = pival, tau = tau, loglik = sum(log(m)))
  }

  ## 12 starts: beta at 5 Wald-ratio quantiles + RIVW estimate, each x {0.25,0.5}
  wald <- Gt / gt
  b_starts <- unique(c(as.numeric(quantile(wald, c(.1, .25, .5, .75, .9),
                                           names = FALSE, na.rm = TRUE)),
                       fit_rivw$beta))
  if (isTRUE(.mrcs_cpp_ok)) {
    bs <- rep(b_starts, each = 2L)
    ps <- rep(c(0.25, 0.50), times = length(b_starts))
    best <- mrcs_em_cpp(gt, Gt, vrb, sY_f^2, w, Psi_d, sigma_alpha2, M,
                        0.01 * sd(Gt), bs, ps, pi_min, 300L, 1e-7)
  } else {
    fits <- list(); k <- 0
    for (b0 in b_starts) for (p0 in c(0.25, 0.50)) {
      k <- k + 1; fits[[k]] <- em_once(b0, p0)
    }
    lls <- vapply(fits, function(f) f$loglik, numeric(1))
    best <- fits[[which.max(lls)]]
  }

  ll_mix <- best$loglik
  Dl <- ll_mix - ll_rivw
  activated <- is.finite(Dl) && (Dl >= log(n))       # BIC guard (adds 2 params)

  ## residual-symmetry gate on the putative-invalid residuals
  r <- Gt - best$beta * gt
  inv <- best$tau > 0.5
  gate_out <- FALSE; qhat <- NA_real_
  if (activated && sum(inv) >= 3L) {
    Pp <- sum(r[inv] > 0); Pm <- sum(r[inv] < 0)
    qhat <- if ((Pp + Pm) > 0) Pp / (Pp + Pm) else 0.5
    binom_p <- binom.test(Pp, Pp + Pm, 0.5)$p.value
    skew_p  <- dagostino_skew_p(r[inv])              # from se_bootstrap.R
    ## declared OUTSIDE envelope if symmetry not rejected or qhat near 1/2
    gate_out <- (binom_p > gate_level) ||
      (!is.na(skew_p) && skew_p > gate_level) ||
      (qhat >= 0.35 && qhat <= 0.65)
  } else if (activated) {
    gate_out <- TRUE
  }

  use_mrcs <- activated && !gate_out
  if (use_mrcs) {
    b <- best$beta
    ## bootstrap SE for the full procedure is recommended; sandwich as a quick SE
    se <- se_rivw(w, gt, vrb, Gt, sY_f, b, Psi_d)$corrected
    out <- list(beta = b, se = se, n = n, activated = TRUE, gated_out = gate_out,
                qhat = qhat, mu_alpha = best$mu_alpha, pi = best$pi,
                tau = best$tau, filt = filt, source = "mrcs")
  } else {
    out <- c(fit_rivw, list(activated = activated, gated_out = gate_out,
                            qhat = qhat, source = "rivw"))
  }
  if (verbose) cat(sprintf("MRCS: n=%d activate=%s gate_out=%s Dl=%.1f logn=%.1f\n",
                           n, activated, gate_out, Dl, log(n)))
  out
}
