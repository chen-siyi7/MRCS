## =====================================================================
## mrcs_core.R
## Core functions for the MRCS simulation study.
## Implements: rerandomized selection, the Rao-Blackwell estimator and its
## variance (corrected truncated-normal formula, Appendix A of the paper),
## the weak-instrument filter, and the estimators IVW-naive, RIVW,
## MRCS (multi-start generalized EM + BIC guard), and a hook to the mixIE
## package (Lin, Deng & Pan 2021) for the mixture-method comparison.
## =====================================================================

## ---------------------------------------------------------------------
## Truncated-normal conditional variance.
## For W ~ N(mu, 1) conditioned on |W| > c. Vectorized in mu.
## This is equation (sigma2tr-correct) in Appendix A; the numerator
## (c+mu)phi(c-mu) + (c-mu)phi(-c-mu) keeps the result non-negative.
## ---------------------------------------------------------------------
sigma2_tr <- function(mu, c) {
  rho <- 1 - pnorm(c - mu) + pnorm(-c - mu)
  rho <- pmax(rho, 1e-12)
  zeta <- (dnorm(c - mu) - dnorm(-c - mu)) / rho
  num  <- (c + mu) * dnorm(c - mu) + (c - mu) * dnorm(-c - mu)
  s2   <- 1 - 2 * mu * zeta - zeta^2 + num / rho
  pmax(s2, 1e-10)
}

## Truncated mean shift zeta(mu, c)
zeta_fn <- function(mu, c) {
  rho <- pmax(1 - pnorm(c - mu) + pnorm(-c - mu), 1e-12)
  (dnorm(c - mu) - dnorm(-c - mu)) / rho
}

## ---------------------------------------------------------------------
## Rao-Blackwell step on a vector of selected ghat.
## Returns the bias-reduced estimate gRB, its plug-in variance vhatRB,
## V_ini, and the conditional variance Sigma2.
## ---------------------------------------------------------------------
rb_step <- function(ghat, sigmaX, eta, lambda) {
  u   <- ghat / (sigmaX * eta)
  cc  <- lambda / eta
  z   <- zeta_fn(u, cc)
  gRB <- ghat - (sigmaX / eta) * z
  Vini   <- sigmaX^2 * (1 + eta^2) / eta^2
  Sigma2 <- (sigmaX / eta)^2 * sigma2_tr(u, cc)
  vhatRB <- pmax(Vini - Sigma2, 1e-12)   # floor to keep strictly positive
  list(gRB = gRB, vhatRB = vhatRB, Vini = Vini, Sigma2 = Sigma2)
}

## ---------------------------------------------------------------------
## Generate one two-sample summary-statistic data set and apply
## rerandomized selection. Returns a data.frame of SELECTED instruments
## (pre-filter), with the RB quantities already attached.
##
## scenario fields used: pi_inv, mu_alpha, beta0, balanced (logical),
##                       overlap (correlation in [0,1)).
## design fields: p, frac_causal (pi_X), h2 (per-SNP heritability),
##                nX, nY, eta, lambda.
## ---------------------------------------------------------------------
generate_data <- function(scn, design) {
  p   <- design$p
  nX  <- design$nX; nY <- design$nY
  eta <- design$eta; lambda <- design$lambda
  sigmaX <- 1 / sqrt(nX)
  sigmaY <- 1 / sqrt(nY)

  ## true exposure effects: a fraction frac_causal are causal
  n_causal <- round(design$frac_causal * p)
  gamma <- numeric(p)
  causal_idx <- sample.int(p, n_causal)
  gamma[causal_idx] <- sqrt(design$h2) * sample(c(-1, 1), n_causal, replace = TRUE)

  ## invalid (pleiotropic) SNPs: a random pi_inv fraction of the CAUSAL set
  alpha <- numeric(p)
  k     <- integer(p)              # invalid indicator
  n_inv <- round(scn$pi_inv * n_causal)
  if (n_inv > 0) {
    inv_idx <- sample(causal_idx, n_inv)
    if (isTRUE(scn$balanced)) {
      alpha[inv_idx] <- scn$mu_alpha * sample(c(-1, 1), n_inv, replace = TRUE)
    } else {
      alpha[inv_idx] <- scn$mu_alpha * sign(gamma[inv_idx])   # directional
    }
    k[inv_idx] <- 1L
  }

  ## exposure GWAS noise and rerandomization noise
  eX <- rnorm(p, 0, sigmaX)
  ghat <- gamma + eX
  Z <- rnorm(p, 0, eta)
  Tstat <- ghat / sigmaX + Z
  sel <- which(abs(Tstat) > lambda)
  if (length(sel) < 5) return(NULL)

  ## outcome GWAS noise for the SELECTED set (with optional sample overlap)
  rho <- scn$overlap
  eY_sel <- if (rho > 0) {
    rho * (sigmaY / sigmaX) * eX[sel] + sqrt(1 - rho^2) * rnorm(length(sel), 0, sigmaY)
  } else {
    rnorm(length(sel), 0, sigmaY)
  }
  Gamma_sel <- scn$beta0 * gamma[sel] + alpha[sel]
  Ghat_sel  <- Gamma_sel + eY_sel

  rb <- rb_step(ghat[sel], sigmaX, eta, lambda)

  data.frame(
    ghat   = ghat[sel],
    Ghat   = Ghat_sel,
    sigmaX = sigmaX,
    sigmaY = sigmaY,
    gamma  = gamma[sel],
    k      = k[sel],
    gRB    = rb$gRB,
    vhatRB = rb$vhatRB
  )
}

## weak-instrument filter: |gRB| / sqrt(vhatRB) > kappa
apply_filter <- function(dat, kappa) {
  if (kappa <= 0) return(dat)
  dat[abs(dat$gRB) / sqrt(dat$vhatRB) > kappa, , drop = FALSE]
}

## =====================================================================
## Estimators
## =====================================================================

## IVW-naive: uses ghat (no RB, no variance correction). Sandwich SE.
est_ivw_naive <- function(dat) {
  w <- 1 / dat$sigmaY^2; g <- dat$ghat; G <- dat$Ghat
  D <- sum(w * g^2)
  beta <- sum(w * g * G) / D
  psi  <- w * (G - beta * g) * g
  se   <- sqrt(sum(psi^2)) / abs(D)
  list(beta = beta, se = se)
}

## RIVW: tau == 0 corrected score on RB estimates. Sandwich SE.
est_rivw <- function(dat, delta0 = 0.05) {
  w <- 1 / dat$sigmaY^2; g <- dat$gRB; G <- dat$Ghat; v <- dat$vhatRB
  Psi  <- sum(w * (g^2 - v))
  delta <- delta0 * max(Psi, .Machine$double.eps)
  Psi_d <- max(Psi, delta)
  beta <- sum(w * g * G) / Psi_d
  psi  <- w * ((G - beta * g) * g + beta * v)
  se   <- sqrt(sum(psi^2)) / abs(Psi_d)
  list(beta = beta, se = se, Psi = Psi, delta = delta)
}

## Heterogeneity-robust RIVW: the corrected-score IVW point estimate with a
## multiplicative Cochran-Q overdispersion correction to the SE. This is the
## recommended default. Under between-instrument causal-effect heterogeneity
## the fixed-effect SE is too small; phi = max(Q/df, 1) inflates it to restore
## nominal coverage. The correction only WIDENS intervals and makes no attempt
## to separate heterogeneity from pleiotropy (which is not identified from
## two-sample summary statistics), so it cannot induce the over-correction
## pathology of a location-shift mixture.
est_rivw_Q <- function(dat, delta0 = 0.05) {
  base <- est_rivw(dat, delta0); beta <- base$beta
  s  <- sign(dat$gRB); gt <- abs(dat$gRB); Gt <- s * dat$Ghat
  v  <- dat$vhatRB; sY <- dat$sigmaY
  r   <- Gt - beta * gt
  se_r <- sqrt(sY^2 + beta^2 * v)
  Q   <- sum((r / se_r)^2); df <- max(length(r) - 1, 1)
  phi <- max(Q / df, 1)                          # overdispersion factor, >= 1
  list(beta = beta, se = base$se * sqrt(phi),
       se_fixed = base$se, phi = phi, Q = Q, df = df)
}

## ---------------------------------------------------------------------
## MRCS: one EM run from a single start. mu updated before beta.
## sY: vector of outcome SEs; v: vhatRB; gt, Gt: oriented quantities; w.
## ---------------------------------------------------------------------
mrcs_em_once <- function(Gt, gt, v, w, sY, beta, pi, sigma_alpha2, M, delta,
                         maxit = 300, tol = 1e-7) {
  mu <- max(1e-4, 0.5 * stats::sd(Gt))
  for (it in 1:maxit) {
    s0 <- sqrt(sY^2 + beta^2 * v)
    s1 <- sqrt(sY^2 + sigma_alpha2 + beta^2 * v)
    f0 <- dnorm(Gt, beta * gt, s0)
    f1 <- dnorm(Gt, mu + beta * gt, s1)
    m  <- (1 - pi) * f0 + pi * f1
    tau <- pi * f1 / pmax(m, 1e-300)
    ## mu update (using current beta), then beta update (using new mu)
    den_mu <- sum(w * tau)
    mu_new <- if (den_mu > 0) sum(w * tau * (Gt - beta * gt)) / den_mu else 0
    mu_new <- min(max(mu_new, 0), M)
    Np  <- sum(w * (Gt - tau * mu_new) * gt)
    Psi <- sum(w * (gt^2 - v))
    beta_new <- Np / max(Psi, delta)
    pi_new <- mean(tau)
    d <- abs(beta_new - beta) + abs(mu_new - mu) + abs(pi_new - pi)
    beta <- beta_new; mu <- mu_new; pi <- min(max(pi_new, 1e-6), 1 - 1e-6)
    if (d < tol) break
  }
  s0 <- sqrt(sY^2 + beta^2 * v); s1 <- sqrt(sY^2 + sigma_alpha2 + beta^2 * v)
  m  <- (1 - pi) * dnorm(Gt, beta * gt, s0) + pi * dnorm(Gt, mu + beta * gt, s1)
  loglik <- sum(log(pmax(m, 1e-300)))
  list(beta = beta, mu = mu, pi = pi, loglik = loglik, iter = it)
}

## Stacked-sandwich SE for MRCS (M-estimator sandwich, includes the
## responsibility-feedback Jacobian). Self-contained: finite-difference
## Jacobian in base R, no external package dependency.
mrcs_sandwich_se <- function(Gt, gt, v, w, sY, theta, sigma_alpha2, delta) {
  psi_mat <- function(th) {
    beta <- th[1]; mu <- th[2]; pi <- th[3]
    s0 <- sqrt(sY^2 + beta^2 * v); s1 <- sqrt(sY^2 + sigma_alpha2 + beta^2 * v)
    f0 <- dnorm(Gt, beta * gt, s0); f1 <- dnorm(Gt, mu + beta * gt, s1)
    m  <- (1 - pi) * f0 + pi * f1; tau <- pi * f1 / pmax(m, 1e-300)
    cbind(w * ((Gt - tau * mu - beta * gt) * gt + beta * v),
          w * tau * (Gt - beta * gt - mu),
          tau - pi)
  }
  Sfun <- function(th) colSums(psi_mat(th))
  d <- length(theta); A <- matrix(0, d, d); h <- pmax(1e-5, 1e-4 * abs(theta))
  for (j in seq_len(d)) {
    tp <- theta; tm <- theta; tp[j] <- tp[j] + h[j]; tm[j] <- tm[j] - h[j]
    A[, j] <- (Sfun(tp) - Sfun(tm)) / (2 * h[j])
  }
  B  <- crossprod(psi_mat(theta))
  Ai <- tryCatch(solve(A), error = function(e) NULL)
  if (is.null(Ai)) return(NA_real_)
  V <- Ai %*% B %*% t(Ai); s <- V[1, 1]
  if (is.finite(s) && s > 0) sqrt(s) else NA_real_
}

## MRCS full estimator: orientation, 12-start EM, working-loglik selection,
## BIC guard, diagnostics. dat should already be filtered (apply_filter).
est_mrcs <- function(dat, sigma_alpha2 = 0, cM = 3, delta0 = 0.05) {
  n <- nrow(dat)
  if (n < 5) return(list(beta = NA_real_, se = NA_real_, activated = NA,
                         mu_alpha = NA, pi = NA, n_debiased = NA,
                         n_trivial = NA, stable = NA))
  s  <- sign(dat$gRB); gt <- abs(dat$gRB); Gt <- s * dat$Ghat
  v  <- dat$vhatRB; w <- 1 / dat$sigmaY^2; sY <- dat$sigmaY

  rivw <- est_rivw(dat, delta0)
  Psi_rivw <- sum(w * (gt^2 - v))
  delta <- delta0 * max(Psi_rivw, .Machine$double.eps)
  M <- cM * stats::sd(Gt)

  wald <- Gt / gt
  beta_starts <- c(as.numeric(quantile(wald, c(.1, .25, .5, .75, .9))), rivw$beta)
  pi_starts   <- c(0.25, 0.50)

  roots <- list(); best <- NULL
  for (b0 in beta_starts) for (p0 in pi_starts) {
    fit <- mrcs_em_once(Gt, gt, v, w, sY, b0, p0, sigma_alpha2, M, delta)
    roots[[length(roots) + 1L]] <- fit
    if (is.null(best) || fit$loglik > best$loglik) best <- fit
  }

  ## BIC guard: activate if mixture beats single-component RIVW by >= log n
  ll_rivw <- sum(log(pmax(dnorm(Gt, rivw$beta * gt,
                                sqrt(sY^2 + rivw$beta^2 * v)), 1e-300)))
  activated <- (best$loglik - ll_rivw) >= log(n)

  if (activated) {
    beta <- best$beta; mu <- best$mu; pi <- best$pi
    se <- mrcs_sandwich_se(Gt, gt, v, w, sY, c(beta, mu, pi), sigma_alpha2, delta)
  } else {
    beta <- rivw$beta; mu <- 0; pi <- 0; se <- rivw$se
  }

  ## multi-start diagnostics
  betas <- vapply(roots, `[[`, numeric(1), "beta")
  mus   <- vapply(roots, `[[`, numeric(1), "mu")
  is_trivial <- (mus < 1e-3) | (abs(betas - rivw$beta) < 0.01)
  n_trivial  <- sum(is_trivial)
  n_debiased <- length(roots) - n_trivial
  stable     <- mean(abs(betas - best$beta) < 0.02)

  list(beta = beta, se = se, activated = activated, mu_alpha = mu, pi = pi,
       n_debiased = n_debiased, n_trivial = n_trivial, stable = stable,
       gt = gt, Gt = Gt, beta_hat = beta)
}


## =====================================================================
## mixIE (Lin, Deng & Pan 2021, PLoS Genet) -- the closest mixture precursor.
## A two-component mixture of an IVW (valid) and an Egger (invalid) regression.
## This is a REAL R package: github.com/ZhaotongL/mixIE
##   install: remotes::install_github("ZhaotongL/mixIE")
##
## We call the official package directly (no reimplementation needed). mixIE
## uses RAW summary statistics (no winner's-curse / weak-instrument correction),
## so the expected story is: mixIE is biased toward the null in the
## many-weak-instrument / post-selection regime where MRCS's RB corrections bite.
##
## Signature (from the package README):
##   mixIE_MA(b_exp, b_out, se_exp, se_out, n, flip=1)
##     -> list(theta_BIC_MA=, se_BIC_MA=, pval_BIC_MA=, tau_BIC_MA=, ...)
## `n` is the OUTCOME GWAS sample size; flip=1 reorients exposure effects > 0.
## =====================================================================
est_mixie <- function(dat, n_out = NULL) {
  if (!requireNamespace("mixIE", quietly = TRUE))
    stop("mixIE not installed. Run: remotes::install_github('ZhaotongL/mixIE')")
  ## mixIE consumes RAW (pre-RB) summary statistics. Use the selected set's
  ## ghat/Ghat with their SEs; this is the apples-to-apples input mixIE expects.
  b_exp  <- dat$ghat;  se_exp <- dat$sigmaX
  b_out  <- dat$Ghat;  se_out <- dat$sigmaY
  if (is.null(n_out)) n_out <- round(1 / median(dat$sigmaY)^2)  # nY = 1/sigmaY^2
  fit <- tryCatch(
    mixIE::mixIE_MA(b_exp = b_exp, b_out = b_out,
                    se_exp = se_exp, se_out = se_out, n = n_out, flip = 1),
    error = function(e) NULL)
  if (is.null(fit)) return(list(beta = NA_real_, se = NA_real_))
  list(beta = as.numeric(fit$theta_BIC_MA),
       se   = as.numeric(fit$se_BIC_MA))
}

## ---------------------------------------------------------------------
## Balanced-pleiotropy diagnostic gate (Section 5.4 of the paper).
## Returns the test outputs and the in/out-of-envelope decision.
## ---------------------------------------------------------------------
gate_diagnostic <- function(dat, beta_hat, mu_alpha, pi_hat,
                            level = 0.10, band = c(0.35, 0.65),
                            sigma_alpha2 = 0) {
  s  <- sign(dat$gRB); gt <- abs(dat$gRB); Gt <- s * dat$Ghat
  v  <- dat$vhatRB; sY <- dat$sigmaY
  s0 <- sqrt(sY^2 + beta_hat^2 * v); s1 <- sqrt(sY^2 + sigma_alpha2 + beta_hat^2 * v)
  f0 <- dnorm(Gt, beta_hat * gt, s0); f1 <- dnorm(Gt, mu_alpha + beta_hat * gt, s1)
  tau <- pi_hat * f1 / pmax((1 - pi_hat) * f0 + pi_hat * f1, 1e-300)
  inv <- which(tau > 0.5)
  if (length(inv) < 5)
    return(list(q = NA, p_binom = NA, p_skew = NA, outside = TRUE))
  r <- (Gt - beta_hat * gt)[inv]
  Pp <- sum(r > 0); Pm <- sum(r < 0); q <- Pp / (Pp + Pm)
  p_binom <- binom.test(Pp, Pp + Pm, 0.5)$p.value
  ## simple skewness z-test (SE of skewness ~ sqrt(6/n))
  m3 <- mean((r - mean(r))^3); sdr <- sd(r)
  skew <- if (sdr > 0) m3 / sdr^3 else 0
  z_skew <- skew / sqrt(6 / length(r))
  p_skew <- 2 * pnorm(-abs(z_skew))
  outside <- (p_binom > level) | (p_skew > level) | (q >= band[1] & q <= band[2])
  list(q = q, p_binom = p_binom, p_skew = p_skew, outside = outside)
}

## ---------------------------------------------------------------------
## est_mrcs_v2: filter-for-guard-only design (redesign #3).
## Takes the UNFILTERED selected set. The filter (kappa) defines the set on
## which the mixture/guard run; but if the guard REVERTS, beta is the RIVW
## estimate on the UNFILTERED set (no filter variance/bias cost). When the
## guard ACTIVATES, the mixture runs on the filtered set as before.
## This removes the filter's denominator inflation from all reverted runs
## (S0, P8, and the null half of every scenario) while leaving the active-
## mixture pleiotropy path unchanged.
## ---------------------------------------------------------------------
est_mrcs_v2 <- function(dat_unf, kappa = 3, sigma_alpha2 = 0, cM = 3, delta0 = 0.05) {
  n_unf <- nrow(dat_unf)
  if (n_unf < 5) return(list(beta = NA_real_, se = NA_real_, activated = NA,
                             mu_alpha = NA, pi = NA, n_debiased = NA,
                             n_trivial = NA, stable = NA))
  dat <- apply_filter(dat_unf, kappa)          # filtered set for guard/mixture
  n <- nrow(dat)

  ## RIVW on the UNFILTERED set (this is the reversion target)
  rivw_unf <- est_rivw(dat_unf, delta0)

  if (n < 5) {
    ## too few after filter: revert to unfiltered RIVW
    return(list(beta = rivw_unf$beta, se = rivw_unf$se, activated = FALSE,
                mu_alpha = 0, pi = 0, n_debiased = 0, n_trivial = NA, stable = NA))
  }

  s  <- sign(dat$gRB); gt <- abs(dat$gRB); Gt <- s * dat$Ghat
  v  <- dat$vhatRB; w <- 1 / dat$sigmaY^2; sY <- dat$sigmaY

  rivw_f <- est_rivw(dat, delta0)              # RIVW on filtered set (guard baseline)
  Psi_rivw <- sum(w * (gt^2 - v))
  delta <- delta0 * max(Psi_rivw, .Machine$double.eps)
  M <- cM * stats::sd(Gt)

  wald <- Gt / gt
  beta_starts <- c(as.numeric(quantile(wald, c(.1, .25, .5, .75, .9))), rivw_f$beta)
  pi_starts   <- c(0.25, 0.50)
  roots <- list(); best <- NULL
  for (b0 in beta_starts) for (p0 in pi_starts) {
    fit <- mrcs_em_once(Gt, gt, v, w, sY, b0, p0, sigma_alpha2, M, delta)
    roots[[length(roots) + 1L]] <- fit
    if (is.null(best) || fit$loglik > best$loglik) best <- fit
  }
  ## BIC guard on the FILTERED set (mixture vs single-component, same set)
  ll_rivw_f <- sum(log(pmax(dnorm(Gt, rivw_f$beta * gt,
                                  sqrt(sY^2 + rivw_f$beta^2 * v)), 1e-300)))
  activated <- (best$loglik - ll_rivw_f) >= log(n)

  if (activated) {
    beta <- best$beta; mu <- best$mu; pi <- best$pi
    se <- mrcs_sandwich_se(Gt, gt, v, w, sY, c(beta, mu, pi), sigma_alpha2, delta)
  } else {
    ## REVERT: use UNFILTERED RIVW (the key change vs v1)
    beta <- rivw_unf$beta; mu <- 0; pi <- 0; se <- rivw_unf$se
  }

  betas <- vapply(roots, `[[`, numeric(1), "beta")
  mus   <- vapply(roots, `[[`, numeric(1), "mu")
  is_trivial <- (mus < 1e-3) | (abs(betas - rivw_f$beta) < 0.01)
  n_trivial  <- sum(is_trivial); n_debiased <- length(roots) - n_trivial
  stable <- mean(abs(betas - best$beta) < 0.02)

  list(beta = beta, se = se, activated = activated, mu_alpha = mu, pi = pi,
       n_debiased = n_debiased, n_trivial = n_trivial, stable = stable)
}
