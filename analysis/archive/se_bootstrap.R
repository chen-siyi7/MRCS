se_rivw <- function(w, grb, vrb, Gamma, sY, beta, Psi_d) {
  Vn <- sum(w^2 * grb^2 * (sY^2 + beta^2 * vrb))
  se_naive <- sqrt(max(Vn, 0)) / Psi_d

  psi <- w * (Gamma * grb - beta * (grb^2 - vrb))
  Vc <- sum(psi^2)
  se_corr <- sqrt(max(Vc, 0)) / Psi_d

  r <- Gamma - beta * grb
  s2 <- sY^2 + beta^2 * vrb
  n <- length(grb)
  Q <- sum(r^2 / s2)
  phi <- max(Q / (n - 1), 1)

  h <- r^2 - sY^2 - beta^2 * vrb
  Delta_het <- max(sum(w^2 * vrb * h), 0)
  se_full <- sqrt(max(Vn, 0) + Delta_het) / Psi_d
  list(
    naive = se_naive,
    corrected = se_corr,
    Q = sqrt(phi) * se_corr,
    phi = phi,
    full = se_full
  )
}

boot_rivw <- function(
  gamma_hat,
  Gamma_hat,
  sX,
  sY,
  estimator,
  B = 200,
  level = 0.95,
  seed = NULL
) {
  if (!is.null(seed)) {
    set.seed(seed)
  }
  p <- length(gamma_hat)
  theta_hat <- tryCatch(
    estimator(gamma_hat, Gamma_hat, sX, sY)$beta,
    error = function(e) NA_real_
  )
  bs <- numeric(B)
  for (b in seq_len(B)) {
    gh <- rnorm(p, gamma_hat, sX)
    Gh <- rnorm(p, Gamma_hat, sY)
    fit <- try(estimator(gh, Gh, sX, sY), silent = TRUE)
    bs[b] <- if (inherits(fit, "try-error") || is.null(fit$beta)) {
      NA_real_
    } else {
      fit$beta
    }
  }
  bs <- bs[is.finite(bs)]
  a <- (1 - level) / 2
  se <- sd(bs)
  z <- qnorm(1 - a)
  qp <- as.numeric(quantile(bs, c(a, 1 - a), names = FALSE))
  ci_norm <- theta_hat + c(-1, 1) * z * se
  ci_basic <- c(2 * theta_hat - qp[2], 2 * theta_hat - qp[1])
  list(
    se = se,
    ci = ci_norm,
    ci_basic = ci_basic,
    ci_perc = qp,
    theta_hat = theta_hat,
    nboot = length(bs)
  )
}

dagostino_skew_p <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 8L) {
    return(NA_real_)
  }
  m2 <- mean((x - mean(x))^2)
  m3 <- mean((x - mean(x))^3)
  if (m2 <= 0) {
    return(NA_real_)
  }
  b1 <- m3 / m2^1.5
  Y <- b1 * sqrt((n + 1) * (n + 3) / (6 * (n - 2)))
  beta2 <- 3 *
    (n^2 + 27 * n - 70) *
    (n + 1) *
    (n + 3) /
    ((n - 2) * (n + 5) * (n + 7) * (n + 9))
  W2 <- -1 + sqrt(2 * (beta2 - 1))
  if (W2 <= 1) {
    return(NA_real_)
  }
  delta <- 1 / sqrt(log(sqrt(W2)))
  alpha <- sqrt(2 / (W2 - 1))
  Z <- delta * asinh((Y / alpha))
  2 * pnorm(-abs(Z))
}
