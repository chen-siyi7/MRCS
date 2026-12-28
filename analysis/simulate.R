beta_star_of <- function(gamma, beta_j, w, idx = NULL) {
  if (is.null(idx)) {
    idx <- which(gamma != 0)
  }
  g2w <- w[idx] * gamma[idx]^2
  denom <- sum(g2w)
  if (denom <= 0) {
    return(NA_real_)
  }
  sum(g2w * beta_j[idx]) / denom
}

make_architecture <- function(
  p = 5e4,
  pi_x = 0.01,
  h2_per = 2e-4,
  nX = 1e5,
  nY = 1e5,
  beta0 = 0.3,
  het_s = 0,
  strength_s = 0,
  bg_cor = 0,
  pi_inv = 0,
  mu_alpha = 0,
  balanced = FALSE,
  corr_pleio = FALSE,
  seed = NULL
) {
  if (!is.null(seed)) {
    set.seed(seed)
  }
  p <- as.integer(p)
  m <- max(1L, round(p * pi_x))
  causal <- sample.int(p, m)

  bg_cor <- max(-1, min(1, bg_cor))
  Zg <- rnorm(m)
  Zb <- bg_cor * Zg + sqrt(1 - bg_cor^2) * rnorm(m)

  base <- sqrt(h2_per)
  mag <- base * exp(strength_s * Zg - strength_s^2 / 2)
  gamma <- numeric(p)
  gamma[causal] <- sample(c(-1, 1), m, replace = TRUE) * mag

  beta_j <- numeric(p)
  beta_j[causal] <- beta0 * exp(het_s * Zb - het_s^2 / 2)

  alpha <- numeric(p)
  if (mu_alpha > 0 && pi_inv > 0) {
    ninv <- max(1L, round(m * pi_inv))
    inv <- if (corr_pleio) {
      causal[order(abs(gamma[causal]), decreasing = TRUE)][seq_len(ninv)]
    } else {
      sample(causal, ninv)
    }
    alpha[inv] <- if (balanced) {
      sample(c(-1, 1), ninv, replace = TRUE) * mu_alpha
    } else {
      sign(gamma[inv]) * mu_alpha
    }
  }

  Gamma <- beta_j * gamma + alpha
  sX <- rep(1 / sqrt(nX), p)
  sY <- rep(1 / sqrt(nY), p)
  w <- 1 / sY^2
  list(
    gamma = gamma,
    Gamma = Gamma,
    alpha = alpha,
    beta_j = beta_j,
    beta0 = beta0,
    beta_star = beta_star_of(gamma, beta_j, w, causal),
    sX = sX,
    sY = sY,
    w = w,
    causal = causal,
    p = p
  )
}

draw_sample <- function(arch, overlap = 0, three_sample = FALSE, seed = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }
  p <- arch$p
  sX <- arch$sX
  sY <- arch$sY
  if (overlap > 0) {
    zc <- rnorm(p)
    gamma_hat <- arch$gamma + sX * zc
    Gamma_hat <- arch$Gamma +
      sY * (overlap * zc + sqrt(1 - overlap^2) * rnorm(p))
  } else {
    gamma_hat <- arch$gamma + rnorm(p, 0, sX)
    Gamma_hat <- arch$Gamma + rnorm(p, 0, sY)
  }
  out <- c(arch, list(gamma_hat = gamma_hat, Gamma_hat = Gamma_hat))
  if (three_sample) {
    out$gamma_hat_sel <- arch$gamma + rnorm(p, 0, sX)
    out$gamma_hat_est <- arch$gamma + rnorm(p, 0, sX)
  }
  out
}

simulate_gwas <- function(..., overlap = 0, three_sample = FALSE, seed = NULL) {
  arch <- make_architecture(..., seed = seed)
  draw_sample(arch, overlap = overlap, three_sample = three_sample, seed = NULL)
}
