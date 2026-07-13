## simulate.R
## Data-generating process for the sparse GWAS-scale design of the manuscript.
##   p        candidate SNPs (default 50,000)
##   pi_x     causal fraction (0.01 -> 500 causal)
##   h2_per   per-SNP heritability of causal SNPs (2e-4 -> mean F approx 20)
##   nX, nY   exposure/outcome sample sizes (sX=sY=1/sqrt(n))
##   beta0    causal effect
##   pi_inv   fraction of causal SNPs made invalid
##   mu_alpha oriented pleiotropic shift magnitude (SNR = mu_alpha/sY)
##   balanced TRUE for sign-independent (balanced) pleiotropy
##   het_s    dispersion of the per-instrument log causal effect (0 = homogeneous)
##   overlap  sample-overlap correlation between exposure and outcome errors
##   three_sample  also draw an independent estimation-sample exposure estimate
##
## No table values are hardcoded anywhere; everything below is generated.

simulate_gwas <- function(p = 5e4, pi_x = 0.01, h2_per = 2e-4,
                          nX = 1e5, nY = 1e5, beta0 = 0.3,
                          pi_inv = 0, mu_alpha = 0, balanced = FALSE,
                          het_s = 0, overlap = 0, three_sample = FALSE,
                          seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  p <- as.integer(p)
  m <- max(1L, round(p * pi_x))
  causal <- sample.int(p, m)
  gamma <- numeric(p)
  base  <- sqrt(h2_per)                     # homogeneous exposure-effect magnitude
  gamma[causal] <- sample(c(-1, 1), m, replace = TRUE) * base

  ## Heterogeneous per-instrument CAUSAL effect (mean-preserving lognormal so the
  ## estimand stays beta0). het_s = 0 -> beta_j = beta0 for all (homogeneous).
  beta_j <- beta0 * exp(rnorm(m, -het_s^2 / 2, het_s))

  alpha <- numeric(p)
  if (mu_alpha > 0 && pi_inv > 0) {
    ninv <- max(1L, round(m * pi_inv))
    inv  <- sample(causal, ninv)
    alpha[inv] <- if (balanced)
      sample(c(-1, 1), ninv, replace = TRUE) * mu_alpha
    else sign(gamma[inv]) * mu_alpha
  }
  Gamma <- numeric(p)
  Gamma[causal] <- beta_j * gamma[causal]   # per-instrument valid effect
  Gamma <- Gamma + alpha                    # plus pleiotropy where present

  sX <- rep(1 / sqrt(nX), p)
  sY <- rep(1 / sqrt(nY), p)

  if (overlap > 0) {
    zc <- rnorm(p)
    eX <- zc
    eY <- overlap * zc + sqrt(1 - overlap^2) * rnorm(p)
    gamma_hat <- gamma + sX * eX
    Gamma_hat <- Gamma + sY * eY
  } else {
    gamma_hat <- gamma + rnorm(p, 0, sX)
    Gamma_hat <- Gamma + rnorm(p, 0, sY)
  }

  out <- list(gamma = gamma, Gamma = Gamma, alpha = alpha, beta0 = beta0,
              gamma_hat = gamma_hat, Gamma_hat = Gamma_hat,
              sX = sX, sY = sY, causal = causal)
  if (three_sample) {
    out$gamma_hat_sel <- gamma + rnorm(p, 0, sX)   # independent selection sample
    out$gamma_hat_est <- gamma + rnorm(p, 0, sX)   # independent estimation sample
  }
  out
}
