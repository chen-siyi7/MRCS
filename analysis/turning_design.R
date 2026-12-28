turning_cases <- data.frame(
  share = c(
    .90,
    .90,
    .90,
    .90,
    .995,
    .995,
    .995,
    .995,
    .99,
    .99,
    .995,
    .995,
    .995,
    .995
  ),
  strength = c(rep(3, 8), 1, 1, 3, 3, 5, 5),
  ratio = c(1, .9, 1.1, NA, 1, .9, 1.1, NA, 1, NA, NA, 1, NA, 1),
  noisy = c(rep(FALSE, 10), rep(TRUE, 4)),
  rho = .5
)
turning_design <- function(seed, spec) {
  d <- design(seed, spec$share, spec$strength)
  k <- d$k
  u <- d$gamma[k] / d$sx[k]
  L <- (d$sx[k] / d$sy[k])^2
  rest <- sum((d$gamma[-k] / d$sy[-k])^2)
  D <- rest / L
  if (spec$noisy) {
    nu <- which(d$gamma == 0 & d$Gamma == 0)[1:16]
    stopifnot(!anyNA(nu))
    d$sy[nu] <- d$sx[nu] / sqrt(rest / 8)
  }
  A <- sum(d$gamma[-k] * d$Gamma[-k] / d$sy[-k]^2) / L
  c0 <- spec$rho / sqrt(L)
  if (is.finite(spec$ratio)) {
    r <- spec$ratio
    beta <- c0 + (1 + r) * (A - c0 * D) / (D - r * u^2)
    d$Gamma[k] <- beta * d$gamma[k]
  }
  d$theta <- sum(d$gamma * d$Gamma / d$sy^2) / sum((d$gamma / d$sy)^2)
  R <- (d$Gamma[k] - c0 * d$gamma[k]) / d$sx[k]
  d$gap <- abs(R / (d$theta - c0) - 2 * u)
  d$D <- D
  d$beta_k <- d$Gamma[k] / d$gamma[k]
  stopifnot(
    abs(u^2 / (D + u^2) - spec$share) < 1e-10,
    abs(d$theta - (A + R * u + c0 * u^2) / (D + u^2)) < 1e-10
  )
  if (is.finite(spec$ratio)) {
    stopifnot(abs(d$gap - abs(u * (spec$ratio - 1))) < 1e-8)
  }
  d
}
