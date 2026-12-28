source("analysis/projection.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(972345L)

check_law <- function(gamma, Gamma, sx, sy, rho, b, lambda, eta) {
  w <- sy^-2
  cc <- rho * sy / sx
  mu <- w * (Gamma * gamma - b * gamma^2)
  prob <- sum(pnorm((c(-1, 1) * gamma / sx - lambda) / sqrt(1 + eta^2)))
  integrand <- function(t, name) {
    x <- gamma + sx * t
    sel <- pnorm((-lambda - x / sx) / eta) + pnorm((x / sx - lambda) / eta)
    h <- exposure_moments(x, sx, lambda, eta)
    at <- function(e) {
      y <- Gamma + sy * (rho * t + sqrt(1 - rho^2) * e)
      R <- y - cc * x
      U <- w * (R * h$h1 - (b - cc) * h$h2)
      M <- w^2 *
        ((R^2 - sy^2 * (1 - rho^2)) *
          h$h2 -
          2 * (b - cc) * R * h$h3 +
          (b - cc)^2 * h$h4)
      switch(name, mean = U, variance = (U - mu)^2, K = U^2 - M)
    }
    dnorm(t) * sel / prob * (at(-1) + at(1)) / 2
  }
  val <- vapply(
    c("mean", "variance", "K"),
    function(name) {
      integrate(
        integrand,
        -14,
        14,
        name = name,
        rel.tol = 1e-10,
        subdivisions = 300L
      )$value
    },
    numeric(1)
  )
  stopifnot(
    abs(val["mean"] - mu) < 1e-8 * (1 + abs(mu)),
    abs(val["variance"] - val["K"]) < 1e-8 * (1 + abs(val["variance"]))
  )
  val
}

grid <- expand.grid(
  gamma = c(0, -1.5, 5),
  rho = c(-.7, 0, .5),
  sy = c(.2, 1.5),
  eta = c(.8, 1.3)
)
for (i in seq_len(nrow(grid))) {
  with(grid[i, ], check_law(gamma, .75, 1.2, sy, rho, -.25, 4.42, eta))
}
cat(nrow(grid), "conditional moment identities verified by quadrature\n")

covers <- function(C, t) any(C[, 1L] <= t & C[, 2L] >= t)
same <- function(a, b) {
  isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = 1e-8))
}
n_leaders <- 0L
for (i in 1:1000) {
  n <- sample(5:90, 1)
  sx <- exp(rnorm(n))
  sy <- exp(rnorm(n))
  x <- sx * rnorm(n, sd = sample(c(.5, 3, 6), 1))
  y <- sy * rnorm(n)
  noise <- rnorm(n)
  lambda <- sample(c(0, 2, 4.42), 1)
  rho <- runif(1, -.85, .85)
  se <- runif(1, 0, .1)
  f <- fit_projection(
    x,
    y,
    sx,
    sy,
    lambda,
    noise = noise,
    rho = rho,
    rho_se = se
  )
  I <- f$selected
  if (!length(I)) {
    next
  }
  w <- sy[I]^-2
  h <- exposure_moments(x[I], sx[I], lambda, 1)
  B <- w * h$h2
  d <- w * sy[I] / sx[I] * (h$h2 - x[I] * h$h1)
  A <- w * y[I] * h$h1 + rho * d
  stopifnot(
    same(f$sensitivity_rho, sum(d)),
    same(f$variance_rho, (se * sum(d))^2),
    same(f$beta, sum(A) / max(sum(B), .05 * sum(w * h$h1^2)))
  )

  cc <- rho * sy[I] / sx[I]
  ry <- y[I] + cc * (h$h1 - x[I])
  covhat <- cc * (h$h1^2 - h$h2)
  prod <- w * (ry * h$h1 - covhat)
  root <- sum(prod) / sum(B)
  sd_b <- sqrt(sum((prod - root * B)^2)) / abs(sum(B))
  stopifnot(same(prod, A), same(f$brivw, root + c(-1, 1) * qnorm(.975) * sd_b))
  for (t in rnorm(10)) {
    U <- A - t * B
    accept <- sum(U)^2 <= qnorm(.975)^2 * (sum(U^2) + (se * sum(d))^2)
    stopifnot(accept == covers(f$score, t))
  }
  stopifnot(
    if (f$moment_ok) {
      all(f$rms[1, ] * c(-1, 1) >= f$moment[1, ] * c(-1, 1))
    } else {
      identical(f$rms_guarded, f$score)
    }
  )
  if (!f$rms_ok) {
    stopifnot(identical(f$rms, f$score))
  } else {
    stopifnot(
      same(mean(f$rms), f$beta),
      same(
        diff(as.numeric(f$rms)),
        2 * qnorm(.975) * sqrt(f$v_rms + f$variance_rho) / f$den
      )
    )
  }

  e <- w * h$h1^2
  k <- which.max(e)
  eligible <- length(I) >= 3 &&
    sum(B) > .05 * sum(e) &&
    e[k] > sum(e) / 2 &&
    abs(h$h1[k]) > qnorm(.975) * sqrt(2) * sx[I[k]]
  stopifnot(identical(f$leading_used, eligible))
  if (!eligible) {
    stopifnot(identical(f$hybrid, f$rms), is.na(f$leader))
  }
  if (eligible) {
    n_leaders <- n_leaders + 1
    j <- I[k]
    stopifnot(j == f$leader)
    X <- x[j]
    Y <- y[j]

    P <- function(u, v) w[k] * (u * v - f$beta * u^2)
    dx <- sx[j] / 10
    dy <- sy[j] / 10
    grad <- c(
      (P(X + dx, Y) - P(X - dx, Y)) / (2 * dx),
      (P(X, Y + dy) - P(X, Y - dy)) / (2 * dy)
    )
    sigma <- diag(c(sx[j], sy[j]))
    mat <- sigma %*% matrix(c(1, rho, rho, 1), 2) %*% sigma
    leading <- drop(crossprod(grad, mat %*% grad))
    R <- y[I] - cc * x[I]
    b <- f$beta - cc
    K <- ((A - f$beta * B)^2 -
      w^2 *
        ((R^2 - sy[I]^2 * (1 - rho^2)) * h$h2 - 2 * b * R * h$h3 + b^2 * h$h4))[
      -k
    ]
    seH <- sqrt(leading + sqrt(sum(K)^2 + sum(K^2)) + (se * sum(d))^2) / sum(B)
    stopifnot(same(f$hybrid, f$beta + c(-1, 1) * qnorm(.975) * seH))
  }
  scale <- 10^runif(1, -4, 4)
  g <- fit_projection(
    x * scale,
    y,
    sx * scale,
    sy,
    lambda,
    noise = noise,
    rho = rho,
    rho_se = se
  )
  stopifnot(
    same(g$score * scale, f$score),
    same(g$rms * scale, f$rms),
    same(g$hybrid * scale, f$hybrid)
  )
  h1 <- fit_projection(x, y, sx, sy, lambda, noise = noise, rho = rho)
  h2 <- fit_projection(x, y, sx, sy, lambda, noise = noise, rho = rep(rho, n))
  stopifnot(
    same(h1$moment, h2$moment),
    same(h1$rms, h2$rms),
    same(h1$hybrid, h2$hybrid)
  )
}
stopifnot(n_leaders > 0L)
cat(n_leaders, "leading-variant gradients and intervals verified\n")
cat("1000 random designs checked for score inversion, nesting and rescaling\n")

for (i in seq_len(500L)) {
  m <- sample(5:80, 1)
  sx <- exp(rnorm(m, sd = .5))
  sy <- exp(rnorm(m, sd = .5))
  x <- sx * rnorm(m, sample(c(0, 4, 10, 30), 1))
  y <- sy * rnorm(m) + x * .5
  eta <- runif(1, .3, 2)
  z <- rnorm(m, sd = eta)
  aux <- rnorm(m)
  rr <- sort(runif(2, -1, 1))
  hull <- finite_overlap_set(x, y, sx, sy, z, rr, .01, eta, auxiliary = aux)
  for (r in seq(rr[1], rr[2], length.out = 7)) {
    s <- finite_overlap_set(
      x,
      y,
      sx,
      sy,
      z,
      r,
      eta = eta,
      level = .96,
      auxiliary = aux
    )
    stopifnot(hull[1] <= s[1] + 1e-8, hull[2] >= s[2] - 1e-8)
  }
}
cat("500 common-correlation hulls checked at seven points each\n")
