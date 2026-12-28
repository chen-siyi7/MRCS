source("analysis/check_dominance.R")
source("analysis/weak_profile.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(12803001L)
a <- .05
qfun <- profile_quantiles(a, 4.42, 1)

cases <- expand.grid(
  t = c(-7, -3, -.25, 0, .25, 3, 7),
  x = c(-6, -3, -1, 0, 1, 3, 6)
)
errors <- apply(cases, 1, function(v) {
  t <- v[1]
  x <- v[2]
  den <- pnorm((-4.42 - t) / sqrt(2)) + pnorm((t - 4.42) / sqrt(2))
  exact <- integrate(
    function(z) dnorm(z - t) * (pnorm(-4.42 - z) + pnorm(z - 4.42)),
    -Inf,
    x,
    rel.tol = 1e-11,
    abs.tol = 1e-14
  )$value /
    den
  abs(exact - profile_cdf(x, t))
})
stopifnot(max(errors) < 1e-9)
cat(
  "Selected normal CDF, 49 quadrature comparisons. Max error",
  max(errors),
  "\n"
)

t <- c(runif(3000, -15, 15), seq(-5, 5, .02))
v <- c(runif(3000, -15, 15), seq(-5, 5, .02) + .01)
p <- profile_tail(t, v, a, 4.42, 1, qfun)
pv <- profile_tail(v, t, a, 4.42, 1, qfun)
verify <- function(t, v, p, pv) {
  l <- profile_cdf(profile_inverse(v, pv, 4.42, 1, FALSE), t)
  h <- profile_cdf(profile_inverse(v, 1 - pv, 4.42, 1, FALSE), t)
  overlap <- pmax(0, pmin(h, 1 - p) - pmax(l, p))
  prob <- 1 - 2 * p + (h - l) - overlap
  stopifnot(
    all(p >= a / 2 & p <= a),
    all(prob >= 1 - a - 1e-8 & prob <= 1 + 1e-9)
  )
  min(prob)
}
print(c(under_first = verify(t, v, p, pv), under_second = verify(v, t, pv, p)))

one <- function(j, t, q, seed) {
  d <- design(12900000L + j, q, t)
  set.seed(seed)
  n <- length(d$sx)
  mu <- d$gamma / d$sx
  left <- pnorm((-4.42 - mu) / sqrt(2))
  right <- pnorm((mu - 4.42) / sqrt(2))
  r <- .5
  s <- .055
  t(replicate(25, {
    u <- runif(n, max = left + right)
    z <- numeric(n)
    low <- u < left
    z[low] <- qnorm(u[low])
    z[!low] <- qnorm(u[!low] - left[!low], lower.tail = FALSE)
    init <- rnorm(n)
    e <- (z + init) / sqrt(2)
    noise <- (z - init) / sqrt(2)
    x <- d$gamma + d$sx * e
    y <- d$Gamma + d$sy * (r * e + sqrt(1 - r^2) * rnorm(n))
    stopifnot(all(abs(x / d$sx + noise) > 4.42))
    P <- profile_components(x, y, d$sx, d$sy, r, s)
    k <- P[["k"]]
    L <- (d$sx[k] / d$sy[k])^2
    ex <- exposure_moments(x[-k], d$sx[-k], 4.42, 1)
    w <- 1 / d$sy[-k]^2
    cxy <- r * d$sy[-k] / d$sx[-k]
    b <- runif(1, -1.5, 1.5)
    R <- y[-k] - x[-k] * cxy
    err <- d$sy[-k]^2 * (1 - r^2)
    U <- w * (R * ex$h1 - (b - cxy) * ex$h2)
    K <- U^2 -
      w^2 *
        ((R^2 - err) * ex$h2 - 2 * (b - cxy) * R * ex$h3 + (b - cxy)^2 * ex$h4)
    val <- sqrt(sum(K)^2 + sum(K^2)) / L^2
    poly <- sqrt(max(0, sum(P[paste0("v", 0:4)] * b^(0:4))))
    stopifnot(
      abs(val - poly) < 1e-8 * (1 + val),
      abs(sum(U) / L - (P["A"] - b * P["D"])) < 1e-8 * (1 + abs(sum(U) / L))
    )
    if (P["D"] > 0) {
      u1 <- runif(1, -7, 7)
      with(as.list(P), {
        g <- function(t) (A + R * t + C * t^2) / (D + t^2)
        u2 <- (R * D - (A - C * D) * u1) / (A - C * D + R * u1)
        stopifnot(abs(g(u1) - g(u2)) < 1e-9)
      })
    }
    P
  }))
}
scen <- expand.grid(j = 1:6, t = c(1, 3, 5, 7, 14), q = c(.6, .9, .98))
mat <- do.call(
  rbind,
  lapply(seq_len(nrow(scen)), function(i) {
    one(scen$j[i], scen$t[i], scen$q[i], 13000000L + i)
  })
)
test <- mat[mat[, "share"] > .5, , drop = FALSE]
low <- profile_envelope(test)
high <- profile_envelope(test, grid = 720L, refine = 23L)
finite <- is.finite(low)
stopifnot(identical(is.finite(low), is.finite(high)))
rel <- abs(high[finite] - low[finite]) / (1 + abs(high[finite]))
stopifnot(nrow(test) == 1775L, max(rel) < 1e-6)
print(quantile(rel, c(.50, .95, .99, 1)))
cat(nrow(test), "eligible draws checked on a finer grid\n")
rev <- test
rev[, c("x", "R")] <- -rev[, c("x", "R")]
sign_check <- profile_envelope(rev)
stopifnot(
  max(abs(sign_check[finite] - low[finite]) / (1 + abs(low[finite]))) < 1e-5
)

neg <- mat[1, ]
neg["D"] <- 0
stopifnot(identical(as.numeric(profile_envelope(neg)), c(-Inf, Inf)))

for (case in read.csv("evidence/data/european/design.csv")$case) {
  d <- read.csv(paste0("evidence/data/european/", case, "_harmonized.csv"))
  set.seed(1)
  fit <- with(
    d,
    profile_projection(
      beta.exposure,
      beta.outcome,
      se.exposure,
      se.outcome,
      noise = rnorm(nrow(d))
    )
  )
  stopifnot(
    is.na(fit$profile_index),
    identical(fit$profile, fit$hybrid),
    identical(fit$profile_refined, fit$hybrid)
  )
  print(c(
    case = case,
    index = fit$profile_index,
    same = identical(fit$profile, fit$hybrid)
  ))
}

check_union <- function(u, v, lambda, eta, a) {
  q <- profile_quantiles(a, lambda, eta)
  tail <- profile_tail(c(u, v), c(v, u), a, lambda, eta, q)
  left <- profile_inverse(c(u, v), tail, lambda, eta, FALSE)
  right <- profile_inverse(c(u, v), 1 - tail, lambda, eta, FALSE)
  mass <- function(lo, hi) {
    if (hi <= lo) {
      return(0)
    }
    normalizer <- pnorm((-lambda - u) / sqrt(1 + eta^2)) +
      pnorm((u - lambda) / sqrt(1 + eta^2))
    integrate(
      function(x) {
        dnorm(x - u) *
          (pnorm((-lambda - x) / eta) +
            pnorm((x - lambda) / eta)) /
          normalizer
      },
      lo,
      hi,
      abs.tol = 1e-11,
      rel.tol = 1e-11
    )$value
  }
  answer <- mass(left[1], right[1]) +
    mass(left[2], right[2]) -
    mass(max(left), min(right))
  stopifnot(answer >= 1 - a - 1e-8, answer <= 1 + 1e-8)
  answer
}
pairs <- rbind(
  c(0, 0),
  c(0, .01),
  c(-.4, .3),
  c(3, -1),
  c(-3, -1),
  c(3, 6),
  c(-6, 6)
)
pairs <- rbind(pairs, pairs[, 2:1])
for (spec in list(c(4.42, 1, .05), c(0, 1, .05), c(2, 1.3, .1))) {
  prob <- apply(pairs, 1, function(i) {
    check_union(i[1], i[2], spec[1], spec[2], spec[3])
  })
  cat(
    "Integrated union for lambda, eta, level and minimum probability:",
    spec[1],
    spec[2],
    1 - spec[3],
    min(prob),
    "\n"
  )
}

stopifnot(all(
  profile_tail(c(1, 2, 3, 4), c(1, Inf, -Inf, NaN), a, 4.42, 1, qfun) == a / 2
))

check_curve <- function(d) {
  k <- d$k
  sx <- d$sx
  sy <- d$sy
  w <- sy^-2
  L <- w[k] * sx[k]^2
  r <- .5
  u0 <- d$gamma[k] / sx[k]
  c0 <- r * sy[k] / sx[k]
  y0 <- d$Gamma + .07 * d$gamma
  A <- sum(w[-k] * d$gamma[-k] * y0[-k]) / L
  D <- sum(w[-k] * d$gamma[-k]^2) / L
  R <- (y0[k] - c0 * d$gamma[k]) / sx[k]
  target <- (A + R * u0 + c0 * u0^2) / (D + u0^2)
  stopifnot(abs(target - d$theta - .07) < 1e-11)
  x <- d$gamma + sx * rnorm(length(sx))
  y <- y0 + sy * rnorm(length(sy))
  h <- exposure_moments(x, sx, 4.42, 1)
  P <- profile_components(x, y, sx, sy, r, .053)
  stopifnot(P["k"] == k, P["share"] > .5)
  for (u in c(-3, 0, 2, u0)) {
    b <- .4
    score <- function(rho) {
      cc <- rho * sy / sx
      res <- y - cc * x
      terms <- w * (res * h$h1 - (b - cc) * h$h2)
      sum(terms[-k]) / L + res[k] * u / sx[k] + (cc[k] - b) * u^2
    }
    derivative <- (score(r + 1e-5) - score(r - 1e-5)) / 2e-5
    analytic <- P["d"] + P["scale"] * u * (u - P["x"])
    actual <- P["A"] + P["R"] * u + P["C"] * u^2 - b * (P["D"] + u^2)
    stopifnot(
      abs(derivative - analytic) < 1e-8 * (1 + abs(analytic)),
      abs(score(r) - actual) < 1e-10 * (1 + abs(actual)),
      abs(P["vY"] - (1 - r^2) / L) < 1e-12
    )
  }
  u0
}
set.seed(136001L)
strengths <- vapply(
  1:24,
  function(j) check_curve(design(12400000L + j, .9, 3)),
  numeric(1)
)
stopifnot(min(strengths) < 0, max(strengths) > 0)
cat("Checked the target and 96 calibration derivatives on 24 architectures.\n")

for (sx in list(c(5, 3, 4), c(10, 1), c(10, 1, 1))) {
  n <- length(sx)
  fit <- profile_projection(
    6 * sx,
    seq_len(n),
    sx,
    rep(1, n),
    noise = rep(0, n)
  )
  if (sx[1]^2 > sum(sx[-1]^2) && n >= 3) {
    stopifnot(fit$profile_index == 1)
  } else {
    stopifnot(
      is.na(fit$profile_index),
      identical(fit$profile, fit$hybrid),
      identical(fit$profile_refined, fit$hybrid)
    )
  }
}
