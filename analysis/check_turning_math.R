source("analysis/check_dominance.R")
source("analysis/weak_profile.R")
source("analysis/turning_design.R")

sample_matrix <- function(j, i) {
  spec <- turning_cases[i, ]
  d <- turning_design(17100000L + j, spec)
  k <- d$k
  L <- (d$sx[k] / d$sy[k])^2
  c0 <- spec$rho / sqrt(L)
  A <- sum(d$gamma[-k] * d$Gamma[-k] / d$sy[-k]^2) / L
  R <- (d$Gamma[k] - c0 * d$gamma[k]) / d$sx[k]
  t <- d$gamma / d$sx
  g <- function(u) (A + R * u + c0 * u^2) / (d$D + u^2)
  stopifnot(abs(g(t[k]) - d$theta) < 1e-11)
  if (is.finite(spec$ratio)) {
    stopifnot(abs(g(t[k] * spec$ratio) - d$theta) < 1e-11)
    if (spec$ratio == 1) stopifnot(abs(R + 2 * (c0 - d$theta) * t[k]) < 1e-10)
  }
  set.seed(17200000L + 100 * j + i)
  n <- length(t)
  left <- pnorm((-4.42 - t) / sqrt(2))
  right <- pnorm((t - 4.42) / sqrt(2))
  t(replicate(24, {
    q <- runif(n, max = left + right)
    z <- numeric(n)
    lo <- q < left
    z[lo] <- qnorm(q[lo])
    z[!lo] <- qnorm(q[!lo] - left[!lo], lower.tail = FALSE)
    e <- (z + rnorm(n)) / sqrt(2)
    x <- d$gamma + d$sx * e
    y <- d$Gamma + d$sy * (.5 * e + sqrt(.75) * rnorm(n))
    a <- rnorm(200)
    cal <- control_correlation(a, .5 * a + sqrt(.75) * rnorm(200))
    P <- profile_components(x, y, d$sx, d$sy, cal$rho, cal$rho_se)
    stopifnot(P["k"] == k, P["share"] > .5)
    P
  }))
}
scenarios <- expand.grid(j = 1:6, i = seq_len(nrow(turning_cases)))
sampled <- do.call(rbind, Map(sample_matrix, scenarios$j, scenarios$i))
original <- profile_envelope(sampled)
base <- refine_profile(sampled, original, turn = FALSE)
new <- refine_profile(sampled, original)

explicit <- function(row, ci) {
  if (!all(is.finite(ci))) {
    return(ci)
  }
  with(as.list(row), {
    roots <- polyroot(c(R * D, 2 * (C * D - A), -R))
    roots <- Re(roots[abs(Im(roots)) < 1e-9])
    v <- roots[roots^2 > 2 * abs(D)]
    stopifnot(length(v) <= 1)
    if (length(v) && abs(qnorm(profile_cdf(x, v))) <= qnorm(.9875)) {
      b <- (A + R * v + C * v^2) / (D + v^2)
      vrest <- sqrt(max(0, sum(c(v0, v1, v2, v3, v4) * b^(0:4))))
      st <- sqrt(vrest + vY * v^2 + (se * (d + scale * v * (v - x)))^2) /
        (D + v^2)
      ci <- range(ci, b + sign(b - C) * qnorm(.975) * st)
    }
    ci
  })
}
reference <- t(vapply(
  seq_len(nrow(sampled)),
  function(i) {
    explicit(sampled[i, ], base[i, ])
  },
  numeric(2)
))
stopifnot(isTRUE(all.equal(
  new,
  reference,
  check.attributes = FALSE,
  tolerance = 1e-9
)))

nonpos <- sampled[, "D"] <= 0
u <- sqrt(-sampled[nonpos, "D"])
x <- sampled[nonpos, "x"]
safe <- profile_cdf(x, -u) < .025 | profile_cdf(x, u) > .975
stopifnot(
  identical(as.logical(is.finite(new[nonpos, 1])), as.logical(safe)),
  any(safe),
  any(!safe),
  all(new[!nonpos, 1] <= original[!nonpos, 1]),
  all(new[!nonpos, 2] >= original[!nonpos, 2])
)

fine <- refine_profile(sampled, grid = 720L, refine = 23L)
f <- is.finite(new)
delta <- max(abs(new[f] - fine[f]) / (1 + abs(fine[f])))
cat(
  "Checked",
  nrow(new),
  "draws, including",
  sum(nonpos),
  "nonpositive remainder estimates.\n"
)
cat("Max scaled endpoint difference", delta, "\n")
stopifnot(identical(is.finite(fine), f), delta < 1e-6)
flip <- sampled
flip[, c("x", "R")] <- -flip[, c("x", "R")]
rev <- refine_profile(flip)
stopifnot(
  identical(is.finite(rev), f),
  max(abs(rev[f] - new[f]) / (1 + abs(new[f]))) < 1e-5
)

flip <- sampled
flip[, c("A", "C", "R", "v1", "v3")] <- -flip[, c("A", "C", "R", "v1", "v3")]
rev <- -refine_profile(flip)[, 2:1]
stopifnot(
  identical(is.finite(rev), f),
  max(abs(rev[f] - new[f]) / (1 + abs(new[f]))) < 1e-5
)

toy <- sampled[1, ]
toy[c("x", "A", "R", "C", "D")] <- c(3, 1, -.75, 0, 1)
fixed <- cbind(0, 1)
bound <- add_turning_point(toy, fixed, lambda = 0)
stopifnot(bound[1, 1] < -.125, bound[1, 2] == 1)
toy["x"] <- 7
stopifnot(identical(add_turning_point(toy, fixed, lambda = 0), fixed))
toy[c("A", "R")] <- 0
stopifnot(identical(add_turning_point(toy, fixed, lambda = 0), fixed))
toy["D"] <- -1
for (xx in c(0, 2, 3, -3)) {
  toy["x"] <- xx
  stopifnot(all(
    is.finite(refine_profile(toy, lambda = 0)) == (abs(xx) > 1 + qnorm(.975))
  ))
}
cat(
  "Verified the polynomial roots, denominator check, both signs and fallback.\n"
)
