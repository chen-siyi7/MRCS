source("analysis/projection.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
variance <- read.csv("evidence/data/precision_swap_variance.csv")
coverage <- read.csv("evidence/data/precision_swap_coverage.csv")
matched <- read.csv("evidence/data/bounded_matched_worlds.csv")
nrep <- unique(variance$n_rep)
stopifnot(length(nrep) == 1L, all(coverage$n_rep == nrep))
lambda <- 4.42
k <- 3
k2 <- k^2

expectation <- function(fun) {
  pr <- pnorm((k - lambda) / sqrt(2)) + pnorm((-k - lambda) / sqrt(2))
  integrate(
    function(x) {
      h <- exposure_moments(x, 1, lambda, 1)
      delta <- h$h1 - k
      C <- h$h2 - k2 - 2 * k * delta
      fun(delta, C) *
        dnorm(x - k) *
        (pnorm(x - lambda) + pnorm(-x - lambda)) /
        pr
    },
    k - 14,
    k + 14,
    rel.tol = 1e-10
  )$value
}
v <- expectation(function(delta, C) delta^2)
covariance <- expectation(function(delta, C) delta * C)
var_C <- expectation(function(delta, C) C^2)

counts <- t(vapply(
  seq_len(nrep),
  function(i) {
    set.seed(1531000L + i)
    d <- matrix(rnorm(3 * 2500L), ncol = 3L)
    selected <- abs(k + d[, 1] + d[, 3]) > lambda
    c(sum(selected[1:500]), sum(selected[501:2500]))
  },
  numeric(2L)
))
stopifnot(all(rowSums(counts) > 0))
comparisons <- do.call(
  rbind,
  lapply(seq_len(nrow(variance)), function(i) {
    a <- variance[i, ]
    w <- a$ratio / c(.55, 1.10)^2
    s <- sweep(counts, 2L, w, "*")
    info <- k2 * rowSums(s)
    beta <- .4 + c(1, -1) * a$contrast / 2
    b <- drop(s %*% beta) * k2 / info
    h <- k * (matrix(beta, nrow(counts), 2L, byrow = TRUE) - b)
    sw2 <- sweep(s, 2L, w, "*")
    score_variance <- function(residual) {
      coefficient <- residual - b * k
      (k2 + v) *
        rowSums(s) +
        rowSums(
          sw2 *
            (v * coefficient^2 + var_C * b^2 - 2 * covariance * b * coefficient)
        )
    }
    W <- score_variance(h)
    W0 <- score_variance(0 * h)
    M <- W + rowSums(sw2 * k2 * h^2)
    stopifnot(
      abs(mean(W / W0) - a$mean_variance_ratio) < 1e-9,
      abs(mean(rowSums(counts)) - a$mean_selected) < 1e-8,
      all(M >= W),
      all(W > 0)
    )

    reference <- mean(sqrt(W) / info) / mean(sqrt(M) / info)
    z <- coverage[coverage$contrast == a$contrast & coverage$ratio == a$ratio, ]
    stopifnot(
      sum(z$method == "moment") == 1L,
      sum(z$method == "empirical") == 1L
    )
    observed <- with(
      z,
      mean_width[method == "moment"] / mean_width[method == "empirical"]
    )
    data.frame(
      contrast = a$contrast,
      ratio = a$ratio,
      W_over_W0 = mean(W / W0),
      corrected_over_Wald = observed,
      reference = reference,
      absolute_difference = abs(observed - reference)
    )
  })
)
print(comparisons, row.names = FALSE, digits = 5)
cat(
  "Largest absolute difference in width ratios:",
  max(comparisons$absolute_difference),
  "\n"
)

by_size <- split(matched, matched$nx)
joint <- do.call(
  rbind,
  lapply(by_size, function(x) {
    stopifnot(
      !anyDuplicated(x$replicate),
      all(x$target_valid > x$target_direct)
    )
    A <- x$coverage_observed_slope == 1
    B <- x$coverage_direct_world_causal == 1
    data.frame(
      nx = x$nx[1],
      draws = nrow(x),
      A = sum(A),
      B = sum(B),
      both = sum(A & B),
      rms_both = sum(x$rms_association == 1 & x$rms_causal == 1),
      mean_share = mean(x$target_valid - x$target_direct) / .30,
      mean_gap = mean(x$target_valid - x$target_direct)
    )
  })
)
print(joint, row.names = FALSE)
