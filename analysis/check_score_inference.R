source("analysis/projection.R")
source("analysis/simulate.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

args <- commandArgs(trailingOnly = TRUE)
nrep <- if (length(args)) as.integer(args[1L]) else 5000L
cores <- if (length(args) > 1L) as.integer(args[2L]) else 3L
stopifnot(is.finite(nrep), nrep > 1L, is.finite(cores), cores > 0L)
lambda <- 4.42
eta <- 1

fixed_counts <- c(80L, 320L)
fixed_group <- rep(seq_along(fixed_counts), fixed_counts)
fixed_n <- length(fixed_group)
fixed_sy <- c(0.275, 0.55)[fixed_group]
fixed_weight <- fixed_sy^-2
strength <- 3
t_sd <- sqrt(1 + eta^2)
left_tail <- pnorm((-lambda - strength) / t_sd)
right_tail <- pnorm((lambda - strength) / t_sd, lower.tail = FALSE)

draw_fixed <- function(contrast) {
  effect <- (0.4 + c(1, -1) * contrast / 2)[fixed_group]
  u <- runif(fixed_n, max = left_tail + right_tail)
  left <- u < left_tail
  selection <- numeric(fixed_n)
  selection[left] <- strength + t_sd * qnorm(u[left])
  selection[!left] <- strength +
    t_sd * qnorm(u[!left] - left_tail, lower.tail = FALSE)
  x <- strength +
    (selection - strength) / t_sd^2 +
    rnorm(fixed_n, sd = eta / t_sd)
  y <- strength * effect + rnorm(fixed_n, sd = fixed_sy)
  fit <- fit_projection(
    x,
    y,
    rep(1, fixed_n),
    fixed_sy,
    lambda,
    eta,
    noise = selection - x
  )
  stopifnot(length(fit$selected) == fixed_n)
  list(fit = fit, target = weighted.mean(effect, fixed_weight))
}

p <- 50000L
se <- rep(1 / sqrt(p), p)
gamma <- 4 * p^(-1 / 4) * se
effect <- rep(c(0.2, 0.6), each = p / 2L)
weak <- list(
  p = p,
  gamma = gamma,
  Gamma = gamma * effect,
  sX = se,
  sY = se,
  w = se^-2
)

draw_weak <- function() {
  dat <- draw_sample(weak)
  fit <- with(dat, fit_projection(gamma_hat, Gamma_hat, sX, sY, lambda, eta))
  list(fit = fit, target = beta_star_of(gamma, effect, weak$w, fit$selected))
}

cases <- list(
  fixed_larger_less_precise = function() draw_fixed(-0.48),
  fixed_larger_more_precise = function() draw_fixed(0.48),
  weak_denominator = draw_weak
)
covers <- function(set, target) {
  if (!is.finite(target) || is.null(set)) {
    return(NA)
  }
  any(set[, 1L] <= target & target <= set[, 2L])
}
one_case <- function(k) {
  draws <- vapply(
    seq_len(nrep),
    function(i) {
      set.seed(4153000L + 100000L * k + i)
      out <- cases[[k]]()
      fit <- out$fit
      c(
        moment_coverage = covers(fit$moment, out$target),
        rms_coverage = covers(fit$rms, out$target),
        score_coverage = covers(fit$score, out$target),
        score_unbounded = any(is.infinite(fit$score)),
        rms_fallback = !fit$rms_ok,
        moment_fallback = !fit$moment_ok,
        floor_used = isTRUE(fit$floor_used),
        selected = length(fit$selected)
      )
    },
    numeric(8L)
  )
  c(
    nrep = nrep,
    usable = sum(is.finite(draws["score_coverage", ])),
    rowMeans(draws, na.rm = TRUE)
  )
}
results <- if (.Platform$OS.type == "windows") {
  lapply(seq_along(cases), one_case)
} else {
  parallel::mclapply(
    seq_along(cases),
    one_case,
    mc.cores = min(cores, length(cases))
  )
}
stopifnot(all(vapply(results, is.numeric, logical(1))))
out <- data.frame(design = names(cases), do.call(rbind, results))
write.csv(out, "data/score_inference_checks.csv", row.names = FALSE)
print(out, row.names = FALSE)
