source("evidence/analysis/shared.R")
args <- commandArgs(trailingOnly = TRUE)
n_rep <- if (length(args)) as.integer(args[1L]) else 5000L
cores <- if (length(args) > 1L) as.integer(args[2L]) else 4L
stopifnot(n_rep > 1L, cores > 0L, isTRUE(legacy$.mrcs_cpp_ok))

conditional_moments <- function(k, lambda) {
  probability <- pnorm((k - lambda) / sqrt(2)) + pnorm((-k - lambda) / sqrt(2))
  moment <- function(transform) {
    integrate(
      function(x) {
        h <- exposure_moments(x, rep(1, length(x)), lambda, 1)
        selected <- pnorm(x - lambda) + pnorm(-x - lambda)
        dnorm(x, k) * selected * transform(h$h1, h$h2) / probability
      },
      k - 13,
      k + 13,
      rel.tol = 1e-9
    )$value
  }
  list(
    g2 = moment(function(g, h) g^2),
    var_g = moment(function(g, h) (g - k)^2),
    var_h = moment(function(g, h) (h - k^2)^2),
    cov_gh = moment(function(g, h) (g - k) * (h - k^2))
  )
}

designs <- expand.grid(
  contrast = seq(-0.48, 0.48, by = 0.24),
  ratio = c(0.25, 1, 4)
)
k <- 3
lambda <- 4.42
mom <- conditional_moments(k, lambda)
methods <- c("common", "squared", "empirical", "moment", "rms", "score")
precision_cell <- function(index) {
  cell <- designs[index, ]
  p <- 2500L
  group <- rep(1:2, c(500L, 2000L))
  sy_group <- c(0.55, 1.10) / sqrt(cell$ratio)
  slope_group <- 0.4 + c(1, -1) * cell$contrast / 2
  sy <- sy_group[group]
  sx <- rep(1, p)
  w_group <- sy_group^-2
  one <- function(i) {
    set.seed(1531000L + i)
    x <- k + rnorm(p)
    y <- k * slope_group[group] + sy * rnorm(p)
    f <- fit_projection(x, y, sx, sy, lambda = lambda, noise = rnorm(p))
    count <- tabulate(group[f$selected], nbins = 2)
    info <- count * w_group * k^2
    b <- sum(info * slope_group) / sum(info)
    score_variance <- function(outcome_mean) {
      sum(
        count *
          w_group^2 *
          (sy_group^2 *
            mom$g2 +
            outcome_mean^2 * mom$var_g +
            b^2 * mom$var_h -
            2 * b * outcome_mean * mom$cov_gh)
      )
    }
    W <- score_variance(k * slope_group)
    W0 <- score_variance(rep(k * b, 2))
    covers <- vapply(
      methods,
      function(method) segment_covers(f[[method]], b),
      logical(1)
    )
    width <- vapply(
      methods,
      function(method) sum(f[[method]][, 2L] - f[[method]][, 1L]),
      numeric(1)
    )
    c(
      covers,
      setNames(width, paste0("width_", methods)),
      variance_ratio = W / W0,
      normalized_error = (f$beta - b) * sum(info) / sqrt(W),
      selected = length(f$selected),
      moment_fallback = !f$moment_ok
    )
  }
  x <- t(vapply(seq_len(n_rep), one, numeric(2L * length(methods) + 4L)))
  cover <- colMeans(x[, methods])
  message(
    "Precision swap completed: contrast ",
    cell$contrast,
    ", ratio ",
    cell$ratio
  )
  list(
    coverage = data.frame(
      contrast = cell$contrast,
      ratio = cell$ratio,
      method = methods,
      n_rep = n_rep,
      coverage = unname(cover),
      mcse = sqrt(unname(cover) * (1 - unname(cover)) / n_rep),
      mean_width = unname(colMeans(x[, paste0("width_", methods)]))
    ),
    variance = data.frame(
      contrast = cell$contrast,
      ratio = cell$ratio,
      n_rep = n_rep,
      mean_variance_ratio = mean(x[, "variance_ratio"]),
      standardized_error_mean = mean(x[, "normalized_error"]),
      standardized_error_sd = sd(x[, "normalized_error"]),
      mean_selected = mean(x[, "selected"]),
      fallback_rate = mean(x[, "moment_fallback"])
    )
  )
}
precision <- parallel::mclapply(
  seq_len(nrow(designs)),
  precision_cell,
  mc.cores = cores
)
stopifnot(all(vapply(precision, is.list, logical(1))))
write.csv(
  do.call(rbind, lapply(precision, "[[", "coverage")),
  "evidence/data/precision_swap_coverage.csv",
  row.names = FALSE
)
write.csv(
  do.call(rbind, lapply(precision, "[[", "variance")),
  "evidence/data/precision_swap_variance.csv",
  row.names = FALSE
)

study_sizes <- c(1e5, 4e5, 16e5)
candidate_counts <- c(800L, 1600L, 3200L)
n_pair <- min(n_rep, 2000L)
matched_cell <- function(index) {
  nx <- study_sizes[index]
  p <- candidate_counts[index]
  affected <- (seq_len(p) - 1L) %% 10L < 3L
  sign_g <- rep(c(1, -1), length.out = p)
  strength <- ifelse(affected, 3.5, rep(c(2.6, 3, 3.5, 4), length.out = p))
  sx <- rep(1 / sqrt(nx), p)
  sy <- rep(c(0.75, 1, 1.25, 1), length.out = p) / sqrt(nx)
  gamma <- sign_g * strength * sx
  b <- 0.25
  bump <- 0.30
  shift <- bump * 3.5 / sqrt(nx)
  valid_mean <- gamma * (b + bump * affected)
  direct_mean <- b * gamma + sign_g * shift * affected
  stopifnot(max(abs(valid_mean - direct_mean)) < 1e-15)
  information <- gamma^2 / sy^2
  one <- function(i) {
    set.seed(2864000L + 10000L * index + i)
    x <- gamma + rnorm(p, sd = sx)
    y <- valid_mean + rnorm(p, sd = sy)
    f <- shared_selection_fits(x, y, sx, sy)
    selected <- f$projection$selected
    target_valid <- b +
      bump *
        sum(information[selected[affected[selected]]]) /
        sum(information[selected])
    c(
      n = length(selected),
      target_valid = target_valid,
      target_direct = b,
      rivw = f$projection$beta,
      filtered_rivw = f$on_filtered,
      mrcs = f$mixture$beta,
      activated = f$mixture$activated,
      coverage_observed_slope = segment_covers(
        f$projection$moment,
        target_valid
      ),
      coverage_direct_world_causal = segment_covers(f$projection$moment, b),
      rms_association = segment_covers(f$projection$rms, target_valid),
      rms_causal = segment_covers(f$projection$rms, b)
    )
  }
  x <- t(vapply(seq_len(n_pair), one, numeric(11)))
  stopifnot(all(is.finite(x)))
  message("Matched worlds completed: exposure N = ", nx)
  data.frame(
    nx = nx,
    n_candidates = p,
    truth_oriented_shift = shift,
    replicate = seq_len(n_pair),
    x
  )
}
matched <- parallel::mclapply(
  seq_along(study_sizes),
  matched_cell,
  mc.cores = min(cores, 3L)
)
stopifnot(all(vapply(matched, is.data.frame, logical(1))))
write.csv(
  do.call(rbind, matched),
  "evidence/data/bounded_matched_worlds.csv",
  row.names = FALSE
)
