source("analysis/simulate.R")
source("analysis/projection.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

args <- commandArgs(trailingOnly = TRUE)
nrep <- if (length(args)) as.integer(args[1]) else 5000L
cores <- if (length(args) >= 2) as.integer(args[2]) else 1L
stopifnot(is.finite(nrep), nrep > 1, is.finite(cores), cores >= 1)

homogeneous <- make_architecture(seed = 30001)
heterogeneous <- make_architecture(
  het_s = 0.4,
  strength_s = 0.6,
  bg_cor = 0.5,
  seed = 30002
)
balanced <- make_architecture(p = 500, pi_x = 1, het_s = 0.4, seed = 30003)
weak <- make_architecture(
  h2_per = 6e-5,
  het_s = 0.4,
  strength_s = 0.6,
  bg_cor = 0.5,
  seed = 30004
)
set.seed(20261209)
mult_x <- exp(rnorm(heterogeneous$p, sd = 0.6))
mult_y <- exp(rnorm(heterogeneous$p, sd = 0.6))
heteroscedastic <- function(ratio) {
  arch <- heterogeneous
  arch$sX <- arch$sX * mult_x
  arch$sY <- arch$sY * mult_y / sqrt(ratio)
  arch$w <- 1 / arch$sY^2
  arch
}
cells <- list(
  homogeneous = homogeneous,
  balanced = balanced,
  heterogeneous = heterogeneous,
  unequal_025 = heteroscedastic(0.25),
  unequal_1 = heteroscedastic(1),
  unequal_4 = heteroscedastic(4),
  weak = weak
)
methods <- c(
  "common",
  "squared",
  "empirical",
  "score",
  "moment",
  "rms",
  "rms_guarded",
  "Q"
)
one_cell <- function(k) {
  arch <- cells[[k]]
  reps <- lapply(seq_len(nrep), function(i) {
    seed <- if (k == 1) {
      3 + i + 1000
    } else if (k == 3) {
      3 + i + 2000
    } else {
      20261209 + 100000 * k + i
    }
    dat <- draw_sample(arch, seed = seed)
    fit <- fit_projection(dat$gamma_hat, dat$Gamma_hat, dat$sX, dat$sY)
    truth <- beta_star_of(arch$gamma, arch$beta_j, arch$w, fit$selected)
    lapply(methods, function(method) {
      interval <- fit[[method]]
      if (is.null(interval) || anyNA(interval) || !is.finite(truth)) {
        return(c(
          cover = NA_real_,
          width = NA_real_,
          unbounded = NA_real_,
          rms_fallback = NA_real_,
          moment_fallback = NA_real_,
          floor = NA_real_,
          j = NA_real_
        ))
      }
      c(
        cover = any(interval[, 1] <= truth & truth <= interval[, 2]),
        width = sum(interval[, 2] - interval[, 1]),
        unbounded = any(!is.finite(interval)),
        rms_fallback = !fit$rms_ok,
        moment_fallback = !fit$moment_ok,
        floor = fit$floor_used,
        j = length(fit$selected)
      )
    })
  })
  rows <- lapply(seq_along(methods), function(j) {
    m <- do.call(rbind, lapply(reps, '[[', j))
    usable <- sum(is.finite(m[, "cover"]))
    coverage <- mean(m[, "cover"], na.rm = TRUE)
    finite <- m[, "width"][is.finite(m[, "width"])]
    data.frame(
      design = names(cells)[k],
      method = methods[j],
      nrep = nrep,
      usable = usable,
      coverage = coverage,
      mcse = sqrt(coverage * (1 - coverage) / usable),
      mean_finite_width = mean(finite),
      unbounded = mean(m[, "unbounded"], na.rm = TRUE),
      rms_fallback = mean(m[, "rms_fallback"], na.rm = TRUE),
      moment_fallback = mean(m[, "moment_fallback"], na.rm = TRUE),
      floor = mean(m[, "floor"], na.rm = TRUE),
      mean_selected = mean(m[, "j"], na.rm = TRUE)
    )
  })
  message("Completed ", names(cells)[k])
  do.call(rbind, rows)
}
results <- if (cores > 1L && .Platform$OS.type != "windows") {
  parallel::mclapply(
    seq_along(cells),
    one_cell,
    mc.cores = cores,
    mc.preschedule = FALSE
  )
} else {
  lapply(seq_along(cells), one_cell)
}
stopifnot(all(vapply(results, is.data.frame, logical(1))))
write.csv(
  do.call(rbind, results),
  "data/revision_coverage.csv",
  row.names = FALSE
)

fixed <- draw_sample(heterogeneous, seed = 20261210)
draws <- lapply(seq_len(250), function(i) {
  set.seed(20262210 + i)
  fit <- fit_projection(fixed$gamma_hat, fixed$Gamma_hat, fixed$sX, fixed$sY)
  c(
    n = length(fit$selected),
    estimate = fit$beta,
    truth = beta_star_of(
      heterogeneous$gamma,
      heterogeneous$beta_j,
      heterogeneous$w,
      fit$selected
    )
  )
})
write.csv(
  do.call(rbind, draws),
  "data/revision_seed_sensitivity.csv",
  row.names = FALSE
)

set.seed(20261211)
g <- rep(0.014, 400)
affected <- seq_along(g) <= 120
theta <- 0.25
shift <- 0.30
mean_a <- g * (theta + shift * affected)
mean_b <- g * theta + shift * g * affected
stopifnot(isTRUE(all.equal(mean_a, mean_b)))
sx <- rep(0.001, length(g))
sy <- rep(0.0015, length(g))
x <- g + rnorm(length(g), sd = sx)
y <- mean_a + rnorm(length(g), sd = sy)
write.csv(
  data.frame(
    x = x,
    y = y,
    sx = sx,
    sy = sy,
    affected = affected,
    target_valid = theta + shift * mean(affected),
    target_pleiotropy = theta
  ),
  "data/revision_matched_pair.csv",
  row.names = FALSE
)
