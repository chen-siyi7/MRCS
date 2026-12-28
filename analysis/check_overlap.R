source("analysis/simulate.R")
source("analysis/compare_overlap.R")
source("evidence/analysis/shared.R")
stopifnot(isTRUE(legacy$.mrcs_cpp_ok))
args <- commandArgs(trailingOnly = TRUE)
nrep <- if (length(args)) as.integer(args[1L]) else 5000L
cores <- if (length(args) > 1L) as.integer(args[2L]) else 4L
stopifnot(nrep > 1L, cores > 0L)
if (.Platform$OS.type == "windows") {
  cores <- 1L
}

run_design <- function(index) {
  km <- index + 4L
  fraction <- c(0.30, 0.40)[index]
  rho <- c(0.30, 0.50)[index]
  suppressWarnings(RNGkind("L'Ecuyer-CMRG", "Inversion", "Rounding"))
  arch <- make_architecture(
    het_s = 0.35,
    strength_s = 0.6,
    bg_cor = 0.5,
    pi_inv = fraction,
    mu_alpha = 0.010,
    seed = 70000 + km
  )
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  settings <- expand.grid(shift = c(FALSE, TRUE), correlated = c(FALSE, TRUE))
  one <- function(i) {
    set.seed(7L + 1000L * km + i)
    zx <- rnorm(arch$p)
    zy <- rnorm(arch$p)
    x <- arch$gamma + arch$sX * zx
    rr <- legacy$rerandomize(x, arch$sX, 4.42)
    selected <- which(rr$sel)
    target <- beta_star_of(arch$gamma, arch$beta_j, arch$w, selected)
    info <- sum((arch$w * arch$gamma^2)[selected])
    direct <- sum((arch$w * arch$gamma * arch$alpha)[selected]) / info

    set.seed(9510000L + 100000L * index + i)
    cx <- rnorm(200)
    cy <- rnorm(200)
    one_setting <- function(k) {
      corr <- rho * settings$correlated[k]
      active <- settings$shift[k]
      theta <- target + active * direct
      y <- arch$gamma *
        arch$beta_j +
        arch$alpha * active +
        arch$sY * (corr * zx + sqrt(1 - corr^2) * zy)

      f <- fit_projection(
        x[selected],
        y[selected],
        arch$sX[selected],
        arch$sY[selected],
        noise = rr$Tstat[selected] - x[selected] / arch$sX[selected]
      )
      stopifnot(length(f$selected) == length(selected), is.finite(f$beta))
      mix <- legacy$mrcs(x, y, arch$sX, arch$sY, 4.42, rr = rr)
      stopifnot(is.finite(mix$beta))
      calibration <- control_correlation(cx, corr * cx + sqrt(1 - corr^2) * cy)
      comp <- adjusted_comparison(
        x[selected],
        y[selected],
        arch$sX[selected],
        arch$sY[selected],
        rr$Tstat[selected] - x[selected] / arch$sX[selected],
        theta,
        target,
        corr,
        calibration,
        f
      )
      c(
        rivw_error = f$beta - target,
        mrcs_error = mix$beta - target,
        projection_error = f$beta - theta,
        projected_direct_effect = theta - target,
        common_causal = segment_covers(f$common, target),
        mrcs_causal = abs(mix$beta - target) <= qnorm(.975) * mix$se,
        moment_causal = segment_covers(f$moment, target),
        moment_association = segment_covers(f$moment, theta),
        score_association = segment_covers(f$score, theta),
        fallback = !f$moment_ok,
        comp
      )
    }
    do.call(rbind, lapply(seq_len(nrow(settings)), one_setting))
  }
  runs <- parallel::mclapply(
    seq_len(nrep),
    one,
    mc.cores = cores,
    mc.set.seed = FALSE
  )
  stopifnot(all(vapply(runs, is.matrix, logical(1))))
  arr <- simplify2array(runs)

  stopifnot(all(is.finite(arr)))
  med <- apply(
    arr[, startsWith(dimnames(arr)[[2]], "width_"), , drop = FALSE],
    1:2,
    median
  )
  colnames(med) <- paste0("median_", colnames(med))
  avg <- apply(arr, 1:2, mean)
  se <- apply(arr, 1:2, sd) / sqrt(nrep)
  colnames(se) <- paste0(colnames(se), "_mcse")
  tab <- data.frame(
    design = paste0("O", index),
    nrep = nrep,
    rho = rho * settings$correlated,
    invalid_fraction = fraction * settings$shift,
    avg,
    se,
    med
  )
  print(
    tab[, c(
      names(tab)[1:4],
      "raw",
      "known_rms",
      "estimated_rms",
      "plugin_rms",
      "misspecified_rms",
      "estimated_rms_causal",
      "estimated_error"
    )],
    row.names = FALSE
  )
  if (nrep == 5000L) {
    ref <- read.csv("data/robustness.csv")
    ref <- ref[ref$scenario == paste0("O", index), ]
    stopifnot(
      abs(tab$rivw_error[4] - ref$bias[ref$method == "RIVW"]) < 1e-9,
      abs(tab$mrcs_error[4] - ref$bias[ref$method == "MRCS"]) < 1e-9,
      round(nrep * tab$common_causal[4]) ==
        round(nrep * ref$coverage[ref$method == "RIVW"]),
      round(nrep * tab$mrcs_causal[4]) ==
        round(nrep * ref$coverage[ref$method == "MRCS"])
    )
  }
  tab
}
out <- do.call(rbind, lapply(1:2, run_design))
write.csv(out, "data/overlap_checks.csv", row.names = FALSE)
