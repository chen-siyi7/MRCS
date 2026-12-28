source("analysis/simulate.R")
source("analysis/archive/se_bootstrap.R")
source("analysis/archive/estimators.R")
stopifnot(.mrcs_cpp_ok, requireNamespace("mr.raps", quietly = TRUE))
args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args)) as.integer(args[1L]) else 4L
stopifnot(cores >= 1L)
if (.Platform$OS.type == "windows") {
  cores <- 1L
}
suppressWarnings(RNGkind("L'Ecuyer-CMRG", "Inversion", "Rounding"))
h2 <- 6e-5
arch <- make_architecture(
  h2_per = h2,
  beta0 = 0.3,
  seed = 20000 + round(1e6 * h2)
)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
one <- function(i) {
  d <- draw_sample(arch, three_sample = TRUE, seed = 2 + i + round(7e5 * h2))
  rr <- rerandomize(d$gamma_hat, d$sX, 4.42)
  j <- rr$sel
  x <- d$gamma_hat[j]
  y <- d$Gamma_hat[j]
  sx <- d$sX[j]
  sy <- d$sY[j]
  eligible <- which(j & rr$v_rb > 0)
  filtered <- sum(abs(rr$gamma_rb[eligible]) / sqrt(rr$v_rb[eligible]) > 3)
  mix <- mrcs(d$gamma_hat, d$Gamma_hat, d$sX, d$sY, 4.42, rr = rr)
  stopifnot(is.finite(mix$beta) == (filtered >= 5L))
  c(
    IVW = ivw(x, y, sx, sy)$beta,
    dIVW = divw(x, y, sx, sy, use_pkg = FALSE)$beta,
    "MR-RAPS" = mr_raps_wrap(x, y, sx, sy)$beta,
    "3-sample" = three_sample_ivw(
      d$gamma_hat_est,
      d$Gamma_hat,
      d$sX,
      d$sY,
      j
    )$beta,
    RIVW = rivw(d$gamma_hat, d$Gamma_hat, d$sX, d$sY, 4.42, rr = rr)$beta,
    MRCS = mix$beta
  )
}
fits <- parallel::mclapply(
  seq_len(5000),
  one,
  mc.cores = cores,
  mc.set.seed = FALSE
)
stopifnot(all(vapply(fits, is.numeric, logical(1))))
fits <- do.call(rbind, fits)
common <- apply(is.finite(fits), 1, all)
errors <- (fits - 0.3) / 0.3 * 100
out <- data.frame(
  method = colnames(fits),
  nrep = nrow(fits),
  estimated = colSums(is.finite(fits)),
  common = sum(common),
  relative_bias = colMeans(errors, na.rm = TRUE),
  paired_relative_bias = colMeans(errors[common, ]),
  paired_mcse = apply(errors[common, ], 2, sd) / sqrt(sum(common))
)
archive <- subset(read.csv("data/winners.csv"), h2_per == h2)
stopifnot(
  identical(out$method, archive$method),
  max(abs(out$relative_bias - archive$relbias_pct)) < 1e-6
)
print(out, row.names = FALSE)
write.csv(out, "data/winner_fit_checks.csv", row.names = FALSE)
