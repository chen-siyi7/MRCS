source("analysis/simulate.R")
source("analysis/projection.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
args <- commandArgs(trailingOnly = TRUE)
nrep <- if (length(args)) as.integer(args[1L]) else 1000L
cores <- if (length(args) > 1L) as.integer(args[2L]) else 4L
stopifnot(nrep > 1L, cores > 0L)
if (.Platform$OS.type == "windows") {
  cores <- 1L
}
ratios <- c(0.25, 1, 4)
methods <- c(
  "common",
  "squared",
  "empirical",
  "moment",
  "rms",
  "rms_guarded",
  "score",
  "finite"
)
one_architecture <- function(j) {
  arch <- make_architecture(
    het_s = 0.4,
    strength_s = 0.6,
    bg_cor = 0.5,
    seed = 8100000L + j
  )
  sx <- arch$sX * exp(rnorm(arch$p, sd = .6))
  sy <- arch$sY * exp(rnorm(arch$p, sd = .6))
  w <- 1 / sy^2
  set.seed(8200000L + j)
  one <- function() {
    x <- arch$gamma + sx * rnorm(arch$p)
    e <- rnorm(arch$p)
    z <- rnorm(arch$p)
    sel <- which(abs(x / sx + z) > 4.42)
    theta <- beta_star_of(arch$gamma, arch$beta_j, w, sel)
    information <- w[sel] * arch$gamma[sel]^2
    stopifnot(is.finite(theta))
    calc <- function(ratio) {
      s <- sy[sel] / sqrt(ratio)
      y <- arch$Gamma[sel] + s * e[sel]
      fit <- fit_projection(
        x[sel],
        y,
        sx[sel],
        s,
        noise = z[sel],
        finite = TRUE
      )
      stopifnot(length(fit$selected) == length(sel))
      cover <- vapply(
        methods,
        function(key) {
          set <- fit[[key]]
          any(set[, 1] <= theta & theta <= set[, 2])
        },
        logical(1)
      )
      widths <- vapply(
        methods,
        function(key) {
          set <- fit[[key]]
          sum(set[, 2] - set[, 1])
        },
        numeric(1)
      )
      names(widths) <- paste0("width_", methods)
      stopifnot(
        !cover["moment"] || cover["rms_guarded"],
        widths["width_rms_guarded"] >= widths["width_moment"]
      )
      c(
        cover,
        widths,
        rms_fallback = !fit$rms_ok,
        moment_fallback = !fit$moment_ok,
        unbounded = any(is.infinite(fit$score)),
        finite_unbounded = any(is.infinite(fit$finite)),
        floor = isTRUE(fit$floor_used),
        max_share = max(information) / sum(information)
      )
    }
    do.call(rbind, lapply(ratios, calc))
  }
  draws <- replicate(nrep, one())
  stopifnot(!anyNA(draws))
  width_cols <- startsWith(dimnames(draws)[[2L]], "width_")
  avg <- apply(draws[, !width_cols, , drop = FALSE], 1:2, mean)
  med <- apply(draws[, width_cols, , drop = FALSE], 1:2, median)
  colnames(med) <- paste0("median_", colnames(med))
  data.frame(architecture = j, r = ratios, nrep = nrep, avg, med)
}
results <- parallel::mclapply(
  1:24,
  one_architecture,
  mc.cores = cores,
  mc.set.seed = FALSE
)
stopifnot(all(vapply(results, is.data.frame, logical(1))))
df <- do.call(rbind, results)
write.csv(df, "data/architecture_checks.csv", row.names = FALSE)
cat(
  "Mean coverage, fallback rate and unbounded fraction across architectures\n"
)
print(aggregate(
  df[c(
    methods,
    "rms_fallback",
    "moment_fallback",
    "unbounded",
    "finite_unbounded",
    "floor"
  )],
  df["r"],
  mean
))
cat("Monte Carlo SEs across independent architectures\n")
print(aggregate(df[methods], df["r"], function(x) sd(x) / sqrt(length(x))))
cat(
  "Range of moment coverage and paired mean changes relative to working scales\n"
)
print(aggregate(
  cbind(moment, moment - common, moment - squared) ~ r,
  df,
  range
))
cat("Median of within-architecture median widths, including infinite widths\n")
print(aggregate(df[startsWith(names(df), "median_width_")], df["r"], median))
