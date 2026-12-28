source("analysis/matched_example.R")
source("analysis/table4.R")
for (pair in new_pairs) {
  input <- read.csv(file.path(folder, paste0(pair, "_harmonized.csv")))
  d <- new_draws[new_draws$case == pair, ]

  fixed <- with(
    input,
    fit_projection(
      beta.exposure,
      beta.outcome,
      se.exposure,
      se.outcome,
      lambda = 0,
      noise = rep(0, nrow(input))
    )
  )
  complete_slope <- with(
    input,
    sum(beta.outcome * beta.exposure / se.outcome^2) /
      sum((beta.exposure^2 - se.exposure^2) / se.outcome^2)
  )
  stopifnot(
    length(fixed$selected) == nrow(input),
    fixed$rms_ok,
    abs(fixed$beta - complete_slope) < 1e-10
  )
  cat(pair, "lambda=0, candidates:", nrow(input), "slope:", fixed$beta, "\n")

  limits <- t(vapply(
    methods4[1:5],
    function(m) {
      unlist(d[1, paste0(m, c("_lower", "_upper"))], use.names = FALSE)
    },
    numeric(2)
  ))
  colnames(limits) <- c("lower", "upper")
  ref <- example[example$case == pair, ]
  stopifnot(
    nrow(ref) == 1L,
    d$seed[1] == 1L,
    max(abs(
      as.numeric(t(limits[-1, ])) -
        with(
          ref,
          c(
            moment_lower,
            moment_upper,
            rms_lower,
            rms_upper,
            score_lower,
            score_upper,
            finite_lower,
            finite_upper
          )
        )
    )) <
      1e-8
  )
  ratio <- with(d, (rms_upper - rms_lower) / (wald_upper - wald_lower))
  if (pair %in% c("bmi_t2d", "tg_chd")) {
    stopifnot(all(ratio < 1))
  }
  print(list(
    pair = pair,
    seed1_intervals = limits,
    slope_percentiles = quantile(d$rivw, c(.05, .95)),
    mixture_percentiles = quantile(d$mixture_difference, c(.05, .95)),
    rms_to_wald_range = range(ratio)
  ))
}

pairs <- c(LDL = "ldl_chd", BMI = "bmi_t2d", CRP = "crp_chd")
methods <- c("IVW", "dIVW", "MR-RAPS", "RIVW", "RIVW-emp", "MRCS")
applications <- lapply(names(pairs), function(label) {
  path <- sprintf("data/app_%s.csv", pairs[[label]])
  archive <- read.csv(path)
  rows <- archive[match(methods, archive$estimator), ]
  m <- match("MRCS", rows$estimator)
  half_width <- (rows$ci_hi[m] - rows$ci_lo[m]) / 2
  rows$se[m] <- half_width / qnorm(0.975)
  rows$ci_lo[m] <- rows$beta[m] - half_width
  rows$ci_hi[m] <- rows$beta[m] + half_width
  data.frame(
    pair = label,
    rows[c("estimator", "beta", "se", "ci_lo", "ci_hi", "n")]
  )
})
print(do.call(rbind, applications), row.names = FALSE)

if ("--robustness" %in% commandArgs(trailingOnly = TRUE)) {
  source("analysis/simulate.R")
  cores <- if (.Platform$OS.type == "windows") 1L else 4L
  covered <- function(interval, t) any(interval[, 1] <= t & t <= interval[, 2])

  ref <- subset(read.csv("data/robustness.csv"), method == "RIVW")
  audit_one <- function(j) {
    scenario <- c("C1", "C2", "B1", "B2")[j]
    suppressWarnings(RNGkind("L'Ecuyer-CMRG", "Inversion", "Rounding"))
    a <- make_architecture(
      beta0 = .3,
      het_s = .35,
      strength_s = .6,
      bg_cor = .5,
      pi_inv = c(.3, .4, .4, .3)[j],
      mu_alpha = c(.010, .015, .010, .015)[j],
      balanced = j > 2,
      corr_pleio = j <= 2,
      seed = 70000L + j
    )
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    one <- function(i) {
      d <- draw_sample(a, seed = 7L + 1000L * j + i)
      noise <- rnorm(a$p)
      k <- which(abs(d$gamma_hat / a$sX + noise) > 4.42)
      f <- fit_projection(
        d$gamma_hat[k],
        d$Gamma_hat[k],
        a$sX[k],
        a$sY[k],
        noise = noise[k]
      )
      stopifnot(length(f$selected) == length(k))
      truth <- beta_star_of(a$gamma, a$beta_j, a$w, k)
      info <- sum(a$w[k] * a$gamma[k]^2)
      shift <- sum(a$w[k] * a$gamma[k] * a$alpha[k]) / info
      theta <- sum(a$w[k] * a$gamma[k] * a$Gamma[k]) / info
      stopifnot(abs(truth + shift - theta) < 1e-10)
      c(
        target = truth,
        mean_d = shift,
        bias_causal = f$beta - truth,
        bias_association = f$beta - theta,
        original_causal = covered(f$common, truth),
        rms_association = covered(f$rms, theta),
        rms_causal = covered(f$rms, truth),
        rms_fallback = !f$rms_ok
      )
    }
    z <- vapply(1:5000, one, numeric(8))
    ans <- rowMeans(z)
    old <- ref[ref$scenario == scenario, ]
    stopifnot(
      nrow(old) == 1L,
      old$nrep == ncol(z),
      abs(ans["target"] - old$target) < 1e-9,
      abs(ans["bias_causal"] - old$bias) < 1e-9,
      abs(ans["original_causal"] - old$coverage) < 1e-9
    )
    data.frame(
      scenario = scenario,
      n = ncol(z),
      as.list(ans),
      mcse_association = sd(z["rms_association", ]) / sqrt(ncol(z)),
      mcse_causal = sd(z["rms_causal", ]) / sqrt(ncol(z))
    )
  }
  res <- parallel::mclapply(
    1:4,
    audit_one,
    mc.cores = cores,
    mc.set.seed = FALSE
  )
  stopifnot(all(vapply(res, is.data.frame, logical(1))))
  robust <- do.call(rbind, res)
  print(robust, digits = 6, row.names = FALSE)
}
