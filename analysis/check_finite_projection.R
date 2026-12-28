source("analysis/projection.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(20261212)

args <- commandArgs(trailingOnly = TRUE)
nrep <- if (length(args)) as.integer(args[[1L]]) else 5000L
stopifnot(is.finite(nrep), nrep > 1L)

folder <- "evidence/data/european"
design <- read.csv(file.path(folder, "design.csv"))
width <- function(set) sum(set[, 2L] - set[, 1L])
covers <- function(set, target) any(set[, 1L] <= target & target <= set[, 2L])
endpoints <- function(set) c(min(set[, 1L]), max(set[, 2L]))

fit_application <- function(case) {
  d <- read.csv(file.path(folder, paste0(case, "_harmonized.csv")))
  set.seed(1)
  noise <- rnorm(nrow(d))
  fit <- with(
    d,
    fit_projection(
      beta.exposure,
      beta.outcome,
      se.exposure,
      se.outcome,
      noise = noise,
      finite = TRUE
    )
  )
  selected <- fit$selected
  h <- d[selected, ]
  original <- with(
    h,
    finite_projection_set(
      beta.exposure - se.exposure * noise[selected],
      beta.outcome,
      2 * se.exposure^2,
      se.outcome,
      method = "original"
    )
  )
  finite <- endpoints(fit$finite)
  original <- endpoints(original)
  moment <- endpoints(fit$moment)
  rms <- endpoints(fit$rms)
  score <- endpoints(fit$score)
  hybrid <- endpoints(fit$hybrid)
  data.frame(
    case = case,
    selected = length(selected),
    estimate = fit$beta,
    finite_lower = finite[1L],
    finite_upper = finite[2L],
    original_lower = original[1L],
    original_upper = original[2L],
    moment_lower = moment[1L],
    moment_upper = moment[2L],
    rms_lower = rms[1L],
    rms_upper = rms[2L],
    score_lower = score[1L],
    score_upper = score[2L],
    hybrid_lower = hybrid[1L],
    hybrid_upper = hybrid[2L],
    leading_used = fit$leading_used
  )
}

size_ratio <- function(tightened, other) {
  paired <- is.finite(tightened) & is.finite(other)
  ratio <- if (any(paired) && sum(other[paired]) > 0) {
    sum(tightened[paired]) / sum(other[paired])
  } else {
    NA_real_
  }
  c(ratio = ratio, n = sum(paired))
}

conditional_check <- function(label, gamma, effect, sx, sy) {
  n <- length(gamma)
  Gamma <- gamma * effect
  v_ini <- 2 * sx^2
  information <- (gamma / sy)^2
  theta <- sum(gamma * Gamma / sy^2) / sum(information)
  common <- length(unique(effect)) == 1L
  ar_cutoff <- qchisq(.95, n)
  strength <- gamma / sx
  left_tail <- pnorm((-4.42 - strength) / sqrt(2))
  right_tail <- pnorm((4.42 - strength) / sqrt(2), lower.tail = FALSE)
  draws <- replicate(nrep, {
    u <- runif(n, max = left_tail + right_tail)
    left <- u < left_tail
    t <- numeric(n)
    t[left] <- strength[left] + sqrt(2) * qnorm(u[left])
    t[!left] <- strength[!left] +
      sqrt(2) * qnorm(u[!left] - left_tail[!left], lower.tail = FALSE)
    x_ini <- rnorm(n, gamma, sqrt(v_ini))
    x <- (x_ini + sx * t) / 2
    y <- rnorm(n, Gamma, sy)
    noise <- t - x / sx
    fit <- fit_projection(x, y, sx, sy, noise = noise, finite = TRUE)
    stopifnot(length(fit$selected) == n)
    x_initial <- x - sx * noise
    original <- finite_projection_set(
      x_initial,
      y,
      v_ini,
      sy,
      method = "original"
    )
    stopifnot(
      fit$finite[1L, 1L] >= original[1L, 1L] - 1e-10,
      fit$finite[1L, 2L] <= original[1L, 2L] + 1e-10
    )
    ar <- if (common) {
      sum((y - theta * x_initial)^2 / (sy^2 + theta^2 * v_ini)) <= ar_cutoff
    } else {
      NA_real_
    }
    stopifnot(is.finite(fit$den), fit$den != 0)
    c(
      wald = covers(fit$empirical, theta),
      moment = covers(fit$moment, theta),
      rms = covers(fit$rms, theta),
      rms_width = width(fit$rms),
      hybrid = covers(fit$hybrid, theta),
      hybrid_width = width(fit$hybrid),
      leading_used = fit$leading_used,
      stabilized = covers(fit$stabilized_empirical, theta),
      score = covers(fit$score, theta),
      original = covers(original, theta),
      tightened = covers(fit$finite, theta),
      ar = ar,
      rms_fallback = !fit$rms_ok,
      moment_fallback = !fit$moment_ok,
      floor_used = isTRUE(fit$floor_used),
      score_width = width(fit$score),
      original_width = width(original),
      tightened_width = width(fit$finite)
    )
  })
  inside <- draws["tightened", ]
  bounded <- is.finite(draws["tightened_width", ])
  vs_original <- size_ratio(
    draws["tightened_width", ],
    draws["original_width", ]
  )
  vs_score <- size_ratio(draws["tightened_width", ], draws["score_width", ])
  data.frame(
    design = label,
    nrep = nrep,
    selected = n,
    theta = theta,
    max_information_share = max(information) / sum(information),
    wald_coverage = mean(draws["wald", ]),
    stabilized_coverage = mean(draws["stabilized", ]),
    rms_coverage = mean(draws["rms", ]),
    median_rms_width = median(draws["rms_width", ]),
    hybrid_coverage = mean(draws["hybrid", ]),
    median_hybrid_width = median(draws["hybrid_width", ]),
    hybrid_unbounded = mean(!is.finite(draws["hybrid_width", ])),
    leading_used = mean(draws["leading_used", ]),
    rms_fallback = mean(draws["rms_fallback", ]),
    moment_coverage = mean(draws["moment", ]),
    moment_fallback = mean(draws["moment_fallback", ]),
    floor_used = mean(draws["floor_used", ]),
    score_coverage = mean(draws["score", ]),
    original_coverage = mean(draws["original", ]),
    finite_coverage = mean(inside),
    finite_mcse = sqrt(var(inside) / nrep),
    ar_coverage = mean(draws["ar", ]),
    score_unbounded = mean(!is.finite(draws["score_width", ])),
    original_unbounded = mean(!is.finite(draws["original_width", ])),
    finite_unbounded = mean(!bounded),
    mean_finite_width = if (any(bounded)) {
      mean(draws["tightened_width", bounded])
    } else {
      NA_real_
    },
    median_score_width = median(draws["score_width", ]),
    median_original_width = median(draws["original_width", ]),
    median_finite_width = median(draws["tightened_width", ]),
    width_ratio_to_original = vs_original[["ratio"]],
    paired_original = vs_original[["n"]],
    width_ratio_to_score = vs_score[["ratio"]],
    paired_score = vs_score[["n"]]
  )
}

gamma <- c(12, rep(1, 23))
weak <- rep(4 * 50000^(-1 / 4), 106)
swap_effect <- rep(c(0.64, 0.16), c(16, 64))
swap_sy <- rep(c(0.6, 1.2), c(16, 64))
ldl <- read.csv(file.path(folder, "ldl_chd_harmonized.csv"))
seed1 <- read.csv(file.path(folder, "ldl_chd_seed1_variants.csv"))
selected <- seed1[seed1$selected, ]
ldl <- ldl[match(selected$SNP, ldl$SNP), ]
ldl_strength <- (selected$rb_exposure / ldl$se.outcome)^2
ldl_effect <- 0.45 + 0.30 * (rank(ldl_strength) / length(ldl_strength) - 0.5)

out <- rbind(
  conditional_check(
    "dominant_variant",
    gamma,
    c(0.55, seq(0.15, 0.65, length.out = 23)),
    rep(1, 24),
    rep(1, 24)
  ),
  conditional_check(
    "weak_denominator",
    weak,
    rep(c(0.2, 0.6), each = 53),
    rep(1, 106),
    rep(1, 106)
  ),
  conditional_check(
    "common_moderate",
    rep(2.5, 60),
    rep(0.4, 60),
    rep(1, 60),
    rep(c(0.8, 1.25), each = 30)
  ),
  conditional_check(
    "common_weak",
    weak,
    rep(0.4, 106),
    rep(1, 106),
    rep(1, 106)
  ),
  conditional_check(
    "larger_more_precise",
    rep(2.75, 80),
    swap_effect,
    rep(1, 80),
    swap_sy
  ),
  conditional_check(
    "larger_less_precise",
    rep(2.75, 80),
    0.8 - swap_effect,
    rep(1, 80),
    swap_sy
  ),
  conditional_check(
    "ldl_calibrated",
    selected$rb_exposure,
    ldl_effect,
    ldl$se.exposure,
    ldl$se.outcome
  )
)
write.csv(out, "data/finite_projection_checks.csv", row.names = FALSE)
print(out, row.names = FALSE)

applications <- lapply(design$case, fit_application)
applications <- do.call(rbind, applications)
write.csv(
  applications,
  file.path(folder, "finite_confidence_sets.csv"),
  row.names = FALSE
)
print(applications, row.names = FALSE)
