source("evidence/analysis/shared.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
input <- if (length(args)) args[[1L]] else "evidence/data/opengwas"
output <- if (length(args)) input else "evidence/data"
design <- if (length(args)) {
  file.path(input, "design.csv")
} else {
  "evidence/data/application_design.csv"
}
cases <- read.csv(design)
status <- read.csv(file.path(input, "extraction_status.csv"))
stopifnot(setequal(status$case, cases$case), all(status$status == "complete"))
stopifnot(isTRUE(legacy$.mrcs_cpp_ok))

interval_endpoints <- function(set) {
  if (!is.null(set) && nrow(set) == 1L) {
    as.numeric(set[1L, ])
  } else {
    c(NA_real_, NA_real_)
  }
}
fit_seed <- function(h, seed) {
  set.seed(seed)
  f <- with(
    h,
    shared_selection_fits(beta.exposure, beta.outcome, se.exposure, se.outcome)
  )
  selected <- f$projection$selected
  g <- f$rerandomized$gamma_rb
  information_proxy <- (g[selected] / h$se.outcome[selected])^2
  moment <- interval_endpoints(f$projection$moment)
  score <- interval_endpoints(f$projection$score)
  stopifnot(!length(f$filtered) || all(f$filtered %in% selected))
  row <- data.frame(
    seed = seed,
    candidate_n = nrow(h),
    selected_n = length(selected),
    filtered_n = length(f$filtered),
    rivw = f$projection$beta,
    rivw_filtered = f$on_filtered,
    mrcs = f$mixture$beta,
    activation = f$mixture$activated,
    floor_used = !is.null(f$projection$floor_used) && f$projection$floor_used,
    moment_ok = f$projection$moment_ok,
    moment_lower = moment[1L],
    moment_upper = moment[2L],
    score_lower = score[1L],
    score_upper = score[2L],
    max_information_share = if (length(selected)) {
      max(information_proxy) / sum(information_proxy)
    } else {
      NA_real_
    }
  )
  if (seed == 1L) {
    responsibility <- rep(NA_real_, nrow(h))
    if (!is.null(f$mixture$tau)) {
      responsibility[f$filtered] <- f$mixture$tau
    }
    variant <- data.frame(
      SNP = h$SNP,
      selected = seq_len(nrow(h)) %in% selected,
      mixture_eligible = seq_len(nrow(h)) %in% f$filtered,
      discovery_p = h$pval.discovery,
      exposure_z = h$beta.exposure / h$se.exposure,
      rb_exposure = g,
      outcome = h$beta.outcome,
      outcome_se = h$se.outcome,
      oriented_residual = sign(g) * (h$beta.outcome - f$projection$beta * g),
      ratio = h$beta.outcome / g,
      posterior_shift = responsibility
    )
  } else {
    variant <- NULL
  }
  list(row = row, variant = variant)
}

summaries <- vector("list", nrow(cases))
fits <- vector("list", nrow(cases))
for (i in seq_len(nrow(cases))) {
  case <- cases[i, ]
  h <- read.csv(file.path(input, paste0(case$case, "_harmonized.csv")))
  stopifnot(nrow(h) == status$harmonized[match(case$case, status$case)])
  f <- lapply(seq_len(250L), function(seed) fit_seed(h, seed))
  estimates <- do.call(rbind, lapply(f, "[[", "row"))
  estimates$case <- case$case
  estimates$label <- case$label
  estimates$filter_difference <- estimates$rivw_filtered - estimates$rivw
  estimates$mixture_difference <- estimates$mrcs - estimates$rivw_filtered
  estimates$total_difference <- estimates$mrcs - estimates$rivw
  ok <- is.finite(estimates$total_difference)
  mixture_quantiles <- as.numeric(quantile(
    estimates$mixture_difference[ok],
    c(0.05, 0.5, 0.95),
    names = FALSE
  ))
  filter_quantiles <- as.numeric(quantile(
    estimates$filter_difference[ok],
    c(0.05, 0.5, 0.95),
    names = FALSE
  ))
  total_quantiles <- as.numeric(quantile(
    estimates$total_difference[ok],
    c(0.05, 0.5, 0.95),
    names = FALSE
  ))
  summaries[[i]] <- cbind(
    estimates[1L, ],
    n_seeds = nrow(estimates),
    n_fits = sum(ok),
    activation_rate = mean(estimates$activation[ok]),
    proportion_mixture_down = mean(estimates$mixture_difference[ok] < 0),
    q05_mixture = mixture_quantiles[1L],
    median_mixture = mixture_quantiles[2L],
    q95_mixture = mixture_quantiles[3L],
    q05_filter = filter_quantiles[1L],
    median_filter = filter_quantiles[2L],
    q95_filter = filter_quantiles[3L],
    q05_total = total_quantiles[1L],
    median_total = total_quantiles[2L],
    q95_total = total_quantiles[3L]
  )
  fits[[i]] <- estimates
  write.csv(
    f[[1L]]$variant,
    file.path(output, paste0(case$case, "_seed1_variants.csv")),
    row.names = FALSE
  )
  message(case$label, ": ", sum(ok), "/250 completed paired fits.")
}
write.csv(
  do.call(rbind, fits),
  file.path(output, "application_seed_fits.csv"),
  row.names = FALSE
)
write.csv(
  do.call(rbind, summaries),
  file.path(output, "application_summary.csv"),
  row.names = FALSE
)
