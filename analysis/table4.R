options4 <- commandArgs(trailingOnly = TRUE)
from_draws <- "--from-draws" %in% options4
write_table <- "--write-table4" %in% options4
if (from_draws && write_table) {
  stop("Use --write-table4 only when refitting the harmonized inputs.")
}
folder <- "evidence/data/european"
original_folder <- Sys.getenv(
  "MRCS_ORIGINAL",
  "output/opengwas/20261210T082822Z"
)
if (!from_draws) {
  if (
    !file.exists(file.path(original_folder, "ldl_chd-harmonized.csv")) ||
      !file.exists(file.path(folder, "bmi_t2d_harmonized.csv"))
  ) {
    stop(
      "For a full refit, supply the harmonized inputs described in README.md. To check the archived results, use --from-draws.",
      call. = FALSE
    )
  }
  source("evidence/analysis/shared.R")
}

seeds <- 1:250
summarize_draws <- function(x) {
  stopifnot(length(x) == length(seeds), all(is.finite(x)))
  c(median = median(x), minimum = min(x), maximum = max(x))
}
row_stats <- function(panel, pair, measure, x) {
  if (length(x) == 1L) {
    stopifnot(is.finite(x))
    s <- c(median = x, minimum = NA_real_, maximum = NA_real_)
  } else {
    s <- summarize_draws(x)
  }
  data.frame(
    panel = panel,
    case = pair,
    measure = measure,
    value = unname(s[1]),
    minimum = unname(s[2]),
    maximum = unname(s[3])
  )
}

original_pairs <- c("ldl_chd", "bmi_t2d", "crp_chd")
previous <- read.csv("output/opengwas/20261210T083130Z/table4-comparison.csv")
stopifnot(all(previous$table4_matches))
refit_original <- function() {
  suppressWarnings(RNGkind("L'Ecuyer-CMRG", "Inversion", "Rounding"))
  do.call(
    rbind,
    lapply(original_pairs, function(pair) {
      dat <- read.csv(file.path(
        original_folder,
        paste0(pair, "-harmonized.csv")
      ))
      cutoff <- qnorm(1 - 5e-8 / 2)
      draws <- t(vapply(
        seeds,
        function(k) {
          set.seed(k)
          f <- with(
            dat,
            shared_selection_fits(
              beta.exposure,
              beta.outcome,
              se.exposure,
              se.outcome,
              lambda = cutoff,
              eta = 1
            )
          )
          a <- with(
            dat,
            legacy$rivw(
              beta.exposure,
              beta.outcome,
              se.exposure,
              se.outcome,
              cutoff,
              eta = 1,
              rr = f$rerandomized
            )
          )
          stopifnot(
            abs(a$beta - f$projection$beta) < 1e-9,
            f$mixture$n == length(f$filtered),
            identical(f$filtered, f$projection$selected)
          )
          c(
            rivw = a$beta,
            mrcs = f$mixture$beta,
            selected = a$n,
            filtered = f$mixture$n,
            common = a$se_naive,
            empirical = a$se,
            flagged = sum(f$mixture$tau > 0.5)
          )
        },
        numeric(7)
      ))

      ref <- previous[
        previous$pair == pair & previous$estimator %in% c("RIVW", "MRCS"),
      ]
      stopifnot(
        nrow(ref) == 2L,
        all(is.finite(draws)),
        max(abs(draws[1, 1:2] - ref$live_beta)) < 1e-8,
        all(draws[1, 3:4] == ref$live_n)
      )
      data.frame(case = pair, seed = seeds, harmonized = nrow(dat), draws)
    })
  )
}

original_draws <- if (from_draws) {
  read.csv("data/table4_original_draws.csv")
} else {
  refit_original()
}
stopifnot(setequal(unique(original_draws$case), original_pairs))

panel_a <- do.call(
  rbind,
  lapply(original_pairs, function(pair) {
    draws <- original_draws[original_draws$case == pair, ]
    stopifnot(identical(draws$seed, seeds))
    ref <- previous[previous$pair == pair, ]
    fixed <- lapply(c("IVW", "dIVW", "MR-RAPS"), function(m) {
      i <- match(m, ref$estimator)
      stopifnot(
        ref$live_n[i] == draws$harmonized[1],
        abs(ref$live_beta[i] - ref$archived_beta[i]) < 1e-9
      )
      row_stats("A", pair, m, ref$archived_beta[i])
    })
    rbind(
      row_stats("A", pair, "harmonized", unique(draws$harmonized)),
      do.call(rbind, fixed),
      row_stats("A", pair, "selected", draws$selected),
      row_stats("A", pair, "RIVW", draws$rivw),
      row_stats("A", pair, "MRCS", draws$mrcs)
    )
  })
)

example <- read.csv(file.path(folder, "finite_confidence_sets.csv"))
new_pairs <- read.csv(file.path(folder, "design.csv"))$case
methods4 <- c("wald", "moment", "rms", "score", "tightened", "baseline")
refit_new <- function() {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  saved <- read.csv(file.path(folder, "application_seed_fits.csv"))
  do.call(
    rbind,
    lapply(new_pairs, function(pair) {
      x <- read.csv(file.path(folder, paste0(pair, "_harmonized.csv")))
      rows <- saved[saved$case == pair, ]
      stopifnot(identical(rows$seed, seeds))
      res <- t(vapply(
        seeds,
        function(k) {
          set.seed(k)
          g <- with(
            x,
            shared_selection_fits(
              beta.exposure,
              beta.outcome,
              se.exposure,
              se.outcome
            )
          )
          stopifnot(
            length(g$filtered) == rows$filtered_n[k],
            abs(g$on_filtered - rows$rivw_filtered[k]) < 1e-9,
            abs(g$mixture$beta - rows$mrcs[k]) < 1e-8
          )
          set.seed(k)
          z <- rnorm(nrow(x))
          f <- with(
            x,
            fit_projection(
              beta.exposure,
              beta.outcome,
              se.exposure,
              se.outcome,
              noise = z,
              finite = TRUE
            )
          )
          j <- f$selected
          stopifnot(
            identical(j, g$projection$selected),
            !f$floor_used,
            f$moment_ok,
            f$rms_ok,
            length(j) == rows$selected_n[k],
            abs(f$beta - rows$rivw[k]) < 1e-9,
            nrow(f$score) == 1L,
            !f$leading_used,
            max(abs(f$score - c(rows$score_lower[k], rows$score_upper[k]))) <
              1e-8,
            max(abs(f$moment - c(rows$moment_lower[k], rows$moment_upper[k]))) <
              1e-8
          )
          x_ini <- with(x, beta.exposure[j] - se.exposure[j] * z[j])
          base <- with(
            x,
            finite_projection_set(
              x_ini,
              beta.outcome[j],
              2 * se.exposure[j]^2,
              se.outcome[j],
              method = "original"
            )
          )
          stopifnot(
            f$finite[1] >= base[1] - 1e-9,
            f$finite[2] <= base[2] + 1e-9
          )

          h <- with(
            x,
            exposure_moments(beta.exposure[j], se.exposure[j], 4.42, 1)
          )
          u <- with(
            x,
            (beta.outcome[j] * h$h1 - f$beta * h$h2) / se.outcome[j]^2
          )
          wald <- f$beta + c(-1, 1) * qnorm(.975) * sqrt(sum(u^2)) / f$den
          stopifnot(max(abs(wald - as.numeric(f$empirical))) < 1e-10)
          v <- rbind(f$empirical, f$moment, f$rms, f$score, f$finite, base)
          stopifnot(all(is.finite(v)), all(v[, 2] > v[, 1]))
          c(
            setNames(v[, 1], paste0(methods4, "_lower")),
            setNames(v[, 2], paste0(methods4, "_upper"))
          )
        },
        numeric(12)
      ))
      data.frame(
        case = pair,
        seed = seeds,
        rows[c(
          "candidate_n",
          "selected_n",
          "filtered_n",
          "rivw",
          "rivw_filtered",
          "mrcs",
          "filter_difference",
          "mixture_difference"
        )],
        res
      )
    })
  )
}

new_draws <- if (from_draws) {
  read.csv("data/table4_new_draws.csv")
} else {
  refit_new()
}
stopifnot(setequal(unique(new_draws$case), new_pairs))

panel_b <- do.call(
  rbind,
  lapply(new_pairs, function(pair) {
    d <- new_draws[new_draws$case == pair, ]
    stopifnot(
      identical(d$seed, seeds),
      max(abs(d$mixture_difference - (d$mrcs - d$rivw_filtered))) < 1e-8,
      max(abs(d$filter_difference - (d$rivw_filtered - d$rivw))) < 1e-8
    )
    do.call(
      rbind,
      lapply(c("rivw", "rivw_filtered", "mrcs"), function(v) {
        row_stats("B", pair, v, d[[v]])
      })
    )
  })
)

panel_c <- do.call(
  rbind,
  lapply(c("bmi_t2d", "tg_chd"), function(pair) {
    d <- new_draws[new_draws$case == pair, ]
    stopifnot(
      all(d$rms_lower > d$wald_lower),
      all(d$rms_upper < d$wald_upper),
      all(d$moment_lower > d$wald_lower),
      all(d$mrcs > 0),
      all(d$mixture_difference < 0)
    )
    do.call(
      rbind,
      lapply(methods4[1:5], function(m) {
        threshold <- d[[paste0(m, "_lower")]]
        stopifnot(all(threshold > 0))
        row_stats("C", pair, m, threshold)
      })
    )
  })
)
changes <- split(-new_draws$mixture_difference, new_draws$case)
stopifnot(all(changes$bmi_t2d > changes$tg_chd))
table4 <- rbind(panel_a, panel_b, panel_c)
print(table4, digits = 7, row.names = FALSE)

for (pair in new_pairs) {
  a <- new_draws[new_draws$case == pair, ]
  cat("\n", pair, " selected, filtered and paired mixture change\n")
  print(sapply(
    a[c("selected_n", "filtered_n", "mixture_difference")],
    summarize_draws
  ))
  if (pair == "ldl_chd") {
    widths <- sapply(c("score", "baseline", "tightened"), function(m) {
      a[[paste0(m, "_upper")]] - a[[paste0(m, "_lower")]]
    })
    stopifnot(all(widths[, 3] < widths[, 1]), all(widths[, 3] < widths[, 2]))
    print(apply(widths, 2, summarize_draws))
  }
}

for (item in c("original_draws", "new_draws", "table4")) {
  file_name <- file.path(
    "data",
    if (item == "table4") {
      "table4_summary.csv"
    } else {
      paste0("table4_", item, ".csv")
    }
  )
  values <- get(item)
  if (write_table) {
    write.csv(values, file_name, row.names = FALSE)
  }
  stopifnot(isTRUE(all.equal(
    read.csv(file_name),
    values,
    tolerance = 1e-8,
    check.attributes = FALSE
  )))
}
