args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) {
  stop("Supply at most one prior run directory.", call. = FALSE)
}
input_dir <- if (length(args)) {
  normalizePath(args[[1L]], mustWork = TRUE)
} else {
  NULL
}
if (
  is.null(input_dir) &&
    (!requireNamespace("ieugwasr", quietly = TRUE) ||
      !nzchar(ieugwasr::get_opengwas_jwt()))
) {
  stop("OpenGWAS authentication is required.", call. = FALSE)
}
options(ieugwasr_api = "https://api.opengwas.io/api/")
for (pkg in c(if (is.null(input_dir)) "TwoSampleMR", "mr.raps")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing R package: ", pkg)
}

suppressWarnings(RNGkind("L'Ecuyer-CMRG", "Inversion", "Rounding"))
archive <- "analysis/archive"
archived_analysis <- new.env()
for (file in c("se_bootstrap.R", "estimators.R", "applications.R")) {
  source(file.path(archive, file), local = archived_analysis)
}

pairs <- list(
  ldl_chd = c("ieu-a-300", "ieu-a-7"),
  bmi_t2d = c("ieu-b-40", "ebi-a-GCST006867"),
  crp_chd = c("ukb-d-30710_irnt", "ieu-a-7")
)
methods <- c("IVW", "dIVW", "MR-RAPS", "RIVW", "RIVW-emp", "MRCS")
result_dir <- file.path(
  "output",
  "opengwas",
  format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC")
)
if (!dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)) {
  stop("Cannot create a fresh OpenGWAS results directory.", call. = FALSE)
}
message("Results directory: ", result_dir)
capture.output(sessionInfo(), file = file.path(result_dir, "session-info.txt"))
writeLines(
  c(
    if (is.null(input_dir)) {
      "Input: live OpenGWAS extraction"
    } else {
      paste("Input:", input_dir)
    },
    paste("Random-number settings:", paste(RNGkind(), collapse = ", ")),
    "Rerandomization seed: 1",
    "Number of MRCS bootstrap replicates: 500"
  ),
  file.path(result_dir, "run-settings.txt")
)

table4_rows <- function(table) {
  rows <- match(methods, table$estimator)
  stopifnot(!anyNA(rows))
  display <- table[rows, c("estimator", "n", "beta", "se", "ci_lo", "ci_hi")]
  index <- match("MRCS", display$estimator)
  half <- (display$ci_hi[index] - display$ci_lo[index]) / 2
  display$se[index] <- half / qnorm(0.975)
  display$ci_lo[index] <- display$beta[index] - half
  display$ci_hi[index] <- display$beta[index] + half
  rownames(display) <- NULL
  display
}

studies <- if (is.null(input_dir)) {
  ieugwasr::gwasinfo(unique(unlist(pairs, use.names = FALSE)))
} else {
  read.csv(file.path(input_dir, "study-metadata.csv"))
}
if (
  !is.data.frame(studies) ||
    !all(unique(unlist(pairs, use.names = FALSE)) %in% studies$id)
) {
  stop(
    "OpenGWAS did not return metadata for all five manuscript study IDs.",
    call. = FALSE
  )
}
write.csv(
  studies,
  file.path(result_dir, "study-metadata.csv"),
  row.names = FALSE
)
message("OpenGWAS metadata verified for all five studies.")

comparisons <- list()
status <- character()
for (label in names(pairs)) {
  ids <- pairs[[label]]
  message(
    if (is.null(input_dir)) "Retrieving " else "Reading saved inputs for ",
    label,
    " (",
    ids[1],
    " -> ",
    ids[2],
    ")."
  )
  result <- tryCatch(
    {
      h <- if (is.null(input_dir)) {
        archived_analysis$harmonize_pair(
          ids[1],
          ids[2],
          pval = 5e-8,
          clump_r2 = 0.001,
          clump_kb = 10000
        )
      } else {
        dat <- read.csv(
          file.path(input_dir, paste0(label, "-harmonized.csv")),
          check.names = FALSE
        )
        list(
          dat = dat,
          gamma_hat = dat$beta.exposure,
          Gamma_hat = dat$beta.outcome,
          sX = dat$se.exposure,
          sY = dat$se.outcome
        )
      }
      stopifnot(
        length(h$gamma_hat) >= 3L,
        nrow(h$dat) == length(h$gamma_hat),
        all(h$dat$id.exposure == ids[1]),
        all(h$dat$id.outcome == ids[2]),
        all(is.finite(c(h$gamma_hat, h$Gamma_hat, h$sX, h$sY))),
        all(c(h$sX, h$sY) > 0)
      )
      write.csv(
        h$dat,
        file.path(result_dir, paste0(label, "-harmonized.csv")),
        row.names = FALSE
      )
      message(
        label,
        ": fitting the estimators on ",
        length(h$gamma_hat),
        " instruments."
      )
      fit <- archived_analysis$run_application(h, seed = 1, B = 500)
      write.csv(
        fit$table,
        file.path(result_dir, paste0(label, "-raw-estimates.csv")),
        row.names = FALSE
      )
      if (!is.null(fit$mrcs_diag)) {
        write.csv(
          fit$mrcs_diag,
          file.path(result_dir, paste0(label, "-mixture-diagnostics.csv")),
          row.names = FALSE
        )
      }
      live <- table4_rows(fit$table)
      if (any(!is.finite(as.matrix(live[-1L])))) {
        stop("A required Table 4 estimator or range was unavailable.")
      }
      write.csv(
        live,
        file.path(result_dir, paste0(label, "-table4.csv")),
        row.names = FALSE
      )
      prior <- table4_rows(read.csv(file.path(
        "data",
        paste0("app_", label, ".csv")
      )))
      comparison <- data.frame(
        pair = label,
        estimator = live$estimator,
        archived_n = prior$n,
        live_n = live$n,
        archived_beta = prior$beta,
        live_beta = live$beta,
        beta_difference = live$beta - prior$beta,
        archived_scale = prior$se,
        live_scale = live$se,
        archived_lower = prior$ci_lo,
        live_lower = live$ci_lo,
        archived_upper = prior$ci_hi,
        live_upper = live$ci_hi,
        table4_matches = live$n == prior$n &
          rowSums(
            round(live[c("beta", "se", "ci_lo", "ci_hi")], 3) !=
              round(prior[c("beta", "se", "ci_lo", "ci_hi")], 3)
          ) ==
            0L
      )
      message(
        label,
        ": ",
        sum(comparison$table4_matches),
        "/",
        nrow(comparison),
        " published rows match at table precision."
      )
      comparison
    },
    error = function(e) e
  )

  if (inherits(result, "error")) {
    detail <- conditionMessage(result)
    token <- Sys.getenv("OPENGWAS_JWT")
    if (nzchar(token)) {
      detail <- gsub(token, "[credential]", detail, fixed = TRUE)
    }
    message(label, ": ", detail)
    status[label] <- detail
  } else {
    comparisons[[label]] <- result
    status[label] <- "complete"
  }
}
write.csv(
  data.frame(pair = names(status), status = unname(status)),
  file.path(result_dir, "run-status.csv"),
  row.names = FALSE
)
if (length(comparisons)) {
  write.csv(
    do.call(rbind, comparisons),
    file.path(result_dir, "table4-comparison.csv"),
    row.names = FALSE
  )
}
if (length(comparisons) != length(pairs)) {
  stop("At least one application is incomplete.")
}
