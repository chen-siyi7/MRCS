if (
  !requireNamespace("ieugwasr", quietly = TRUE) ||
    !nzchar(ieugwasr::get_opengwas_jwt())
) {
  stop("OpenGWAS authentication is required.", call. = FALSE)
}
options(ieugwasr_api = "https://api.opengwas.io/api/")
suppressWarnings(RNGkind("L'Ecuyer-CMRG", "Inversion", "Rounding"))
archive <- "analysis/archive"
archived_analysis <- new.env()
for (file in c("se_bootstrap.R", "estimators.R", "applications.R")) {
  source(file.path(archive, file), local = archived_analysis)
}

cases <- c(
  app_crp_chd_sweep = "ukb-d-30710_irnt",
  app_weak_sweep = "ukb-b-3957"
)
result_dir <- file.path(
  "output",
  "opengwas",
  paste0(format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC"), "-thresholds")
)
if (!dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)) {
  stop("Cannot create a fresh OpenGWAS results directory.", call. = FALSE)
}
message("Threshold results directory: ", result_dir)
comparison <- list()
for (name in names(cases)) {
  prior <- read.csv(file.path("data", paste0(name, ".csv")))
  message("Rerunning ", name, " with ", nrow(prior), " thresholds.")
  live <- archived_analysis$run_weak_instrument(
    exposure_id = cases[[name]],
    outcome_id = "ieu-a-7",
    thresholds = prior$threshold,
    seed = 1
  )
  if (is.null(live)) {
    next
  }
  write.csv(
    live,
    file.path(result_dir, paste0(name, ".csv")),
    row.names = FALSE
  )
  index <- match(prior$threshold, live$threshold)
  numeric_columns <- names(prior)[vapply(prior, is.numeric, logical(1))]
  difference <- as.matrix(live[index, numeric_columns]) -
    as.matrix(prior[numeric_columns])
  comparison[[name]] <- data.frame(
    analysis = name,
    threshold = prior$threshold,
    archived_n = prior$K,
    live_n = live$K[index],
    archived_selected = prior$K_rivw,
    live_selected = live$K_rivw[index],
    archived_IVW = prior$IVW,
    live_IVW = live$IVW[index],
    archived_RIVW = prior$RIVW,
    live_RIVW = live$RIVW[index],
    max_absolute_difference = apply(abs(difference), 1L, max)
  )
  message(name, ": ", nrow(live), "/", nrow(prior), " thresholds completed.")
}
if (length(comparison)) {
  checks <- do.call(rbind, comparison)
  write.csv(
    checks,
    file.path(result_dir, "threshold-comparison.csv"),
    row.names = FALSE
  )
  print(checks, row.names = FALSE)
}
if (length(comparison) != length(cases) || anyNA(checks$live_n)) {
  stop("At least one application threshold is incomplete.", call. = FALSE)
}
