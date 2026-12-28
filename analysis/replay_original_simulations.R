args <- commandArgs(trailingOnly = TRUE)
nrep <- if (length(args)) as.integer(args[1L]) else 5000L
cores <- if (length(args) > 1L) as.integer(args[2L]) else 6L
stopifnot(is.finite(nrep), nrep > 1L, is.finite(cores), cores > 0L)
stopifnot(requireNamespace("mr.raps", quietly = TRUE))

codedir <- normalizePath("analysis/archive")
options(mrcs_codedir = codedir)
Sys.setenv(MRCS_CORES = cores)
source("analysis/simulate.R")
for (file in c("se_bootstrap.R", "estimators.R", "run_simulations.R")) {
  source(file.path(codedir, file))
}
stopifnot(isTRUE(.mrcs_cpp_ok))
suppressWarnings(RNGkind("L'Ecuyer-CMRG", "Inversion", "Rounding"))
set.seed(20260713)

out <- "output/replayed-simulations"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
runs <- list(
  identifiability = run_identifiability,
  directional = run_directional,
  winners = run_winners,
  coverage = run_coverage,
  filter = run_filter_sens,
  robustness = run_robustness,
  power = run_power
)
for (name in names(runs)) {
  result <- runs[[name]](nrep = nrep)
  write.csv(result, file.path(out, paste0(name, ".csv")), row.names = FALSE)
  if (name == "identifiability") {
    decomposition <- attr(result, "filter_decomposition")
    write.csv(
      decomposition,
      file.path(out, "filter_decomposition.csv"),
      row.names = FALSE
    )
  }
}
mrcs_stop_cluster()
