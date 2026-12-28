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
targets <- read.csv(design)$case
checks <- lapply(targets, function(case) {
  h <- read.csv(file.path(input, paste0(case, "_harmonized.csv")))
  set.seed(1)
  first <- with(
    h,
    shared_selection_fits(beta.exposure, beta.outcome, se.exposure, se.outcome)
  )
  rows <- lapply(first$projection$selected, function(omit) {
    d <- h[-omit, ]
    rr <- lapply(first$rerandomized, function(x) x[-omit])
    full <- with(
      d,
      legacy$rivw(
        beta.exposure,
        beta.outcome,
        se.exposure,
        se.outcome,
        4.42,
        rr = rr
      )
    )
    mixture <- with(
      d,
      legacy$mrcs(
        beta.exposure,
        beta.outcome,
        se.exposure,
        se.outcome,
        4.42,
        rr = rr
      )
    )
    rr$sel <- mixture$filt
    filtered <- with(
      d,
      legacy$rivw(
        beta.exposure,
        beta.outcome,
        se.exposure,
        se.outcome,
        4.42,
        rr = rr
      )
    )
    data.frame(
      case = case,
      omitted_SNP = h$SNP[omit],
      rivw = full$beta,
      rivw_filtered = filtered$beta,
      mrcs = mixture$beta,
      mixture_difference = mixture$beta - filtered$beta
    )
  })
  do.call(rbind, rows)
})
checks <- do.call(rbind, checks)
write.csv(
  checks,
  file.path(output, "application_leave_one_out.csv"),
  row.names = FALSE
)
print(aggregate(mixture_difference ~ case, checks, range))
