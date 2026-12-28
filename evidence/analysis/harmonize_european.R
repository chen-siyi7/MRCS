dest <- "evidence/data/european"
cases <- read.csv(file.path(dest, "design.csv"))
stopifnot(requireNamespace("TwoSampleMR", quietly = TRUE))

format_summary <- function(assoc, type, label, id) {
  assoc$trait <- label
  assoc$id <- id
  TwoSampleMR::format_data(
    assoc,
    type = type,
    phenotype_col = "trait",
    id_col = "id",
    pval_col = "pval",
    chr_col = "chr",
    pos_col = "pos"
  )
}

status <- lapply(seq_len(nrow(cases)), function(i) {
  case <- cases[i, ]
  read <- function(stage) {
    read.csv(file.path(dest, paste0(case$case, "_", stage, ".csv")))
  }
  d <- read("discovery")
  x <- read("exposure")
  y <- read("outcome")
  counts <- read("counts")
  stopifnot(
    !anyDuplicated(d$SNP),
    !anyDuplicated(x$SNP),
    !anyDuplicated(y$SNP),
    all(c(x$SNP, y$SNP) %in% d$SNP),
    all(d$pval < 1e-5),
    all(x$pos == d$pos_grch37[match(x$SNP, d$SNP)]),
    all(y$pos == d$pos_grch38[match(y$SNP, d$SNP)]),
    nrow(d) == counts$discovered,
    nrow(x) == counts$exposure_available,
    nrow(y) == counts$outcome_available
  )
  h <- TwoSampleMR::harmonise_data(
    format_summary(x, "exposure", case$exposure, case$exposure_id),
    format_summary(y, "outcome", case$outcome, case$outcome_id),
    action = 2
  )
  h <- h[h$mr_keep %in% TRUE, , drop = FALSE]
  h <- h[order(h$SNP, method = "radix"), , drop = FALSE]
  h$pval.discovery <- d$pval[match(h$SNP, d$SNP)]
  stopifnot(
    nrow(h) > 0L,
    !anyDuplicated(h$SNP),
    !anyNA(h$pval.discovery),
    all(h$id.exposure == case$exposure_id),
    all(h$id.outcome == case$outcome_id),
    all(h$effect_allele.exposure == h$effect_allele.outcome),
    all(h$other_allele.exposure == h$other_allele.outcome),
    all(is.finite(c(
      h$beta.exposure,
      h$beta.outcome,
      h$se.exposure,
      h$se.outcome
    ))),
    all(c(h$se.exposure, h$se.outcome) > 0)
  )
  write.csv(
    h,
    file.path(dest, paste0(case$case, "_harmonized.csv")),
    row.names = FALSE
  )
  cbind(case = case$case, counts, harmonized = nrow(h), status = "complete")
})
status <- do.call(rbind, status)
print(status, row.names = FALSE)
write.csv(status, file.path(dest, "extraction_status.csv"), row.names = FALSE)
