if (
  !requireNamespace("ieugwasr", quietly = TRUE) ||
    !nzchar(ieugwasr::get_opengwas_jwt())
) {
  stop("OpenGWAS authentication is required.", call. = FALSE)
}
stopifnot(requireNamespace("TwoSampleMR", quietly = TRUE))
options(ieugwasr_api = "https://api.opengwas.io/api/")
cases <- read.csv("evidence/data/application_design.csv")
needed <- unique(c(cases$discovery_id, cases$exposure_id, cases$outcome_id))
dest <- "evidence/data/opengwas"
dir.create(dest, showWarnings = FALSE)
meta <- ieugwasr::gwasinfo(needed)
stopifnot(is.data.frame(meta), all(needed %in% meta$id))
write.csv(meta, file.path(dest, "study_metadata.csv"), row.names = FALSE)
writeLines(
  c(
    paste("UTC retrieval:", format(Sys.time(), tz = "UTC", usetz = TRUE)),
    "Discovery p < 1e-5; EUR reference r2 = 0.001 within 10,000 kb.",
    "Exact SNPs only in estimation GWAS; allele harmonization action 2.",
    capture.output(sessionInfo())
  ),
  file.path(dest, "extraction_settings.txt")
)

status <- vector("list", nrow(cases))
for (i in seq_len(nrow(cases))) {
  case <- cases[i, ]
  message("Retrieving independent samples for ", case$label)
  result <- tryCatch(
    {
      discoveries <- ieugwasr::tophits(
        case$discovery_id,
        pval = 1e-5,
        clump = 1,
        r2 = 0.001,
        kb = 10000,
        pop = "EUR",
        force_server = TRUE
      )
      stopifnot(
        is.data.frame(discoveries),
        nrow(discoveries) > 0L,
        all(discoveries$id == case$discovery_id)
      )
      write.csv(
        discoveries,
        file.path(dest, paste0(case$case, "_discovery.csv")),
        row.names = FALSE
      )
      snps <- sort(unique(discoveries$rsid))
      x <- TwoSampleMR::extract_outcome_data(
        snps,
        case$exposure_id,
        proxies = FALSE
      )
      y <- TwoSampleMR::extract_outcome_data(
        snps,
        case$outcome_id,
        proxies = FALSE
      )
      stopifnot(is.data.frame(x), is.data.frame(y), nrow(x) > 0L, nrow(y) > 0L)

      unique_rows <- function(d) {
        d[
          !duplicated(d$SNP) & !duplicated(d$SNP, fromLast = TRUE),
          ,
          drop = FALSE
        ]
      }
      x_exposure <- TwoSampleMR::convert_outcome_to_exposure(unique_rows(x))
      h <- TwoSampleMR::harmonise_data(x_exposure, unique_rows(y), action = 2)
      h <- h[h$mr_keep %in% TRUE, , drop = FALSE]
      h <- h[order(h$SNP), , drop = FALSE]
      h$pval.discovery <- discoveries$p[match(h$SNP, discoveries$rsid)]
      stopifnot(
        nrow(h) > 0L,
        !anyDuplicated(h$SNP),
        !anyNA(h$pval.discovery),
        all(h$id.exposure == case$exposure_id),
        all(h$id.outcome == case$outcome_id),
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
      data.frame(
        case = case$case,
        discovered = length(snps),
        exposure_available = length(unique(x$SNP)),
        outcome_available = length(unique(y$SNP)),
        harmonized = nrow(h),
        status = "complete"
      )
    },
    error = function(e) {
      detail <- gsub(
        ieugwasr::get_opengwas_jwt(),
        "[credential]",
        conditionMessage(e),
        fixed = TRUE
      )
      data.frame(
        case = case$case,
        discovered = NA_integer_,
        exposure_available = NA_integer_,
        outcome_available = NA_integer_,
        harmonized = NA_integer_,
        status = detail
      )
    }
  )
  status[[i]] <- result
  print(result, row.names = FALSE)
  write.csv(
    do.call(rbind, status[seq_len(i)]),
    file.path(dest, "extraction_status.csv"),
    row.names = FALSE
  )
}
if (!all(vapply(status, function(row) row$status == "complete", logical(1)))) {
  stop("One or more applications could not be harmonized.", call. = FALSE)
}
