## make_tables.R
## Turn the driver data.frames into LaTeX table bodies matching the manuscript.
## These emit the tabular rows only; paste into the \begin{table} shells in the
## .tex files, or \input the produced .tex fragments.

fmt <- function(x, d = 3) ifelse(is.na(x), "\\textit{pend.}", formatC(x, format = "f", digits = d))
sgn <- function(x, d = 3) ifelse(is.na(x), "\\textit{pend.}",
                                 sprintf("%s%s", ifelse(x >= 0, "+", "-"),
                                         formatC(abs(x), format = "f", digits = d)))

## Table 2 body (directional scenarios). `df` from run_directional().
latex_directional <- function(df, file = NULL) {
  order_m <- c("IVW","dIVW","MR-RAPS","RIVW","MRCS")
  scn <- unique(df$scenario)
  lines <- c()
  for (s in scn) {
    sub <- df[df$scenario == s, ]
    sub <- sub[match(order_m, sub$method), ]
    best <- which.min(sub$rmse)
    for (k in seq_len(nrow(sub))) {
      r <- sub[k, ]
      rmse_str <- fmt(r$rmse)
      if (!is.na(r$rmse) && k == best) rmse_str <- sprintf("\\textbf{%s}", rmse_str)
      first <- if (k == 1) sprintf("\\multirow{%d}{*}{%s}", nrow(sub), s) else ""
      lines <- c(lines, sprintf(" %s & %-7s & %s & %s & %s & %s \\\\",
                                first, r$method, sgn(r$bias), fmt(r$emp_sd, 3),
                                fmt(r$coverage, 2), rmse_str))
    }
    lines <- c(lines, "\\midrule")
  }
  out <- paste(lines, collapse = "\n")
  if (!is.null(file)) writeLines(out, file)
  out
}

## Table 4 body (winner's curse). `df` from run_winners().
latex_winners <- function(df, file = NULL) {
  cols <- c("IVW","dIVW","MR-RAPS","3-sample","RIVW","MRCS")
  lines <- apply(df, 1, function(r) {
    h2 <- as.numeric(r["h2"])
    vals <- sapply(cols, function(cn) sgn(as.numeric(r[cn]), 1))
    vals["RIVW"] <- sprintf("\\textbf{%s}", vals["RIVW"])
    sprintf("$%.1e$ & %.2f & %s \\\\", h2, as.numeric(r["WC"]),
            paste(vals, collapse = " & "))
  })
  out <- paste(lines, collapse = "\n")
  if (!is.null(file)) writeLines(out, file)
  out
}

## Coverage table body. `df` from run_coverage().
latex_coverage <- function(df, file = NULL) {
  lines <- c()
  for (s in unique(df$scenario)) {
    sub <- df[df$scenario == s, ]
    for (k in seq_len(nrow(sub))) {
      first <- if (k == 1) s else ""
      lines <- c(lines, sprintf(" %-13s & %-18s & %s & %s \\\\",
                                first, sub$interval[k],
                                fmt(sub$coverage[k], 2), fmt(sub$mean_width[k], 2)))
    }
    lines <- c(lines, "\\midrule")
  }
  out <- paste(lines, collapse = "\n")
  if (!is.null(file)) writeLines(out, file)
  out
}

## Generic csv dump for the remaining tables (filter, eta, identifiability, power).
dump_csv <- function(df, file) { utils::write.csv(df, file, row.names = FALSE); invisible(df) }
