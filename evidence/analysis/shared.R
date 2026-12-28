source("analysis/projection.R")
legacy <- new.env()
for (file in c("se_bootstrap.R", "estimators.R")) {
  source(file.path("analysis/archive", file), local = legacy)
}

RNGkind("Mersenne-Twister", "Inversion", "Rejection")

shared_selection_fits <- function(x, y, sx, sy, lambda = 4.42, eta = 1) {
  rr <- legacy$rerandomize(x, sx, lambda, eta)
  projection <- fit_projection(
    x,
    y,
    sx,
    sy,
    lambda,
    eta,
    noise = rr$Tstat - x / sx
  )
  stopifnot(identical(projection$selected, which(rr$sel)))
  mixture <- legacy$mrcs(x, y, sx, sy, lambda, eta, kappa = 3, rr = rr)

  filtered <- if (!is.null(mixture$filt)) {
    which(mixture$filt)
  } else {
    eligible <- which(rr$sel & rr$v_rb > 0)
    eligible[abs(rr$gamma_rb[eligible]) / sqrt(rr$v_rb[eligible]) > 3]
  }
  on_filtered <- NA_real_
  if (length(filtered) > 0L) {
    w <- sy[filtered]^-2
    g <- rr$gamma_rb[filtered]
    den <- max(sum(w * (g^2 - rr$v_rb[filtered])), 0.05 * sum(w * g^2))
    on_filtered <- sum(w * g * y[filtered]) / den
  }
  list(
    projection = projection,
    mixture = mixture,
    rerandomized = rr,
    filtered = filtered,
    on_filtered = on_filtered
  )
}

segment_covers <- function(interval, value) {
  any(interval[, 1L] <= value & value <= interval[, 2L])
}
