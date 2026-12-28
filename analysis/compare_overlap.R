adjusted_comparison <- function(
  x,
  y,
  sx,
  sy,
  noise,
  theta,
  causal,
  rho,
  controls,
  original = NULL
) {
  fit <- function(r, se = 0) {
    fit_projection(x, y, sx, sy, noise = noise, rho = r, rho_se = se)
  }
  if (is.null(original)) {
    original <- fit(0)
  }
  known <- if (rho == 0) original else fit(rho)
  extern <- fit(controls$rho, controls$rho_se)
  plug <- fit(controls$rho)
  wrong <- fit(rho - .10)
  fits <- list(original, known, extern, plug, wrong)
  stopifnot(all(vapply(
    fits,
    function(f) {
      length(f$selected) == length(x) && is.finite(f$beta)
    },
    logical(1)
  )))
  sets <- list(
    brivw_known = known$brivw,
    brivw_estimated = extern$brivw,
    guarded = extern$rms_guarded,
    raw = original$moment,
    unadjusted_rms = original$rms,
    raw_score = original$score,
    known_moment = known$moment,
    known_rms = known$rms,
    known_score = known$score,
    estimated_moment = extern$moment,
    estimated_rms = extern$rms,
    estimated_score = extern$score,
    plugin_rms = plug$rms,
    misspecified_rms = wrong$rms
  )
  contains <- function(interval, b) any(interval[, 1] <= b & b <= interval[, 2])
  coverage <- vapply(sets, contains, logical(1), b = theta)
  widths <- vapply(sets, function(z) sum(z[, 2] - z[, 1]), numeric(1))
  names(widths) <- paste0("width_", names(sets))
  stopifnot(coverage["guarded"] >= coverage["estimated_moment"])
  c(
    coverage,
    widths,
    control_r = controls$rho,
    control_se = controls$rho_se,
    raw_error = original$beta - theta,
    known_error = known$beta - theta,
    estimated_error = extern$beta - theta,
    calibrated_minus_raw = unname(coverage["estimated_rms"] - coverage["raw"]),
    rms_minus_moment = unname(
      coverage["estimated_rms"] - coverage["estimated_moment"]
    ),
    se_gain = unname(coverage["estimated_rms"] - coverage["plugin_rms"]),
    known_rms_causal = contains(known$rms, causal),
    estimated_rms_causal = contains(extern$rms, causal),
    known_fallback = !known$rms_ok,
    estimated_fallback = !extern$rms_ok,
    guarded_fallback = !extern$moment_ok,
    estimated_unbounded = any(is.infinite(extern$rms)),
    floor_used = extern$floor_used
  )
}

relaxed_intervals <- function(f, z = qnorm(.975)) {
  no_gate <- f$rms
  plain <- f$moment
  if (f$wald_ready && is.finite(f$v_rms) && f$v_rms > 0) {
    no_gate <- matrix(
      f$beta + c(-1, 1) * z * sqrt(f$v_rms + f$variance_rho) / f$den,
      ncol = 2
    )
    if (is.finite(f$v_moment) && f$v_moment > 0) {
      plain <- matrix(
        f$beta + c(-1, 1) * z * sqrt(f$v_moment + f$variance_rho) / f$den,
        ncol = 2
      )
    }
  }
  list(plain = plain, no_gate = no_gate)
}
