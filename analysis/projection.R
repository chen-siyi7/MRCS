exposure_moments <- function(x, sx, lambda, eta) {
  lower <- (-lambda - x / sx) / eta
  upper <- (lambda - x / sx) / eta
  log_left <- pnorm(lower, log.p = TRUE)
  log_right <- pnorm(upper, lower.tail = FALSE, log.p = TRUE)
  log_prob <- pmax(log_left, log_right) + log1p(exp(-abs(log_left - log_right)))
  right <- exp(dnorm(upper, log = TRUE) - log_prob)
  left <- exp(dnorm(lower, log = TRUE) - log_prob)
  m1 <- right - left
  m2 <- 1 + upper * right - lower * left
  m3 <- 2 * m1 + upper^2 * right - lower^2 * left
  m4 <- 3 * m2 + upper^3 * right - lower^3 * left

  scale <- sx / eta
  ini_variance <- sx^2 + scale^2
  raw1 <- x - scale * m1
  raw2 <- x^2 - 2 * x * scale * m1 + scale^2 * m2
  raw3 <- x^3 - 3 * x^2 * scale * m1 + 3 * x * scale^2 * m2 - scale^3 * m3
  raw4 <- x^4 -
    4 * x^3 * scale * m1 +
    6 * x^2 * scale^2 * m2 -
    4 * x * scale^3 * m3 +
    scale^4 * m4
  list(
    h1 = raw1,
    h2 = raw2 - ini_variance,
    h3 = raw3 - 3 * ini_variance * raw1,
    h4 = raw4 - 6 * ini_variance * raw2 + 3 * ini_variance^2
  )
}

score_set <- function(a, b, z) {
  term_scales <- c(max(abs(a)), max(abs(b)))
  term_scales[term_scales == 0] <- 1
  a <- a / term_scales[1L]
  b <- b / term_scales[2L]
  slope_scale <- term_scales[1L] / term_scales[2L]
  total_a <- sum(a)
  total_b <- sum(b)
  coefficient <- c(
    total_b^2 - z^2 * sum(b^2),
    2 * (z^2 * sum(a * b) - total_a * total_b),
    total_a^2 - z^2 * sum(a^2)
  )
  scale <- max(abs(coefficient))
  if (scale == 0) {
    return(matrix(c(-Inf, Inf), ncol = 2))
  }
  coef <- coefficient / scale
  tol <- 64 * .Machine$double.eps
  if (abs(coef[1]) <= tol) {
    if (abs(coef[2]) <= tol) {
      if (coef[3] <= tol) {
        return(matrix(c(-Inf, Inf), ncol = 2))
      }
      return(matrix(numeric(), ncol = 2))
    }
    root <- (-coef[3] / coef[2]) * slope_scale
    return(matrix(if (coef[2] > 0) c(-Inf, root) else c(root, Inf), ncol = 2))
  }
  discriminant <- coef[2]^2 - 4 * coef[1] * coef[3]
  if (discriminant < -tol) {
    if (coef[1] < 0) {
      return(matrix(c(-Inf, Inf), ncol = 2))
    }
    return(matrix(numeric(), ncol = 2))
  }
  offset <- sqrt(max(discriminant, 0))
  if (offset == 0) {
    roots <- rep(-coef[2] / (2 * coef[1]), 2L)
  } else {
    direction <- if (coef[2] < 0) -1 else 1
    q <- -(coef[2] + direction * offset) / 2
    roots <- sort(c(q / coef[1], coef[3] / q))
  }
  roots <- roots * slope_scale
  if (coef[1] > 0) {
    return(matrix(roots, ncol = 2))
  }
  if (offset == 0) {
    return(matrix(c(-Inf, Inf), ncol = 2))
  }
  rbind(c(-Inf, roots[1]), c(roots[2], Inf))
}

finite_projection_set <- function(
  x_ini,
  y,
  v_ini,
  sy,
  level = 0.95,
  method = c("tightened", "original")
) {
  method <- match.arg(method)
  n <- length(x_ini)
  stopifnot(
    n > 0,
    n == length(y),
    n == length(v_ini),
    n == length(sy),
    all(is.finite(x_ini)),
    all(is.finite(y)),
    all(is.finite(v_ini) & v_ini > 0),
    all(is.finite(sy) & sy > 0),
    length(level) == 1L,
    is.finite(level),
    level > 0,
    level < 1
  )
  x <- x_ini / sy
  y <- y / sy
  ell <- v_ini / sy^2
  alpha_tail <- (1 - level) / 6
  h <- -log(alpha_tail)
  z <- qnorm(alpha_tail, lower.tail = FALSE)
  total <- sum(x^2 - ell)
  ell_max <- max(ell)
  ell_sum_sq <- sum(ell^2)
  trace_term <- h * ell_sum_sq
  scale_term <- h * ell_max
  uninformative <- matrix(c(-Inf, Inf), ncol = 2)

  discriminant <- trace_term + 2 * scale_term * total + 4 * scale_term^2
  if (!is.finite(discriminant) || discriminant < 0) {
    return(uninformative)
  }
  radius <- 2 * sqrt(discriminant)
  upper <- total + 4 * scale_term + radius
  lower <- if (total < 0) max(0, total + 4 * scale_term - radius) else 0
  if (total > 2 * (scale_term + sqrt(trace_term))) {
    lower <- max(
      0,
      total + 2 * scale_term - 2 * sqrt(trace_term + 2 * scale_term * total)
    )
  }
  if (!is.finite(upper) || upper <= 0 || lower > upper) {
    return(uninformative)
  }

  trim <- 0
  if (method == "tightened" && ell_max > 0) {
    tilt_scale <- c(.5, .75, 1, 1.5, 2, 4)
    positive <- sqrt(h) /
      (sqrt(ell_sum_sq + 2 * ell_max * lower) +
        2 * ell_max * sqrt(h))
    positive <- pmin(positive * tilt_scale, .49 / ell_max)
    negative <- sqrt(h / (ell_sum_sq + 2 * ell_max * upper)) * tilt_scale
    centre_mgf <- function(tilts) {
      scaled <- outer(tilts, ell)
      rowSums(-scaled - log1p(-2 * scaled) / 2)
    }
    improved_lower <- max(
      lower,
      (1 - 2 * ell_max * positive) *
        (total - (h + centre_mgf(positive)) / positive)
    )
    improved_upper <- min(
      upper,
      (1 + 2 * ell_max * negative) *
        (total + (h + centre_mgf(-negative)) / negative)
    )
    if (
      is.finite(improved_lower) &&
        is.finite(improved_upper) &&
        improved_upper > 0 &&
        improved_lower <= improved_upper
    ) {
      lower <- improved_lower
      upper <- improved_upper
    }

    budget <- sqrt(2) * 2 * alpha_tail
    if (z * dnorm(z / 2) <= budget) {
      trim <- z
    } else {
      root <- uniroot(
        function(d) d * dnorm(z - d / 2) - budget,
        c(0, z),
        tol = 1e-12
      )$root
      trim <- max(0, root - 1e-11 * z)
    }
  }

  centre <- sum(x * y)
  numerator_se <- sqrt(sum(ell * y^2))
  if (!all(is.finite(c(centre, numerator_se)))) {
    return(uninformative)
  }
  inverse_root_min <- 1 / sqrt(upper)
  inverse_root_max <- if (lower == 0) Inf else 1 / sqrt(lower)

  quadratic_minimum <- function(offset, slope, lo, hi) {
    if (lo > hi || !is.finite(lo)) {
      return(Inf)
    }
    if (offset <= 0 && !is.finite(hi)) {
      return(-Inf)
    }
    vertex <- if (offset > 0) slope / (2 * offset) else hi
    root <- min(max(vertex, lo), hi)
    root * (offset * root - slope)
  }
  smallest <- function(value) {
    if (trim == 0 || numerator_se == 0) {
      return(quadratic_minimum(
        value - z * numerator_se,
        z,
        inverse_root_min,
        inverse_root_max
      ))
    }
    split <- 1 / numerator_se
    min(
      quadratic_minimum(
        value - (z - trim) * numerator_se,
        z,
        inverse_root_min,
        min(inverse_root_max, split)
      ),
      quadratic_minimum(
        value - z * numerator_se,
        z - trim,
        max(inverse_root_min, split),
        inverse_root_max
      )
    )
  }
  matrix(c(smallest(centre), -smallest(-centre)), ncol = 2)
}

control_correlation <- function(zx, zy) {
  m <- length(zx)
  stopifnot(
    m > 3L,
    length(zy) == m,
    all(is.finite(zx)),
    all(is.finite(zy)),
    sd(zx) > 0,
    sd(zy) > 0
  )
  r <- cor(zx, zy)
  stopifnot(abs(r) < 1)
  list(rho = r, rho_se = (1 - r^2) / sqrt(m - 3))
}

fit_projection <- function(
  x,
  y,
  sx,
  sy,
  lambda = 4.42,
  eta = 1,
  noise = NULL,
  level = 0.95,
  finite = FALSE,
  rho = 0,
  rho_se = 0
) {
  n <- length(x)
  stopifnot(
    n == length(y),
    n == length(sx),
    n == length(sy),
    all(is.finite(x)),
    all(is.finite(y)),
    all(is.finite(sx) & sx > 0),
    all(is.finite(sy) & sy > 0),
    length(lambda) == 1,
    is.finite(lambda),
    lambda >= 0,
    length(eta) == 1,
    is.finite(eta),
    eta > 0,
    length(level) == 1,
    is.finite(level),
    level > 0,
    level < 1,
    is.logical(finite),
    length(finite) == 1L,
    !is.na(finite)
  )
  stopifnot(
    length(rho) %in% c(1L, n),
    all(is.finite(rho) & abs(rho) < 1),
    length(rho_se) == 1L,
    is.finite(rho_se),
    rho_se >= 0,
    rho_se == 0 || length(rho) == 1L
  )
  adjusted <- rho_se > 0 || any(rho != 0)
  if (adjusted && finite) {
    stop(
      "Use finite_overlap_set() on the selected data for a common sampling correlation."
    )
  }
  if (is.null(noise)) {
    noise <- rnorm(n, sd = eta)
  }
  stopifnot(length(noise) == n, all(is.finite(noise)))
  selected <- which(abs(x / sx + noise) > lambda)
  if (!length(selected)) {
    score <- matrix(c(-Inf, Inf), ncol = 2)
    fit <- list(
      beta = NA_real_,
      selected = selected,
      score = score,
      moment = score,
      rms = score,
      rms_guarded = score,
      moment_ok = FALSE,
      rms_ok = FALSE,
      hybrid = score,
      leading_used = FALSE,
      leader = NA_integer_,
      wald_ready = FALSE
    )
    if (finite) {
      fit$finite <- score
    }
    return(fit)
  }

  sx <- sx[selected]
  sy <- sy[selected]
  y <- y[selected]
  finite_result <- NULL
  if (finite) {
    x_ini <- x[selected] - sx * noise[selected] / eta^2
    v_ini <- sx^2 * (1 + eta^-2)
    finite_result <- list(
      finite = finite_projection_set(x_ini, y, v_ini, sy, level)
    )
  }
  h <- exposure_moments(x[selected], sx, lambda, eta)
  w <- 1 / sy^2
  b <- w * h$h2

  corr <- if (length(rho) == 1L) rho else rho[selected]
  cxy <- corr * sy / sx
  R <- y - cxy * x[selected]
  tau2 <- sy^2 * (1 - corr^2)
  a <- if (adjusted) w * (R * h$h1 + cxy * h$h2) else w * y * h$h1

  D <- sum((sy / sx) * w * (h$h2 - x[selected] * h$h1))
  noise_se <- rho_se * D
  den <- sum(b)
  delta <- 0.05 * sum(w * h$h1^2)
  den_use <- max(den, delta)
  z <- qnorm((1 + level) / 2)

  score <- if (noise_se == 0) {
    score_set(a, b, z)
  } else {
    score_set(c(a, noise_se * c(1, -1) / sqrt(2)), c(b, 0, 0), z)
  }
  if (den_use <= 0) {
    return(c(
      list(
        beta = NA_real_,
        selected = selected,
        score = score,
        moment = score,
        rms = score,
        rms_guarded = score,
        moment_ok = FALSE,
        rms_ok = FALSE,
        hybrid = score,
        leading_used = FALSE,
        leader = NA_integer_,
        wald_ready = FALSE
      ),
      finite_result
    ))
  }
  theta <- sum(a) / den_use
  u <- a - theta * b
  slope <- theta - cxy
  target_mean_sq <- w^2 *
    ((R^2 - tau2) * h$h2 - 2 * slope * R * h$h3 + slope^2 * h$h4)
  K <- u^2 - target_mean_sq
  v_moment <- sum(K)

  v_rms <- sqrt(v_moment^2 + sum(K^2))
  ready <- length(selected) >= 3L && den > delta
  valid <- ready && nrow(score) == 1 && all(is.finite(score))
  moment_ok <- valid && is.finite(v_moment) && v_moment > 0
  rms_ok <- valid && is.finite(v_rms) && v_rms > 0
  interval <- function(variance) {
    matrix(theta + c(-1, 1) * z * sqrt(variance) / den_use, ncol = 2)
  }
  out <- list(
    beta = theta,
    selected = selected,
    den = den,
    floor_used = den < delta,
    wald_ready = ready,
    score = score,
    moment_ok = moment_ok,
    moment = if (moment_ok) interval(v_moment + noise_se^2) else score,
    rms_ok = rms_ok,
    rms = if (rms_ok) interval(v_rms + noise_se^2) else score,
    rms_guarded = if (moment_ok && rms_ok) {
      interval(v_rms + noise_se^2)
    } else {
      score
    },
    v_moment = v_moment,
    v_rms = v_rms,
    sensitivity_rho = if (length(rho) == 1L) D else NA_real_,
    variance_rho = noise_se^2
  )

  energy <- w * h$h1^2
  k <- which.max(energy)
  out$hybrid <- out$rms
  out$leading_used <- FALSE
  out$leader <- NA_integer_
  if (
    ready &&
      energy[k] > .5 * sum(energy) &&
      abs(h$h1[k]) > z * sx[k] * sqrt(1 + eta^-2)
  ) {
    u_x <- sx[k] * (y[k] - 2 * theta * x[selected[k]])
    u_y <- sy[k] * x[selected[k]]
    r <- if (length(corr) == 1L) corr else corr[k]
    lead <- w[k]^2 * ((u_x + r * u_y)^2 + (1 - r^2) * u_y^2)
    rest <- K[-k]
    v <- lead + sqrt(sum(rest)^2 + sum(rest^2)) + noise_se^2
    if (is.finite(v) && v > 0) {
      out$hybrid <- interval(v)
      out$leading_used <- TRUE
      out$leader <- selected[k]
    }
  }

  stabilized <- interval(sum(u^2))
  published <- if (den == 0) {
    matrix(NA_real_, nrow = 1L, ncol = 2L)
  } else if (den < delta) {
    root <- sum(a) / den
    matrix(
      root + c(-1, 1) * z * sqrt(sum((a - root * b)^2)) / abs(den),
      ncol = 2
    )
  } else {
    stabilized
  }

  out$brivw <- published
  if (adjusted) {
    return(out)
  }
  v_rb <- h$h1^2 - h$h2
  residual <- y - theta * h$h1
  s2 <- sy^2 + theta^2 * v_rb
  v_work <- max(sum(w^2 * h$h1^2 * s2), 0)
  v_sq <- max(sum(w^2 * v_rb * (residual^2 - s2)), 0)

  phi <- if (length(selected) > 1 && all(s2 > 0)) {
    max(sum(residual^2 / s2) / (length(selected) - 1), 1)
  } else {
    NA_real_
  }
  c(
    out,
    list(
      common = interval(v_work),
      squared = interval(v_work + v_sq),
      empirical = published,
      stabilized_empirical = stabilized,
      Q = interval(phi * sum(u^2))
    ),
    finite_result
  )
}

control_range <- function(zx, zy, error = .01) {
  stopifnot(
    length(zx) > 0,
    length(zx) == length(zy),
    all(is.finite(zx)),
    all(is.finite(zy)),
    length(error) == 1L,
    error > 0,
    error < 1
  )
  ss <- sum(zx^2)
  if (ss == 0) {
    return(c(-1, 1))
  }
  ci <- sum(zx * zy) /
    ss +
    c(-1, 1) * qnorm(error / 2, lower.tail = FALSE) / sqrt(ss)
  if (ci[1] > 1 || ci[2] < -1) {
    return(c(-1, 1))
  }
  c(max(-1, ci[1]), min(1, ci[2]))
}

finite_overlap_set <- function(
  x,
  y,
  sx,
  sy,
  noise,
  rho_range,
  range_error = 0,
  eta = 1,
  level = .95,
  auxiliary = NULL
) {
  n <- length(x)
  stopifnot(
    n > 0L,
    length(y) == n,
    length(sx) == n,
    length(sy) == n,
    length(noise) == n,
    all(is.finite(c(x, y, sx, sy, noise))),
    all(sx > 0),
    all(sy > 0),
    length(rho_range) %in% 1:2,
    all(is.finite(rho_range) & abs(rho_range) <= 1),
    length(range_error) == 1,
    range_error >= 0,
    length(level) == 1,
    level > 0,
    level + range_error < 1,
    length(eta) == 1,
    is.finite(eta),
    eta > 0
  )
  if (is.null(auxiliary)) {
    auxiliary <- rnorm(n)
  }
  stopifnot(length(auxiliary) == n, all(is.finite(auxiliary)))
  factor <- 1 + eta^-2
  V <- sx^2 * factor
  X <- x - sx * noise / eta^2 + sqrt(V) * auxiliary
  sets <- lapply(unique(rho_range), function(r) {
    Y <- y - r * sy * (noise / eta^2 + sqrt(factor) * auxiliary)
    adjusted_sy <- sy * sqrt(1 + r^2 * (1 + 2 / eta^2))
    finite_projection_set(X, Y, 2 * V, adjusted_sy, level + range_error)
  })
  ends <- do.call(rbind, sets)
  matrix(c(min(ends[, 1]), max(ends[, 2])), ncol = 2)
}
