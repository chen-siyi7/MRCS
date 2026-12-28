profile_cdf <- function(x, t, lambda = 4.42, eta = 1) {
  if (lambda == 0) {
    return(pnorm(x - t))
  }
  s <- sqrt(1 + eta^2)
  l <- (-lambda - t) / s
  r <- (t - lambda) / s
  mass <- pnorm(l) + pnorm(r)
  if (any(mass < 1e-10)) {
    stop("Selection probability too small for this implementation.")
  }
  f <- (pbivnorm::pbivnorm(x - t, l, 1 / s) +
    pbivnorm::pbivnorm(x - t, r, -1 / s)) /
    mass
  pmax(0, pmin(1, f))
}

profile_inverse <- function(v, p, lambda, eta, parameter = TRUE) {
  if (lambda == 0) {
    return(if (parameter) v - qnorm(p) else v + qnorm(p))
  }
  span <- lambda + 12 + abs(qnorm(p))
  lo <- v - span
  hi <- v + span
  for (i in seq_len(38)) {
    mid <- (lo + hi) / 2
    right <- if (parameter) {
      profile_cdf(v, mid, lambda, eta) > p
    } else {
      profile_cdf(mid, v, lambda, eta) < p
    }
    lo[right] <- mid[right]
    hi[!right] <- mid[!right]
  }
  (lo + hi) / 2
}

profile_quantiles <- local({
  last <- NULL
  function(a, lambda, eta) {
    if (lambda == 0) {
      return(function(t) t + qnorm(a))
    }
    key <- c(a, lambda, eta)
    if (!is.null(last) && identical(key, last$key)) {
      return(last$fun)
    }
    edge <- lambda + 10 * sqrt(1 + eta^2)
    knots <- seq(-edge, edge, length.out = ceiling(2 * edge / .005) + 1)
    qfun <- splinefun(knots, profile_inverse(knots, a, lambda, eta, FALSE))
    fun <- function(t) {
      keep <- abs(t) <= edge
      out <- t + qnorm(a)
      out[keep] <- qfun(t[keep])
      out
    }
    last <<- list(key = key, fun = fun)
    fun
  }
})

profile_tail <- function(t, other, a, lambda, eta, qfun) {
  ok <- is.finite(other) & abs(other - t) > 1e-12
  sgn <- sign(t[ok] - other[ok])
  u <- sgn * t[ok]
  v <- sgn * other[ok]
  p <- rep(a / 2, length(t))
  if (any(ok)) {
    l <- profile_cdf(qfun(v), u, lambda, eta)
    h <- profile_cdf(-qfun(-v), u, lambda, eta)
    p[ok] <- (a + pmax(0, pmin(h, a - l) - l)) / 2
  }
  p
}

profile_components <- function(
  x,
  y,
  sx,
  sy,
  rho = 0,
  rho_se = 0,
  lambda = 4.42,
  eta = 1
) {
  n <- length(x)

  x <- unname(x)
  y <- unname(y)
  sx <- unname(sx)
  sy <- unname(sy)
  rho_se <- unname(rho_se)
  r <- rep_len(unname(rho), n)
  e <- (sx / sy)^2
  k <- which.max(e)
  L <- e[k]
  share <- L / sum(e)

  h <- exposure_moments(x, sx, lambda, eta)
  R <- y - r * sy / sx * x
  cxy <- r * sy / sx
  w <- sy^-2 / L
  A <- w * (R * h$h1 + cxy * h$h2)
  D <- w * h$h2
  derivative <- w * sy / sx * (h$h2 - x * h$h1)

  K0 <- A^2 -
    w^2 * ((R^2 - sy^2 * (1 - r^2)) * h$h2 + 2 * cxy * R * h$h3 + cxy^2 * h$h4)
  K1 <- -2 * A * D + 2 * w^2 * (R * h$h3 + cxy * h$h4)
  K2 <- D^2 - w^2 * h$h4

  U <- cbind(K0, K1, K2)[-k, , drop = FALSE]
  M <- crossprod(U) + tcrossprod(colSums(U))
  c(
    share = share,
    k = k,
    x = x[k] / sx[k],
    A = sum(A[-k]),
    D = sum(D[-k]),
    R = R[k] / sx[k],
    C = cxy[k],
    scale = sy[k] / sx[k],
    vY = (1 - r[k]^2) / L,
    d = sum(derivative[-k]),
    se = rho_se,
    v0 = M[1, 1],
    v1 = 2 * M[1, 2],
    v2 = M[2, 2] + 2 * M[1, 3],
    v3 = 2 * M[2, 3],
    v4 = M[3, 3]
  )
}

profile_envelope <- function(
  P,
  lambda = 4.42,
  eta = 1,
  level = .95,
  grid = 96L,
  refine = 19L,
  paired = TRUE,
  extra = NULL,
  keep_arg = FALSE,
  check_total = FALSE
) {
  if (is.null(dim(P))) {
    P <- rbind(P)
  }
  stopifnot(grid >= 8, refine >= 1, level > .5, level < 1, lambda >= 0, eta > 0)
  ans <- cbind(rep(-Inf, nrow(P)), rep(Inf, nrow(P)))
  ok <- which(is.finite(rowSums(P)) & (check_total | P[, "D"] > 0))
  if (check_total && length(ok)) {
    xx <- P[ok, "x"]
    l0 <- profile_inverse(xx, (1 + level) / 2, lambda, eta)
    u0 <- profile_inverse(xx, (1 - level) / 2, lambda, eta)
    ok <- ok[P[ok, "D"] + pmax(l0, -u0, 0)^2 > 0]
  }
  if (!length(ok)) {
    return(ans)
  }
  a <- 1 - level
  qfun <- profile_quantiles(a, lambda, eta)
  pp <- as.data.frame(P[ok, , drop = FALSE])
  sol <- with(pp, {
    l <- profile_inverse(x, 1 - a / 2, lambda, eta)
    u <- profile_inverse(x, a / 2, lambda, eta)
    evaluate <- function(t) {
      den <- D + t^2
      b <- (A + R * t + C * t^2) / den
      rest <- sqrt(pmax(0, v0 + b * (v1 + b * (v2 + b * (v3 + b * v4)))))
      var <- rest + vY * t^2 + (se * (d + scale * t * (t - x)))^2
      p <- a / 2
      if (paired) {
        alt <- (R * D - (A - C * D) * t) / (A - C * D + R * t)
        p <- profile_tail(t, alt, a, lambda, eta, qfun)
      }
      zz <- qnorm(profile_cdf(x, t, lambda, eta))
      budget <- qnorm(p)^2 - zz^2
      half <- sqrt(pmax(0, budget) * var) / den
      half[budget < -1e-8] <- -Inf
      cbind(b - half, b + half)
    }
    low <- rep(Inf, length(x))
    high <- -low
    left <- right <- l
    update <- function(t) {
      vals <- evaluate(t)
      L <- vals[, 1] < low
      H <- vals[, 2] > high
      left[L] <<- t[L]
      right[H] <<- t[H]
      low[L] <<- vals[L, 1]
      high[H] <<- vals[H, 2]
      invisible(NULL)
    }

    step <- (u - l) / grid
    for (i in 0:grid) {
      update(l + (u - l) * (1 - cos(pi * i / grid)) / 2)
    }
    clamp <- function(t) {
      t[is.na(t)] <- 0
      pmax(l, pmin(u, t))
    }
    a0 <- A - C * D
    delta <- sqrt(pmax(0, a0^2 + R^2 * D))
    update(clamp(-a0 / R))
    update(clamp((delta - a0) / R))
    update(clamp((-delta - a0) / R))
    update(clamp(rep(0, length(x))))
    for (v in seq(-12, 12, by = .5)) {
      update(clamp((R * D - a0 * v) / (a0 + R * v)))
    }
    if (!is.null(extra)) {
      update(extra[ok, 1])
      update(extra[ok, 2])
    }
    step <- step * 2
    for (i in seq_len(refine)) {
      step <- step / 2
      old_l <- left
      old_r <- right
      update(pmax(l, old_l - step))
      update(pmin(u, old_l + step))
      update(pmax(l, old_r - step))
      update(pmin(u, old_r + step))
    }
    stopifnot(all(is.finite(low)), all(is.finite(high)), all(low <= high))
    cbind(low, high, left, right)
  })
  ans[ok, ] <- sol[, 1:2]
  if (keep_arg) {
    arg <- matrix(NA_real_, nrow(ans), 2)
    arg[ok, ] <- sol[, 3:4]
    attr(ans, "arg") <- arg
  }
  ans
}

profile_projection <- function(
  x,
  y,
  sx,
  sy,
  lambda = 4.42,
  eta = 1,
  noise = NULL,
  level = .95,
  rho = 0,
  rho_se = 0
) {
  if (is.null(noise)) {
    noise <- rnorm(length(x), sd = eta)
  }
  fit <- fit_projection(
    x,
    y,
    sx,
    sy,
    lambda,
    eta,
    noise,
    level,
    FALSE,
    rho,
    rho_se
  )
  I <- fit$selected
  fit$profile <- fit$profile_refined <- fit$hybrid
  fit$profile_index <- NA_integer_
  if (length(I) < 3L) {
    return(fit)
  }
  P <- profile_components(
    x[I],
    y[I],
    sx[I],
    sy[I],
    if (length(rho) == 1L) rho else rho[I],
    rho_se,
    lambda,
    eta
  )
  if (P["share"] > .5) {
    fit$profile_index <- I[P["k"]]
    fit$profile <- profile_envelope(P, lambda, eta, level)
    fit$profile_refined <- refine_profile(P, fit$profile, lambda, eta, level)
  }
  fit
}

refine_profile <- function(
  P,
  base = NULL,
  lambda = 4.42,
  eta = 1,
  level = .95,
  grid = 96L,
  refine = 19L,
  margin = 2,
  turn = TRUE
) {
  if (is.null(dim(P))) {
    P <- rbind(P)
  }
  if (is.null(base)) {
    ans <- profile_envelope(
      P,
      lambda,
      eta,
      level,
      grid,
      refine,
      check_total = TRUE
    )
  } else {
    ans <- base
    stopifnot(nrow(ans) == nrow(P), ncol(ans) == 2L)
    nonpos <- which(P[, "D"] <= 0)
    if (length(nonpos)) {
      ans[nonpos, ] <- profile_envelope(
        P[nonpos, , drop = FALSE],
        lambda,
        eta,
        level,
        grid,
        refine,
        check_total = TRUE
      )
    }
  }
  if (!turn) {
    return(ans)
  }
  add_turning_point(P, ans, lambda, eta, level, margin)
}

add_turning_point <- function(
  P,
  ans,
  lambda = 4.42,
  eta = 1,
  level = .95,
  margin = 2
) {
  stopifnot(margin >= 1)
  if (is.null(dim(P))) {
    P <- rbind(P)
  }
  ok <- which(is.finite(ans[, 1]) & is.finite(ans[, 2]))
  if (!length(ok)) {
    return(ans)
  }
  a <- 1 - level
  with(as.data.frame(P[ok, , drop = FALSE]), {
    h <- A - C * D
    disc <- h^2 + R^2 * D
    v <- -(h + sign(h) * sqrt(pmax(0, disc))) / R
    use <- is.finite(v) & disc > 0 & v^2 > margin * abs(D)
    v[!use] <- 1
    p <- profile_cdf(x, v, lambda, eta)
    use <- use & p >= a / 4 & p <= 1 - a / 4
    b <- C + R / (2 * v)
    rest <- sqrt(pmax(0, v0 + b * (v1 + b * (v2 + b * (v3 + b * v4)))))
    var <- rest + vY * v^2 + (se * (d + scale * v * (v - x)))^2
    hw <- qnorm(1 - a / 2) * sqrt(var) / (D + v^2)
    lo <- which(use & b < C)
    hi <- which(use & b > C)
    ans[ok[lo], 1] <- pmin(ans[ok[lo], 1], b[lo] - hw[lo])
    ans[ok[hi], 2] <- pmax(ans[ok[hi], 2], b[hi] + hw[hi])
    ans
  })
}
