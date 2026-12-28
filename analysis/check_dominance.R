source("analysis/simulate.R")
source("analysis/projection.R")
source("analysis/compare_overlap.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
args <- commandArgs(trailingOnly = TRUE)
nrep <- if (length(args)) as.integer(args[1L]) else 1000L
cores <- if (length(args) > 1L) as.integer(args[2L]) else 4L
stopifnot(nrep > 1L, cores > 0L)
if (.Platform$OS.type == "windows") {
  cores <- 1L
}

design <- function(seed, share = NA_real_, strength = NA_real_) {
  a <- make_architecture(het_s = .4, strength_s = .6, bg_cor = .5, seed = seed)
  sx <- a$sX * exp(.85 * rnorm(a$p))
  sy <- a$sY * exp(.85 * rnorm(a$p)) / 2
  err <- rnorm(a$p, sd = sqrt(2))
  if (is.finite(share)) {
    k <- which.max(abs(a$gamma))
    rest <- setdiff(which(abs(a$gamma / sx + err) > 4.42), k)
    sx[k] <- abs(a$gamma[k]) / strength
    sy[k] <- abs(a$gamma[k]) *
      sqrt((1 / share - 1) / sum((a$gamma[rest] / sy[rest])^2))
    I <- sort(c(rest, k))
  } else {
    I <- which(abs(a$gamma / sx + err) > 4.42)
    k <- I[which.max((a$gamma[I] / sy[I])^2)]
  }
  mass <- (a$gamma[I] / sy[I])^2
  p <- mass[match(k, I)] / sum(mass)
  if (is.finite(share)) {
    stopifnot(abs(share - p) < 1e-10)
  }
  if (seed == 9300043L) {
    stopifnot(length(I) == 317L, abs(p - .905602545455918) < 1e-12)
  }
  list(
    gamma = a$gamma[I],
    Gamma = a$Gamma[I],
    sx = sx[I],
    sy = sy[I],
    k = match(k, I),
    share = p,
    strength = abs(a$gamma[k] / sx[k]),
    theta = sum(mass * a$beta_j[I]) / sum(mass)
  )
}

compare <- function(d, rho, seed, B, add_profile = FALSE) {
  n <- length(d$gamma)
  t0 <- d$gamma / d$sx
  left <- pnorm((-4.42 - t0) / sqrt(2))
  right <- pnorm((t0 - 4.42) / sqrt(2))
  theta <- d$theta
  contains <- function(s) any(s[, 1] <= theta & theta <= s[, 2])
  width <- function(s) sum(s[, 2] - s[, 1])
  z <- qnorm(.975)
  set.seed(seed)
  draws <- replicate(B, {
    u <- runif(n, max = left + right)
    low <- u < left
    t <- numeric(n)
    t[low] <- qnorm(u[low])
    t[!low] <- qnorm(u[!low] - left[!low], lower.tail = FALSE)
    e0 <- rnorm(n)
    ex <- (t + e0) / sqrt(2)
    noise <- (t - e0) / sqrt(2)
    x <- d$gamma + d$sx * ex
    y <- d$Gamma + d$sy * (rho * ex + sqrt(1 - rho^2) * rnorm(n))
    cx <- rnorm(200)
    cy <- rho * cx + sqrt(1 - rho^2) * rnorm(200)
    cal <- control_correlation(cx, cy)
    f <- fit_projection(
      x,
      y,
      d$sx,
      d$sy,
      noise = noise,
      rho = cal$rho,
      rho_se = cal$rho_se
    )
    stopifnot(length(f$selected) == n, is.finite(f$beta))
    ci <- control_range(cx, cy)
    finite <- finite_overlap_set(
      x,
      y,
      d$sx,
      d$sy,
      noise,
      ci,
      .01,
      auxiliary = rnorm(n)
    )
    relaxed <- relaxed_intervals(f, z)
    cc <- list(
      brivw = f$brivw,
      rms = f$rms,
      no_gate = relaxed$no_gate,
      plain = relaxed$plain,
      hybrid = f$hybrid,
      finite = finite,
      score = f$score,
      moment = f$moment
    )
    hit <- vapply(cc, contains, logical(1))
    widths <- vapply(cc, width, numeric(1))
    extra <- NULL
    if (add_profile) {
      P <- profile_components(x, y, d$sx, d$sy, cal$rho, cal$rho_se)
      extra <- setNames(P, paste0("pc_", names(P)))
    }
    c(
      extra,
      hit,
      use = f$leading_used,
      correct_leader = isTRUE(f$leader == d$k),
      gain = hit[["hybrid"]] && !hit[["rms"]],
      loss = !hit[["hybrid"]] && hit[["rms"]],
      setNames(is.infinite(widths), paste0("unbounded_", names(widths))),
      setNames(widths, paste0("width_", names(widths)))
    )
  })
  stopifnot(!anyNA(draws))
  if (add_profile) {
    pc <- startsWith(rownames(draws), "pc_")
    P <- t(draws[pc, , drop = FALSE])
    colnames(P) <- sub("^pc_", "", colnames(P))
    draws <- draws[!pc, , drop = FALSE]
    draws <- add_profile_checks(draws, P, theta)
  }
  w <- startsWith(rownames(draws), "width_")
  av <- rowMeans(draws[!w, , drop = FALSE])
  wd <- draws[w, , drop = FALSE]
  med <- apply(wd, 1, median)
  top <- apply(wd, 1, quantile, probs = .95, names = FALSE)
  names(med) <- paste0("median_", names(med))
  names(top) <- paste0("p95_", names(top))
  data.frame(
    nrep = B,
    selected = n,
    theta = theta,
    share = d$share,
    strength = d$strength,
    rho = rho,
    as.list(c(av, med, top)),
    check.names = FALSE
  )
}

if (sys.nframe() == 0L) {
  ref <- compare(design(9300043L), .5, 11500043L, 10L * nrep)
  write.csv(ref, "data/dominance_fixed.csv", row.names = FALSE)
  print(t(ref))
  cases <- data.frame(
    share = c(.50, .60, .90, .98, .90, .90, .90, .90),
    strength = c(14, 14, 14, 14, 3, 7, 14, 14),
    rho = c(.5, .5, .5, .5, .5, .5, -.3, 0)
  )
  one <- function(j) {
    rows <- lapply(seq_len(nrow(cases)), function(i) {
      d <- design(11600000L + j, cases$share[i], cases$strength[i])
      data.frame(
        background = j,
        scenario = i,
        compare(d, cases$rho[i], 11700000L + j, nrep)
      )
    })
    do.call(rbind, rows)
  }
  out <- parallel::mclapply(
    seq_len(24),
    one,
    mc.cores = cores,
    mc.set.seed = FALSE
  )
  stopifnot(all(vapply(out, is.data.frame, logical(1))))
  out <- do.call(rbind, out)
  stopifnot(max(abs(out$hybrid - out$rms - out$gain + out$loss)) < 1e-10)
  write.csv(out, "data/dominance_grid.csv", row.names = FALSE)
  print(aggregate(
    out[grep(
      "^(use|brivw|rms|hybrid|no_gate|finite|unbounded_.*)$",
      names(out)
    )],
    list(out$scenario),
    mean
  ))
  print(aggregate(
    out[startsWith(names(out), "median_width")],
    list(out$scenario),
    median
  ))
}
