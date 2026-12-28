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

block <- if (length(args) > 2L) as.integer(args[3]) else 1L
stopifnot(block %in% 1:4)
narch <- c(24L, 48L, 48L, 48L)[block]
offset <- c(0L, 200000L, 200000L, 200000L)[block]

one_architecture <- function(j) {
  a <- make_architecture(
    het_s = .4,
    strength_s = .6,
    bg_cor = .5,
    seed = 9100000L + offset + j
  )
  ux <- rnorm(a$p)
  uy <- rnorm(a$p)
  fixed_T <- rnorm(a$p, sd = sqrt(2))
  groups <- lapply(c(.60, .85), function(h) {
    sx <- a$sX * exp(h * ux)
    sy <- a$sY * exp(h * uy) / 2
    k <- a$gamma / sx
    I <- which(abs(k + fixed_T) > 4.42)
    left <- pnorm((-4.42 - k[I]) / sqrt(2))
    right <- pnorm((k[I] - 4.42) / sqrt(2))
    list(sx = sx, sy = sy, k = k, I = I, left = left, right = right)
  })
  cors <- c(-.3, 0, .5)

  if (block == 3L) {
    set.seed(9600000L + j)
    auxiliary <- matrix(rnorm(nrep * 1000L), nrow = 1000L)
  }
  set.seed(9200000L + offset + j)
  one <- function(i) {
    zx <- rnorm(a$p)
    zy <- rnorm(a$p)
    z <- rnorm(a$p)
    cx <- rnorm(200)
    cy <- rnorm(200)
    cal <- lapply(cors, function(r) {
      control_correlation(cx, r * cx + sqrt(1 - r^2) * cy)
    })
    one_group <- function(g) {
      evaluate <- function(I, x, noise, ez, innovations, which_corr) {
        sx <- g$sx[I]
        sy <- g$sy[I]
        theta <- beta_star_of(a$gamma[I], a$beta_j[I], 1 / sy^2, seq_along(I))
        stopifnot(is.finite(theta))
        if (block == 3L) {
          rho <- .5
          y <- a$Gamma[I] + sy * (rho * ez + sqrt(1 - rho^2) * innovations)
          ci <- control_range(cx, rho * cx + sqrt(1 - rho^2) * cy, .01)
          f <- fit_projection(
            x,
            y,
            sx,
            sy,
            noise = noise,
            rho = cal[[3]]$rho,
            rho_se = cal[[3]]$rho_se
          )
          A <- auxiliary[seq_along(I), i]
          finite <- finite_overlap_set(
            x,
            y,
            sx,
            sy,
            noise,
            ci,
            .01,
            auxiliary = A
          )
          known <- finite_overlap_set(x, y, sx, sy, noise, rho, auxiliary = A)
          cover <- function(z) any(z[, 1] <= theta & z[, 2] >= theta)
          width <- function(z) sum(z[, 2] - z[, 1])
          share <- (a$gamma[I] / sy)^2
          return(matrix(
            c(
              cover(f$rms),
              cover(known),
              cover(finite),
              any(is.infinite(known)),
              any(is.infinite(finite)),
              any(is.infinite(f$rms)),
              max(share) / sum(share),
              ci[1] <= rho && ci[2] >= rho,
              width(f$rms),
              width(known),
              width(finite)
            ),
            nrow = 1,
            dimnames = list(
              NULL,
              c(
                "rms",
                "known",
                "finite",
                "known_unbounded",
                "finite_unbounded",
                "rms_unbounded",
                "largest_share",
                "ci_cover",
                "width_rms",
                "width_known",
                "width_finite"
              )
            )
          ))
        }
        do.call(
          rbind,
          lapply(which_corr, function(k) {
            rho <- cors[k]
            y <- a$Gamma[I] + sy * (rho * ez + sqrt(1 - rho^2) * innovations)
            if (block == 4L) {
              f <- fit_projection(
                x,
                y,
                sx,
                sy,
                noise = noise,
                rho = cal[[k]]$rho,
                rho_se = cal[[k]]$rho_se
              )
              stopifnot(length(f$selected) == length(I))
              cover <- function(s) any(s[, 1] <= theta & theta <= s[, 2])
              width <- function(s) sum(s[, 2] - s[, 1])
              relaxed <- relaxed_intervals(f)
              return(c(
                plain = cover(relaxed$plain),
                no_gate = cover(relaxed$no_gate),
                plain_unbounded = any(is.infinite(relaxed$plain)),
                no_gate_unbounded = any(is.infinite(relaxed$no_gate)),
                brivw_unbounded = any(is.infinite(f$brivw)),
                width_plain = width(relaxed$plain),
                width_no_gate = width(relaxed$no_gate),
                rms = cover(f$rms),
                brivw = cover(f$brivw),
                score = cover(f$score),
                hybrid = cover(f$hybrid),
                use = f$leading_used,
                gain = cover(f$hybrid) && !cover(f$rms),
                loss = !cover(f$hybrid) && cover(f$rms),
                rms_unbounded = any(is.infinite(f$rms)),
                hybrid_unbounded = any(is.infinite(f$hybrid)),
                width_rms = width(f$rms),
                width_brivw = width(f$brivw),
                width_score = width(f$score),
                width_hybrid = width(f$hybrid)
              ))
            }
            adjusted_comparison(
              x,
              y,
              sx,
              sy,
              noise,
              theta,
              theta,
              rho,
              cal[[k]]
            )
          })
        )
      }
      I <- which(abs(g$k + zx + z) > 4.42)
      random <- evaluate(
        I,
        a$gamma[I] + g$sx[I] * zx[I],
        z[I],
        zx[I],
        zy[I],
        1:3
      )

      I <- g$I
      n <- length(I)
      u <- runif(n, max = g$left + g$right)
      lower <- u < g$left
      t <- numeric(n)
      t[lower] <- qnorm(u[lower])
      t[!lower] <- qnorm(u[!lower] - g$left[!lower], lower.tail = FALSE)
      init <- rnorm(n)
      e <- (t + init) / sqrt(2)
      noise <- (t - init) / sqrt(2)
      fixed <- evaluate(I, a$gamma[I] + g$sx[I] * e, noise, e, rnorm(n), 3L)
      rbind(random, fixed)
    }
    do.call(rbind, lapply(groups, one_group))
  }
  arr <- simplify2array(lapply(seq_len(nrep), one))
  stopifnot(!anyNA(arr))
  wd <- startsWith(dimnames(arr)[[2]], "width_")
  avg <- apply(arr[, !wd, , drop = FALSE], 1:2, mean)
  med <- apply(arr[, wd, , drop = FALSE], 1:2, median)
  colnames(med) <- paste0("median_", colnames(med))
  if (block == 3L) {
    return(data.frame(
      architecture = j,
      log_sd = rep(c(.60, .85), each = 2),
      selection = rep(c("random", "fixed"), 2),
      rho = .5,
      nrep = nrep,
      avg,
      med
    ))
  }
  data.frame(
    architecture = j,
    log_sd = rep(c(.60, .85), each = 4),
    selection = rep(c(rep("random", 3), "fixed"), 2),
    rho = rep(c(cors, .5), 2),
    nrep = nrep,
    avg,
    med
  )
}
cells <- parallel::mclapply(
  seq_len(narch),
  one_architecture,
  mc.cores = cores,
  mc.set.seed = FALSE
)
stopifnot(all(vapply(cells, is.data.frame, logical(1))))
x <- do.call(rbind, cells)
if (block == 3L && nrep == 1000L) {
  reference <- subset(read.csv("data/joint_confirmation.csv"), rho == .5)
  stopifnot(
    all(x$architecture == reference$architecture),
    all(x$selection == reference$selection),
    max(abs(x$rms - reference$estimated_rms)) < 1e-10,
    max(abs(x$rms_unbounded - reference$estimated_unbounded)) < 1e-10
  )
}
if (block == 4L && nrep == 1000L) {
  ref <- read.csv("data/joint_confirmation.csv")
  stopifnot(all(
    x$architecture == ref$architecture &
      x$log_sd == ref$log_sd &
      x$selection == ref$selection &
      x$rho == ref$rho
  ))
  for (k in c(
    "rms",
    "brivw",
    "score",
    "rms_unbounded",
    "median_width_rms",
    "median_width_brivw",
    "median_width_score"
  )) {
    old <- switch(
      k,
      rms = "estimated_rms",
      brivw = "brivw_estimated",
      score = "estimated_score",
      rms_unbounded = "estimated_unbounded",
      median_width_rms = "median_width_estimated_rms",
      median_width_brivw = "median_width_brivw_estimated",
      median_width_score = "median_width_estimated_score"
    )
    stopifnot(isTRUE(all.equal(x[[k]], ref[[old]], tolerance = 1e-10)))
  }
  stopifnot(max(abs(x$hybrid - x$rms - x$gain + x$loss)) < 1e-10)
}
write.csv(
  x,
  c(
    "data/joint_checks.csv",
    "data/joint_confirmation.csv",
    "data/finite_overlap.csv",
    "data/dominance_replay.csv"
  )[block],
  row.names = FALSE
)
by <- x[c("selection", "log_sd", "rho")]
wd <- startsWith(names(x), "median_width_")
print(aggregate(x[!wd & seq_along(x) > 5L], by, mean))
print(aggregate(x[wd], by, median))
if (block <= 2L) {
  print(aggregate(
    x[c("estimated_rms", "calibrated_minus_raw", "rms_minus_moment")],
    by,
    function(z) sd(z) / sqrt(length(z))
  ))
}
